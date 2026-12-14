#include "AjvarConsensus.h"
#include <unordered_map>
#include <unordered_set>
#include <map>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <stdexcept>
#include "vg/vg.pb.h"
#include "vg/io/basic_stream.hpp"
#include "vg/io/stream.hpp"

namespace ajvar_ {

static int bidx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}
static char comp_char(char c) {
    switch (c) {
        case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A';
        case 'a': return 't'; case 'c': return 'g'; case 'g': return 'c'; case 't': return 'a';
        default: return c;
    }
}
static std::string revcomp(const std::string &s) {
    std::string r(s.rbegin(), s.rend());
    for (auto &c : r) c = comp_char(c);
    return r;
}

// ------------------------------------------------------------------------------------------------ column frame
ColumnFrame build_column_frame(const bdsg::HashGraph &graph, const std::string &preferred_reference,
                               const std::vector<size_t> &node_pathcount, size_t n_paths) {
    ColumnFrame F;
    const int64_t minid = graph.min_node_id(), maxid = graph.max_node_id();
    F.node_col.assign(maxid + 1, -1);
    F.node_end.assign(maxid + 1, -1);
    F.chain_off.assign(maxid + 1, 0);
    F.is_ref.assign(maxid + 1, 0);
    F.node_len.assign(maxid + 1, 0);

    std::vector<handlegraph::path_handle_t> paths;
    graph.for_each_path_handle([&](const handlegraph::path_handle_t &p) { paths.push_back(p); });
    if (paths.empty()) throw std::runtime_error("[ajvar] the graph has no paths");

    handlegraph::path_handle_t ref = paths.front();
    F.reference_name = graph.get_path_name(ref);
    if (graph.has_path(preferred_reference)) { ref = graph.get_path_handle(preferred_reference); F.reference_name = preferred_reference; }

    int off = 0;
    graph.for_each_step_in_path(ref, [&](const handlegraph::step_handle_t &s) {
        const auto h = graph.get_handle_of_step(s);
        const int64_t id = graph.get_id(h);
        const int len = graph.get_length(h);
        if (F.is_ref[id]) return;                              // a node visited twice by the reference keeps its first place
        F.is_ref[id] = 1;
        F.node_col[id] = off;
        F.node_end[id] = off + len;
        F.node_len[id] = len;
        F.reference_seq += graph.get_sequence(h);
        off += len;
    });
    F.ncols = off;

    size_t unassigned = 0;
    graph.for_each_handle([&](const handlegraph::handle_t &h) {
        const int64_t id = graph.get_id(h);
        F.node_len[id] = graph.get_length(h);
        if (F.node_col[id] < 0) ++unassigned;
    });

    // alternative nodes: walk other paths; a run of off-reference nodes between two reference nodes is one bubble chain
    std::vector<int64_t> ids; std::vector<int> lens;
    for (const auto &p : paths) {
        if (unassigned == 0) break;
        ids.clear(); lens.clear();
        graph.for_each_step_in_path(p, [&](const handlegraph::step_handle_t &s) {
            const auto h = graph.get_handle_of_step(s);
            ids.push_back(graph.get_id(h)); lens.push_back(graph.get_length(h));
        });
        size_t i = 0; int last_ref_end = 0;
        while (i < ids.size()) {
            if (F.is_ref[ids[i]]) { last_ref_end = std::max(last_ref_end, F.node_end[ids[i]]); ++i; continue; }
            size_t j = i;
            while (j < ids.size() && !F.is_ref[ids[j]]) ++j;
            const int s = j < ids.size() ? F.node_col[ids[j]] : F.ncols;
            int o = 0;
            for (size_t k = i; k < j; ++k) {
                const int64_t id = ids[k];
                if (F.node_col[id] < 0) {
                    F.node_col[id] = last_ref_end;
                    F.node_end[id] = std::max(last_ref_end, s);
                    F.chain_off[id] = o;
                    --unassigned; ++F.n_alt_nodes;
                }
                o += lens[k];
            }
            i = j;
        }
    }
    F.n_unplaced = (int) unassigned;

    // alignment-only columns: where most haplotypes carry an all-N reference node
    std::vector<double> n_at(F.ncols, 0.0);
    graph.for_each_handle([&](const handlegraph::handle_t &h) {
        const int64_t id = graph.get_id(h);
        if (!F.is_ref[id]) return;
        const std::string seq = graph.get_sequence(h);
        if (seq.find_first_not_of('N') != std::string::npos) return;
        const size_t idx = id - minid;
        const double cnt = idx < node_pathcount.size() ? (double) node_pathcount[idx] : 0.0;
        for (int c = F.node_col[id]; c < F.node_end[id]; ++c) n_at[c] += cnt;
    });
    F.col_gappy.assign(F.ncols, 0);
    for (int c = 0; c < F.ncols; ++c) F.col_gappy[c] = n_at[c] > 0.5 * (double) n_paths ? 1 : 0;
    return F;
}

// Sequence of a haplotype path projected on the frame's columns (`missing` where the haplotype lacks the column / is an insertion).
std::string path_column_sequence(const bdsg::HashGraph &graph, const ColumnFrame &frame, const std::string &path_name, char missing) {
    std::string s(frame.ncols, missing);
    if (!graph.has_path(path_name)) return s;
    graph.for_each_step_in_path(graph.get_path_handle(path_name), [&](const handlegraph::step_handle_t &st) {
        const auto h = graph.get_handle_of_step(st);
        const int64_t id = graph.get_id(h);
        if (id >= (int64_t) frame.node_col.size() || frame.node_col[id] < 0) return;
        const std::string seq = graph.get_sequence(h);
        const int l = frame.node_end[id] - frame.node_col[id];
        for (size_t k = 0; k < seq.size(); ++k) {
            const int c = frame.is_ref[id] ? frame.node_col[id] + (int) k : (frame.chain_off[id] + (int) k < l ? frame.node_col[id] + frame.chain_off[id] + (int) k : -1);
            if (c >= 0 && c < frame.ncols) s[c] = seq[k];
        }
    });
    return s;
}

// Columns after which a haplotype path carries inserted bases relative to the frame (bases of an alternative chain beyond the reference interval it
// bypasses; the insertion is assigned to the last column of that interval, or to the column before a pure insertion). Sorted, unique.
std::vector<int32_t> path_insertion_columns(const bdsg::HashGraph &graph, const ColumnFrame &frame, const std::string &path_name) {
    std::vector<int32_t> out;
    if (!graph.has_path(path_name)) return out;
    graph.for_each_step_in_path(graph.get_path_handle(path_name), [&](const handlegraph::step_handle_t &st) {
        const int64_t id = graph.get_id(graph.get_handle_of_step(st));
        if (id >= (int64_t) frame.node_col.size() || frame.node_col[id] < 0 || frame.is_ref[id]) return;
        const int l = frame.node_end[id] - frame.node_col[id];
        if (frame.chain_off[id] + frame.node_len[id] > l) out.push_back(std::max(0, frame.node_end[id] - 1));
    });
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

// ------------------------------------------------------------------------------------------------ pileup
Pileup build_pileup(const std::string &gam_file, const bdsg::HashGraph &graph, const ColumnFrame &frame, unsigned min_len, unsigned min_mapq) {
    Pileup P;
    P.frame = frame;
    P.cols.resize(frame.ncols);
    P.ins.resize(frame.ncols);
    const int LMAX = 40;

    // quality encoding: raw Phred scores in a GAM; tolerate Phred+33 text
    int qoff = 0;
    {
        std::ifstream in(gam_file, std::ios::binary);
        if (!in) throw std::runtime_error("[ajvar] cannot open GAM " + gam_file);
        int qmin = 255, seen = 0;
        std::function<void(vg::Alignment &)> look = [&](vg::Alignment &a) {
            if (seen > 3000) return;
            for (unsigned char c : a.quality()) qmin = std::min<int>(qmin, c);
            ++seen;
        };
        vg::io::for_each(in, look);
        if (seen > 0 && qmin >= 33) qoff = 33;
    }

    std::ifstream in(gam_file, std::ios::binary);
    if (!in) throw std::runtime_error("[ajvar] cannot open GAM " + gam_file);
    std::function<void(vg::Alignment &)> visit = [&](vg::Alignment &a) {
        if (a.identity() == 0 || a.path().mapping_size() == 0) return;
        const unsigned mapq = a.mapping_quality();
        if (mapq < min_mapq) return;
        const std::string &seq = a.sequence();
        const long len = (long) seq.size();
        if (len < (long) min_len || len > 60000) return;
        const bool rev = a.path().mapping(0).position().is_reverse();
        for (const auto &m : a.path().mapping()) if (m.position().is_reverse() != rev) return;   // mixed orientation: skip
        const std::string &qs = a.quality();
        const bool have_q = (long) qs.size() == len;

        const uint32_t rid = (uint32_t) P.reads.size();
        ReadInfo ri;
        ri.length = (uint16_t) std::min<long>(len, 65535);
        ri.mapq = (uint8_t) std::min<unsigned>(mapq, 255);
        ri.rev = rev;

        std::vector<std::pair<int, Obs>> staged;           // keep observations until the read is accepted
        std::vector<std::pair<int, Insertion>> staged_ins;
        std::string ins_buf;                               // inserted bases in read orientation
        int ins_before = -1;                               // column of the last consumed base when the insertion started
        long ridx = 0;
        int prev_col = -1; bool have_prev = false;
        bool bad = false;

        auto mk_obs = [&](uint8_t base, long rpos, uint8_t q) {
            return Obs{rid, base, q, (uint8_t) rev, ri.mapq, (uint16_t) std::min<long>(rpos, 65535), (uint16_t) std::min<long>(len - 1 - rpos, 65535)};
        };
        auto start_ins = [&]() { if (ins_buf.empty()) ins_before = prev_col; };
        auto flush_ins = [&](int col) {
            if (ins_buf.empty()) return;
            if (have_prev && ins_before >= 0) {
                const int after = std::min(ins_before, col);
                staged_ins.push_back({after, Insertion{rid, rev ? revcomp(ins_buf) : ins_buf, ri.mapq}});
            }
            ins_buf.clear();
        };
        auto push_obs = [&](int col, uint8_t base, long rpos) {
            // missing columns between consecutive consumed columns are bypassed (deleted) reference columns
            if (have_prev) {
                const int expected = prev_col + (rev ? -1 : 1);
                if (!rev && col > expected) { for (int c = expected; c < col; ++c) staged.push_back({c, mk_obs(4, rpos, 20)}); }
                else if (rev && col < expected) { for (int c = expected; c > col; --c) staged.push_back({c, mk_obs(4, rpos, 20)}); }
            }
            flush_ins(col);
            const uint8_t q = have_q && base != 4 ? (uint8_t) std::max(2, std::min(60, (int) (unsigned char) qs[rpos] - qoff)) : 30;
            staged.push_back({col, mk_obs(base, rpos, q)});
            prev_col = col; have_prev = true;
        };
        // reference column of the f-th forward base of node nid; -1 for a base beyond the bubble interval (an insertion)
        auto base_col = [&](int64_t nid, int f) -> int {
            if (frame.is_ref[nid]) return frame.node_col[nid] + f;
            const int c = frame.chain_off[nid] + f;
            return c < frame.node_end[nid] - frame.node_col[nid] ? frame.node_col[nid] + c : -1;
        };

        for (const auto &m : a.path().mapping()) {
            const auto &pos = m.position();
            const int64_t nid = pos.node_id();
            if (nid < 0 || nid >= (int64_t) frame.node_col.size() || frame.node_col[nid] < 0) { bad = true; break; }
            const int nlen = frame.node_len[nid];
            const std::string nodeseq = graph.get_sequence(graph.get_handle(nid, pos.is_reverse()));   // oriented as the read walks it
            long off = pos.offset();
            for (const auto &e : m.edit()) {
                const long fl = e.from_length(), tl = e.to_length();
                if (fl == tl && fl > 0) {
                    for (long j = 0; j < fl; ++j) {
                        const long k = off + j, rpos = ridx + j;
                        if (k < 0 || k >= nlen || rpos < 0 || rpos >= len) { bad = true; break; }
                        const int f = rev ? (int) (nlen - 1 - k) : (int) k;
                        const char rc = e.sequence().empty() ? seq[rpos] : (j < (long) e.sequence().size() ? e.sequence()[j] : seq[rpos]);
                        const int rb = bidx(rc);
                        if (rb < 0) continue;                                   // N in the read
                        const int col = base_col(nid, f);
                        if (col < 0) { if (rpos >= 5 && len - 1 - rpos >= 5) { start_ins(); ins_buf += rc; } continue; }
                        push_obs(col, (uint8_t) rb, rpos);
                        // damage-informative template bases (template = the graph base the read aligned to)
                        const char t = nodeseq[k];
                        const long d5 = rpos, d3 = len - 1 - rpos;
                        if (t == 'C') {
                            if (d5 < LMAX && (rc == 'T' || rc == 'C')) ri.ev5c.push_back({(uint16_t) d5, (uint16_t) (rc == 'T')});
                            if (d3 < LMAX && (rc == 'T' || rc == 'C')) ri.ev3c.push_back({(uint16_t) d3, (uint16_t) (rc == 'T')});
                        } else if (t == 'G') {
                            if (d3 < LMAX && (rc == 'A' || rc == 'G')) ri.ev3g.push_back({(uint16_t) d3, (uint16_t) (rc == 'A')});
                            if (d5 < LMAX && (rc == 'A' || rc == 'G')) ri.ev5g.push_back({(uint16_t) d5, (uint16_t) (rc == 'A')});
                        }
                    }
                    if (bad) break;
                } else if (fl > 0 && tl == 0) {                                  // deletion in the read: skipped graph bases
                    for (long j = 0; j < fl; ++j) {
                        const long k = off + j;
                        if (k < 0 || k >= nlen) { bad = true; break; }
                        const int f = rev ? (int) (nlen - 1 - k) : (int) k;
                        const int col = base_col(nid, f);
                        if (col >= 0) push_obs(col, 4, std::min(ridx, len - 1));
                    }
                    if (bad) break;
                } else if (fl == 0 && tl > 0) {                                  // insertion (or soft clip at an end)
                    // indel evidence within 5 bp of a read end is unreliable (misalignment, trimming artefacts): ignore it, like Schmutzi
                    if (ridx >= 5 && len - (ridx + tl) >= 5 && have_prev) { start_ins(); ins_buf += e.sequence(); }
                } else if (fl > 0 && tl > 0) {                                   // complex edit: align min(fl,tl) columns, ignore the rest
                    const long n = std::min(fl, tl);
                    for (long j = 0; j < n; ++j) {
                        const long k = off + j, rpos = ridx + j;
                        if (k < 0 || k >= nlen || rpos < 0 || rpos >= len) { bad = true; break; }
                        const int f = rev ? (int) (nlen - 1 - k) : (int) k;
                        const int rb = bidx(seq[rpos]);
                        const int col = base_col(nid, f);
                        if (rb >= 0 && col >= 0) push_obs(col, (uint8_t) rb, rpos);
                    }
                    if (bad) break;
                }
                off += fl;
                ridx += tl;
            }
            if (bad) break;
        }
        if (bad || staged.empty()) return;
        for (auto &s : staged) {
            if (s.first < 0 || s.first >= frame.ncols) continue;
            P.cols[s.first].push_back(s.second);
            ++P.n_obs;
        }
        for (auto &s : staged_ins) if (s.first >= 0 && s.first < frame.ncols) P.ins[s.first].push_back(s.second);
        P.reads.push_back(std::move(ri));
        ++P.n_reads_used;
    };
    vg::io::for_each(in, visit);
    index_observation_types(P);
    return P;
}

void index_observation_types(Pileup &P) {
    const size_t nc = P.cols.size();
    P.ooff.assign(nc + 1, 0);
    for (size_t x = 0; x < nc; ++x) P.ooff[x + 1] = P.ooff[x] + P.cols[x].size();
    P.otype.resize(P.ooff[nc]);
    P.tkey.clear();
    std::unordered_map<uint32_t, uint32_t> id;
    size_t k = 0;
    for (size_t x = 0; x < nc; ++x)
        for (const Obs &o : P.cols[x]) {
            const uint32_t key = obs_key(o);
            auto it = id.find(key);
            if (it == id.end()) { it = id.emplace(key, (uint32_t) P.tkey.size()).first; P.tkey.push_back(key); }
            P.otype[k++] = it->second;
        }
}

// ------------------------------------------------------------------------------------------------ path-independent indel layout
namespace {
const int LAYOUT_JOIN = 8;        // indel-evidence columns at most this far apart form one window
const int LAYOUT_PAD = 4;         // anchor columns added on each side
const int LAYOUT_MAXW = 120;      // a longer window is split by counting only columns with more indel evidence (2, 4, 8 ... observations); if that fails it is left as built
const int LAYOUT_END = 5;         // read gaps this close to a read end are not indel evidence, and no read gets an insertion this close to its end (as build_pileup)
const int LAYOUT_NCAND = 8;       // gap patterns of the spanning reads offered to the reads that start or end inside a window
const int LAYOUT_INF = 1 << 28;
// alignment costs: a base on a placeholder column, a mismatch, a skipped ACGT column, an inserted base, and the opening of a run of skipped
// columns or of inserted bases. A mismatch plus a filled placeholder (3) costs more than an insertion (2), which costs more than a filled
// placeholder (1); the opening cost makes one run of gaps cheaper than the same gaps split up or a substitution written as a deletion
// plus an insertion.
const int LAYOUT_FILL = 1, LAYOUT_MIS = 2, LAYOUT_DEL = 2, LAYOUT_INS = 1, LAYOUT_OPEN = 1;

inline bool acgt(char c) { return c == 'A' || c == 'C' || c == 'G' || c == 'T'; }

// Alignment of a window string r to the window template t (the frame's reference sequence, or a layout of the spanning reads) with at most
// `nins` inserted characters, where every inserted character fewer is a character placed on a placeholder (non-ACGT) column of t instead:
// the read keeps the extra bases it carries as aligned, either as insertions or on placeholder columns; its indels are moved, not traded
// for substitutions. Costs: see above; a match or a non-ACGT character of r costs 0, a skipped placeholder column costs 0 and does not open
// or close a run. An insertion only between two template columns. lead_free / trail_free: the read starts / ends inside the window, so the
// template columns before its first / after its last character are free and uncovered (otherwise the number of skipped columns follows
// from the length), and no character among its first / last LAYOUT_END is inserted. Three states (last operation a base on a column, a
// skipped ACGT column, an inserted base); the traceback prefers a base on a column, then a skip, then an insertion, which puts gaps
// leftmost. col_char[j] = index of the character on column j, -1 skipped (a gap of the read), -2 uncovered; char_col[k] = column of
// character k, -1 if inserted; ins_after[k] = the column an inserted character follows. ok = false if no such alignment exists.
struct WinAln { std::vector<int> col_char, char_col, ins_after; bool ok = false; int cost = LAYOUT_INF; };
WinAln align_to_template(const std::string &t, const std::string &r, bool lead_free, bool trail_free, int nins) {
    const int L = (int) t.size(), n = (int) r.size(), E = nins + 1;
    WinAln A;
    A.col_char.assign(L, -2); A.char_col.assign(n, -1); A.ins_after.assign(n, -1);
    if (nins < 0 || nins > n) return A;
    enum { SM = 0, SD = 1, SI = 2 };
    auto subc = [&](int i, int j) { const char c = r[i], g = t[j]; if (!acgt(c)) return 0; if (!acgt(g)) return LAYOUT_FILL; return c == g ? 0 : LAYOUT_MIS; };
    auto ph = [&](int j) { return !acgt(t[j]); };
    auto ins_ok = [&](int ci) { return (!lead_free || ci >= LAYOUT_END) && (!trail_free || n - 1 - ci >= LAYOUT_END); };
    const size_t plane = (size_t) (n + 1) * (L + 1);
    std::vector<int> D((size_t) 3 * E * plane, LAYOUT_INF);
    auto at = [&](int s, int e, int i, int j) -> int & { return D[((size_t) s * E + e) * plane + (size_t) i * (L + 1) + j]; };
    auto best3 = [&](int e, int i, int j) { return std::min(at(SM, e, i, j), std::min(at(SD, e, i, j), at(SI, e, i, j))); };
    auto cap = [](int v) { return std::min(v, LAYOUT_INF); };
    at(SM, 0, 0, 0) = 0;
    for (int e = 0; e < E; ++e)
        for (int i = 0; i <= n; ++i)
            for (int j = 0; j <= L; ++j) {
                if (i == 0) {
                    if (e > 0 || j == 0) continue;
                    if (lead_free) at(SM, 0, 0, j) = 0;
                    else if (ph(j - 1)) for (int s = 0; s < 3; ++s) at(s, 0, 0, j) = at(s, 0, 0, j - 1);
                    else at(SD, 0, 0, j) = cap(std::min(at(SD, 0, 0, j - 1) + LAYOUT_DEL, std::min(at(SM, 0, 0, j - 1), at(SI, 0, 0, j - 1)) + LAYOUT_DEL + LAYOUT_OPEN));
                    continue;
                }
                int m = LAYOUT_INF, dd = LAYOUT_INF, ii = LAYOUT_INF;
                if (j >= 1) {
                    const int c = subc(i - 1, j - 1);
                    m = best3(e, i - 1, j - 1) + c;
                    if (ph(j - 1)) {
                        if (e > 0) m = std::min(m, best3(e - 1, i - 1, j - 1) + c);       // an extra base of the read on the placeholder
                        m = std::min(m, at(SM, e, i, j - 1));                             // placeholder skipped: state kept, no cost
                        dd = at(SD, e, i, j - 1);
                        ii = at(SI, e, i, j - 1);
                    } else
                        dd = std::min(at(SD, e, i, j - 1) + LAYOUT_DEL, std::min(at(SM, e, i, j - 1), at(SI, e, i, j - 1)) + LAYOUT_DEL + LAYOUT_OPEN);
                }
                if (e > 0 && j >= 1 && j <= L - 1 && ins_ok(i - 1))
                    ii = std::min(ii, std::min(at(SI, e - 1, i - 1, j) + LAYOUT_INS, std::min(at(SM, e - 1, i - 1, j), at(SD, e - 1, i - 1, j)) + LAYOUT_INS + LAYOUT_OPEN));
                at(SM, e, i, j) = cap(m); at(SD, e, i, j) = cap(dd); at(SI, e, i, j) = cap(ii);
            }
    int jend = L, s = SM, best = LAYOUT_INF;
    for (int j = trail_free ? 0 : L; j <= L; ++j)
        for (int q = 0; q < 3; ++q) if (at(q, nins, n, j) < best) { best = at(q, nins, n, j); jend = j; s = q; }
    if (best >= LAYOUT_INF) return A;
    A.cost = best;
    int e = nins, i = n, j = jend;
    while (i > 0 || j > 0) {
        if (i == 0) { if (e != 0) return A; A.col_char[j - 1] = lead_free ? -2 : -1; --j; continue; }
        const int cur = at(s, e, i, j);
        bool done = false;
        if (s == SM && j >= 1) {
            const int c = subc(i - 1, j - 1);
            for (int p = 0; p < 3 && !done; ++p) if (at(p, e, i - 1, j - 1) + c == cur) { A.col_char[j - 1] = i - 1; A.char_col[i - 1] = j - 1; s = p; --i; --j; done = true; }
            if (!done && ph(j - 1) && e > 0)
                for (int p = 0; p < 3 && !done; ++p) if (at(p, e - 1, i - 1, j - 1) + c == cur) { A.col_char[j - 1] = i - 1; A.char_col[i - 1] = j - 1; s = p; --i; --j; --e; done = true; }
            if (!done && ph(j - 1) && at(SM, e, i, j - 1) == cur) { A.col_char[j - 1] = -1; --j; done = true; }
        } else if (s == SD && j >= 1) {
            if (ph(j - 1)) { if (at(SD, e, i, j - 1) == cur) { A.col_char[j - 1] = -1; --j; done = true; } }
            else {
                int p = -1;
                if (at(SD, e, i, j - 1) + LAYOUT_DEL == cur) p = SD;
                else if (at(SM, e, i, j - 1) + LAYOUT_DEL + LAYOUT_OPEN == cur) p = SM;
                else if (at(SI, e, i, j - 1) + LAYOUT_DEL + LAYOUT_OPEN == cur) p = SI;
                if (p >= 0) { A.col_char[j - 1] = -1; s = p; --j; done = true; }
            }
        } else if (s == SI) {
            if (j >= 1 && ph(j - 1) && at(SI, e, i, j - 1) == cur) { A.col_char[j - 1] = -1; --j; done = true; }
            else if (e > 0 && j >= 1 && j <= L - 1 && ins_ok(i - 1)) {
                int p = -1;
                if (at(SI, e - 1, i - 1, j) + LAYOUT_INS == cur) p = SI;
                else if (at(SM, e - 1, i - 1, j) + LAYOUT_INS + LAYOUT_OPEN == cur) p = SM;
                else if (at(SD, e - 1, i - 1, j) + LAYOUT_INS + LAYOUT_OPEN == cur) p = SD;
                if (p >= 0) { A.ins_after[i - 1] = j - 1; s = p; --i; --e; done = true; }
            }
        }
        if (!done) return A;                                            // unreachable: every finite cell has a predecessor
    }
    A.ok = true;
    return A;
}

// Windows of columns with indel evidence: clusters of columns with at least `thr` evidence observations (a read gap away from the read ends,
// or an insertion after the column), at most LAYOUT_JOIN apart, padded by LAYOUT_PAD. A window longer than LAYOUT_MAXW (high coverage, or a
// stretch full of noise) is clustered again with the doubled threshold; a cluster that cannot be split that way is kept and counted as too long.
void indel_windows(const std::vector<int> &evc, int a, int b, int thr, std::vector<std::pair<int, int>> &win, int &n_split) {
    const int ncols = (int) evc.size();
    for (int x = a; x <= b; ) {
        if (evc[x] < thr) { ++x; continue; }
        int y_end = x, mx = evc[x];
        for (int y = x + 1; y <= b && y <= y_end + LAYOUT_JOIN; ++y) if (evc[y] >= thr) { y_end = y; mx = std::max(mx, evc[y]); }
        const int ws = std::max(0, x - LAYOUT_PAD), we = std::min(ncols - 1, y_end + LAYOUT_PAD);
        if (we - ws + 1 > LAYOUT_MAXW && x < y_end && mx >= 2 * thr) { ++n_split; indel_windows(evc, x, y_end, 2 * thr, win, n_split); }
        else win.push_back({ws, we});
        x = y_end + 1;
    }
}
} // namespace

IndelLayoutStats harmonize_indel_layout(Pileup &P, const std::vector<std::string *> &seqs) {
    IndelLayoutStats S;
    const int ncols = P.frame.ncols;
    if (ncols <= 0 || (int) P.frame.reference_seq.size() != ncols) return S;
    const std::string &ref = P.frame.reference_seq;

    // windows: clusters of indel-evidence columns, padded with anchor columns
    std::vector<int> evc(ncols, 0);
    for (int x = 0; x < ncols; ++x) {
        evc[x] = (int) P.ins[x].size();
        for (const Obs &o : P.cols[x]) if (o.base == 4 && std::min<int>(o.d5, o.d3) >= LAYOUT_END) ++evc[x];
    }
    std::vector<std::pair<int, int>> win;
    indel_windows(evc, 0, ncols - 1, 1, win, S.windows_split);
    bool any_change = false;
    for (const auto &w : win) {
        const int s = w.first, e = w.second, L = e - s + 1;
        ++S.windows;
        if (L > LAYOUT_MAXW) { ++S.windows_too_long; continue; }
        const std::string t = ref.substr(s, L);

        // the haplotype priors get the canonical layout (inserted characters of a haplotype carry no column and are dropped); their re-laid
        // windows are also offered as layouts to the reads that start or end inside the window
        std::vector<std::string> prior_lay;
        for (std::string *sq : seqs) {
            if (!sq || (int) sq->size() != ncols) continue;
            std::string str;
            for (int q = 0; q < L; ++q) { const char c = (*sq)[s + q]; if (c != '-') str += c; }
            const WinAln A = align_to_template(t, str, false, false, 0);
            if (!A.ok) continue;
            std::string lay(L, 'N');
            for (int q = 0; q < L; ++q) { (*sq)[s + q] = A.col_char[q] >= 0 ? str[A.col_char[q]] : '-'; if (A.col_char[q] >= 0) lay[q] = str[A.col_char[q]]; }
            prior_lay.push_back(lay);
        }

        // the reads in the window: per column the index of the read's observation, per junction the index of its insertion (-1 = none)
        struct RW { std::vector<int> oi, ii; };
        std::unordered_map<uint32_t, int> slot;
        std::vector<uint32_t> rid;
        std::vector<RW> rw;
        auto get = [&](uint32_t r) -> RW & {
            auto it = slot.find(r);
            if (it == slot.end()) { it = slot.emplace(r, (int) rw.size()).first; rid.push_back(r); rw.push_back(RW{std::vector<int>(L, -1), std::vector<int>(L, -1)}); }
            return rw[it->second];
        };
        for (int q = 0; q < L; ++q) {
            const auto &col = P.cols[s + q];
            for (size_t k = 0; k < col.size(); ++k) { RW &a = get(col[k].read); if (a.oi[q] < 0) a.oi[q] = (int) k; }
            if (q < L - 1) {
                const auto &ins = P.ins[s + q];
                for (size_t k = 0; k < ins.size(); ++k) { RW &a = get(ins[k].read); if (a.ii[q] < 0) a.ii[q] = (int) k; }
            }
        }

        // every read's string in the window (column-forward) and the source of every character: >= 0 its observation (index src at column
        // src_col), -1 an inserted base, -2 an unobserved column inside the read (e.g. an N of the read; a wildcard)
        struct RS {
            uint32_t r = 0; int first = -1, last = -1, nins = 0;
            std::string str; std::vector<int> src, src_col;
            std::vector<int> old_layout;                                   // as WinAln::col_char
            std::vector<std::pair<int, std::string>> old_ins;               // (column the insertion follows, bases)
        };
        std::vector<RS> rs;
        for (size_t u = 0; u < rw.size(); ++u) {
            const RW &a = rw[u];
            RS x; x.r = rid[u];
            for (int q = 0; q < L; ++q) if (a.oi[q] >= 0 || a.ii[q] >= 0) { if (x.first < 0) x.first = q; x.last = q; }
            if (x.first < 0) continue;
            for (int q = 0; q < L - 1; ++q) if (a.ii[q] >= 0) x.last = std::max(x.last, q + 1);
            x.old_layout.assign(L, -2);
            for (int q = x.first; q <= x.last; ++q) {
                if (a.oi[q] >= 0) {
                    const Obs &o = P.cols[s + q][a.oi[q]];
                    if (o.base == 4) x.old_layout[q] = -1;
                    else { x.old_layout[q] = (int) x.str.size(); x.str += "ACGT"[o.rev ? 3 - o.base : o.base]; x.src.push_back(a.oi[q]); x.src_col.push_back(q); }
                } else { x.old_layout[q] = (int) x.str.size(); x.str += 'N'; x.src.push_back(-2); x.src_col.push_back(q); }
                if (q < L - 1 && a.ii[q] >= 0) {
                    const std::string &b = P.ins[s + q][a.ii[q]].seq;
                    x.old_ins.push_back({q, b});
                    for (char c : b) { x.str += c; x.src.push_back(-1); x.src_col.push_back(q); }
                }
            }
            if (x.str.empty()) continue;
            x.nins = (int) std::count(x.src.begin(), x.src.end(), -1);
            rs.push_back(std::move(x));
        }

        // Reads that span the window are aligned to the reference sequence. A read that starts or ends inside the window has an ambiguous
        // placement where it ends in a repeat; it is aligned instead to the layout that fits it best, so that it agrees with the reads of its
        // own haplotype: the LAYOUT_NCAND most common gap patterns of the spanning reads (each with the majority base of its reads per
        // column, so damage and sequencing errors do not split a pattern; its gap columns act as placeholders), then the re-laid haplotype
        // priors (a minority haplotype may have few spanning reads), then the reference sequence (the first one wins ties).
        std::vector<WinAln> aln(rs.size());
        struct Grp { int n = 0; std::vector<std::array<int, 4>> cnt; };
        std::map<std::string, Grp> groups;                                  // key: the gap pattern ('-' skipped column, '.' otherwise)
        for (size_t u = 0; u < rs.size(); ++u) {
            const RS &x = rs[u];
            if (x.first > 0 || x.last < L - 1) continue;
            aln[u] = align_to_template(t, x.str, false, false, x.nins);
            if (!aln[u].ok) continue;
            std::string key(L, '.');
            for (int q = 0; q < L; ++q) if (aln[u].col_char[q] == -1) key[q] = '-';
            Grp &g = groups[key];
            if (g.cnt.empty()) g.cnt.assign(L, std::array<int, 4>{0, 0, 0, 0});
            ++g.n;
            for (int q = 0; q < L; ++q) {
                const int k = aln[u].col_char[q];
                if (k < 0) continue;
                const char c = x.str[k];
                const int b = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1;
                if (b >= 0) ++g.cnt[q][b];
            }
        }
        std::vector<std::pair<int, std::string>> pat;                       // (count, layout), most common first (ties: map order)
        for (const auto &kv : groups) {
            std::string lay(L, 'N');
            for (int q = 0; q < L; ++q) {
                if (kv.first[q] == '-') continue;
                const auto &c4 = kv.second.cnt[q];
                const int b = (int) (std::max_element(c4.begin(), c4.end()) - c4.begin());
                lay[q] = c4[b] > 0 ? "ACGT"[b] : t[q];
            }
            pat.push_back({kv.second.n, lay});
        }
        std::stable_sort(pat.begin(), pat.end(), [](const auto &p1, const auto &p2) { return p1.first > p2.first; });
        if ((int) pat.size() > LAYOUT_NCAND) pat.resize(LAYOUT_NCAND);
        std::vector<std::string> cand;
        auto add_cand = [&](const std::string &c) { if (std::find(cand.begin(), cand.end(), c) == cand.end()) cand.push_back(c); };
        for (const auto &p : pat) add_cand(p.second);
        for (const auto &p : prior_lay) add_cand(p);
        add_cand(t);
        for (size_t u = 0; u < rs.size(); ++u) {
            const RS &x = rs[u];
            if (x.first == 0 && x.last == L - 1) continue;
            for (const auto &c : cand) {
                WinAln A = align_to_template(c, x.str, x.first > 0, x.last < L - 1, x.nins);
                if (A.ok && A.cost < aln[u].cost) aln[u] = std::move(A);
            }
        }

        // the new observations and insertions of the reads whose layout changes
        std::vector<std::vector<Obs>> add_obs(L);
        std::vector<std::vector<Insertion>> add_ins(L);
        std::unordered_set<uint32_t> changed;
        for (size_t u = 0; u < rs.size(); ++u) {
            const RS &x = rs[u];
            const WinAln &A = aln[u];
            if (!A.ok) continue;
            const uint32_t r = x.r;
            const ReadInfo &ri = P.reads[r];
            const std::string &str = x.str;
            const std::vector<int> &src = x.src, &src_col = x.src_col;
            std::vector<std::pair<int, std::string>> new_ins;
            for (size_t k = 0; k < str.size(); ++k) {
                if (A.char_col[k] >= 0 || A.ins_after[k] < 0 || !acgt(str[k])) continue;
                if (!new_ins.empty() && new_ins.back().first == A.ins_after[k]) new_ins.back().second += str[k];
                else new_ins.push_back({A.ins_after[k], std::string(1, str[k])});
            }
            if (x.old_ins == new_ins && A.col_char == x.old_layout) continue;   // already canonical
            changed.insert(r);
            // damage distances of a synthesized observation: those of the read's next observed base in sequencing order (as build_pileup does for gaps)
            auto near_obs = [&](int q) -> const Obs * {
                const Obs *fw = nullptr, *bw = nullptr;
                for (int y = q + 1; y < L && !fw; ++y) { const int k = A.col_char[y]; if (k >= 0 && src[k] >= 0) fw = &P.cols[s + src_col[k]][src[k]]; }
                for (int y = q - 1; y >= 0 && !bw; --y) { const int k = A.col_char[y]; if (k >= 0 && src[k] >= 0) bw = &P.cols[s + src_col[k]][src[k]]; }
                if (ri.rev) return bw ? bw : fw;
                return fw ? fw : bw;
            };
            auto synth = [&](uint8_t base, uint8_t qual, int q) {
                Obs o{r, base, qual, (uint8_t) (ri.rev ? 1 : 0), ri.mapq, 0, 0};
                if (const Obs *nb = near_obs(q)) { o.d5 = nb->d5; o.d3 = nb->d3; }
                return o;
            };
            for (int q = 0; q < L; ++q) {
                const int k = A.col_char[q];
                if (k >= 0) {
                    if (src[k] >= 0) add_obs[q].push_back(P.cols[s + src_col[k]][src[k]]);
                    else if (src[k] == -1 && acgt(str[k])) {                 // an inserted base that now occupies a column (quality unknown: 30, as build_pileup without qualities)
                        const int fb = str[k] == 'A' ? 0 : str[k] == 'C' ? 1 : str[k] == 'G' ? 2 : 3;
                        add_obs[q].push_back(synth((uint8_t) (ri.rev ? 3 - fb : fb), 30, q));
                    }
                } else if (k == -1) add_obs[q].push_back(synth(4, 20, q));   // a gap (quality 20, as build_pileup)
            }
            for (auto &ni : new_ins) add_ins[ni.first].push_back(Insertion{r, ni.second, ri.mapq});
        }
        if (!changed.empty()) {
            ++S.windows_changed; S.reads_changed += (long) changed.size(); any_change = true;
            for (int q = 0; q < L; ++q) {
                auto &col = P.cols[s + q];
                col.erase(std::remove_if(col.begin(), col.end(), [&](const Obs &o) { return changed.count(o.read) > 0; }), col.end());
                col.insert(col.end(), add_obs[q].begin(), add_obs[q].end());
                std::stable_sort(col.begin(), col.end(), [](const Obs &x, const Obs &y) { return x.read < y.read; });
                if (q < L - 1) {
                    auto &ins = P.ins[s + q];
                    ins.erase(std::remove_if(ins.begin(), ins.end(), [&](const Insertion &i) { return changed.count(i.read) > 0; }), ins.end());
                    ins.insert(ins.end(), add_ins[q].begin(), add_ins[q].end());
                    std::stable_sort(ins.begin(), ins.end(), [](const Insertion &x, const Insertion &y) { return x.read < y.read; });
                }
            }
        }
    }
    if (any_change) index_observation_types(P);
    return S;
}

} // namespace ajvar_
