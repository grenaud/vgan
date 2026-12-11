#include "AjvarConsensus.h"
#include <unordered_map>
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

} // namespace ajvar_
