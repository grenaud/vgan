#pragma once
// Input order of the reads of a mapping run.
//
// SAFARI/giraffe with several threads writes the alignments in thread-completion order, which changes from run to run. Every
// sum over reads downstream (the sampler's per-read terms, the pileup, ...) follows the GAM order, so ajvar and trailmix put the
// alignments back into the order of the reads in the FASTQ input before anything reads them. With that, results are the same at
// any -t, and they match a run whose mapper returned the reads in input order.
//
// The index of a read: single FASTQ (or interleaved): its record number; two FASTQ files (paired): record i of file 1 -> 2i, of
// file 2 -> 2i + 1 (the order in which the mapper reads them). The read name is vg's: the header after '@' (or '>') up to the first
// whitespace, a trailing /1 or /2 kept. A name that occurs more than once in the input is resolved by the read sequence (the
// first record with that name and the same sequence); alignments that still tie (same name and sequence, e.g. duplicated records)
// are ordered by quality string, mapping quality and path, and an alignment whose name is not in the input goes after all others,
// ordered by name and the same keys. All of this is deterministic: it does not depend on the order the alignments arrive in.
#include <zlib.h>
#include <cstring>
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
#include "vg/vg.pb.h"

namespace fqorder {

inline uint64_t fnv1a(const char *p, size_t n) {
    uint64_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < n; ++i) { h ^= (unsigned char) p[i]; h *= 1099511628211ULL; }
    return h;
}

// one line of a (gzipped or plain) file, without the end of line; false at the end of the file
inline bool gz_line(gzFile f, std::string &line) {
    line.clear();
    char buf[1 << 16];
    while (gzgets(f, buf, sizeof buf) != nullptr) {
        size_t n = std::strlen(buf);
        const bool eol = n > 0 && buf[n - 1] == '\n';
        if (eol) --n;
        line.append(buf, n);
        if (eol) break;
    }
    if (!line.empty() && line.back() == '\r') line.pop_back();
    return !line.empty() || !gzeof(f);
}

class FastqReader {
public:
    explicit FastqReader(const std::string &fn) : fn_(fn) {
        f_ = gzopen(fn.c_str(), "rb");
        if (!f_) throw std::runtime_error("cannot open " + fn);
        gzbuffer(f_, 1 << 20);
    }
    ~FastqReader() { if (f_) gzclose(f_); }
    FastqReader(const FastqReader &) = delete;
    FastqReader &operator=(const FastqReader &) = delete;
    // next record: name (vg's rule) and sequence; false at the end
    bool next(std::string &name, std::string &seq) {
        std::string &h = hdr_;
        do { if (!gz_line(f_, h)) return false; } while (h.empty());     // tolerate blank lines between records
        if (h[0] != '@' && h[0] != '>') throw std::runtime_error("unexpected record start '" + h.substr(0, 1) + "' in " + fn_);
        const bool fasta = h[0] == '>';
        const size_t div = h.find_first_of(" \t");
        name.assign(h, 1, div == std::string::npos ? std::string::npos : div - 1);
        if (!gz_line(f_, seq)) throw std::runtime_error("truncated record " + name + " in " + fn_);
        if (!fasta) {
            if (!gz_line(f_, tmp_) || !gz_line(f_, tmp_)) throw std::runtime_error("truncated record " + name + " in " + fn_);
        }
        return true;
    }
private:
    std::string fn_, hdr_, tmp_;
    gzFile f_ = nullptr;
};

// The permutation that puts `alns` into input order: result[k] = index (into alns) of the k-th alignment. *unmatched = number of
// alignments whose name is not in the input. Throws std::runtime_error when a FASTQ cannot be read.
inline std::vector<size_t> input_order(const std::vector<vg::Alignment> &alns, const std::string &fq1, const std::string &fq2, size_t *unmatched = nullptr) {
    constexpr uint64_t NONE = ~0ULL;
    struct Slot { uint64_t first = NONE, firstHash = 0; std::unordered_map<uint64_t, uint64_t> more; };   // more: sequence hash -> index of the first later record with it
    std::unordered_map<std::string_view, Slot> slot;
    slot.reserve(alns.size() * 2 + 16);
    for (const auto &a : alns) slot.emplace(std::string_view(a.name()), Slot());

    auto record = [&](const std::string &name, const std::string &seq, uint64_t idx) {
        auto it = slot.find(std::string_view(name));
        if (it == slot.end()) return;
        Slot &s = it->second;
        const uint64_t h = fnv1a(seq.data(), seq.size());
        if (s.first == NONE) { s.first = idx; s.firstHash = h; }
        else s.more.emplace(h, idx);              // emplace keeps the first record with this sequence
    };
    {
        std::string n1, s1, n2, s2;
        if (fq2.empty()) {
            FastqReader r(fq1);
            for (uint64_t i = 0; r.next(n1, s1); ++i) record(n1, s1, i);
        } else {                                 // paired files: read in lockstep, as the mapper does
            FastqReader r1(fq1), r2(fq2);
            bool m1 = true, m2 = true;
            for (uint64_t i = 0; m1 || m2; ++i) {
                if (m1 && (m1 = r1.next(n1, s1))) record(n1, s1, 2 * i);
                if (m2 && (m2 = r2.next(n2, s2))) record(n2, s2, 2 * i + 1);
            }
        }
    }

    const size_t n = alns.size();
    std::vector<uint64_t> key(n, NONE);
    size_t nun = 0;
    for (size_t j = 0; j < n; ++j) {
        const Slot &s = slot.find(std::string_view(alns[j].name()))->second;
        if (s.first == NONE) { ++nun; continue; }
        uint64_t k = s.first;
        if (!s.more.empty()) {
            const uint64_t h = fnv1a(alns[j].sequence().data(), alns[j].sequence().size());
            if (h != s.firstHash) {
                const auto m = s.more.find(h);
                if (m != s.more.end()) k = m->second;
            }
        }
        key[j] = k;
    }
    if (unmatched) *unmatched = nun;

    std::vector<size_t> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::stable_sort(perm.begin(), perm.end(), [&](size_t x, size_t y) {
        if (key[x] != key[y]) return key[x] < key[y];
        const vg::Alignment &a = alns[x], &b = alns[y];
        if (key[x] == NONE && a.name() != b.name()) return a.name() < b.name();
        if (a.sequence() != b.sequence()) return a.sequence() < b.sequence();
        if (a.quality() != b.quality()) return a.quality() < b.quality();
        if (a.mapping_quality() != b.mapping_quality()) return a.mapping_quality() < b.mapping_quality();
        return a.path().SerializeAsString() < b.path().SerializeAsString();
    });
    return perm;
}

// reorders v by perm (result[k] = v[perm[k]])
template <class T>
inline void apply_order(std::vector<T> &v, const std::vector<size_t> &perm) {
    std::vector<T> out;
    out.reserve(v.size());
    for (size_t k : perm) out.push_back(std::move(v[k]));
    v.swap(out);
}

}  // namespace fqorder
