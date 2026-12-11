#pragma once
// Compact, path-independent read data of the TrailMix sampler (ajvar MCMC mode and `vgan trailmix`).
//
// The old precompute stored, for every read and every precomputed path, a copy of the read's per-column values
// (AlignmentInfo::detailMap, ~88 B x read length x 280-12,850 paths). Those copies differ between paths only through one
// bit per alignment chunk: is the chunk's graph node on the path ("supported") or not. Here every read stores its columns
// once, with the value of the unsupported case and what the supported case needs, and a path is a bit set over the graph
// nodes the reads touch, built when the sampler first visits the path (Model::membership). The per-column numbers are
// produced by the same expressions as before, so every likelihood is bit-identical.
//
//   ReadStore   model independent (GAM, graph, quality tables): built once per run and shared by the models.
//   Model       per precompute call: the damage/error table of each column class (depends on the model's damage
//               profiles), the path list with its pruned flags, and the lazily built path membership.
#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace tmpc {

// One alignment column of a read.
//  special = 1: an N / soft clip / gap column; on a supported path it contributes `sup` (the old BaseInfo::logLikelihood).
//  special = 0: a regular column; on a supported path it contributes log(sum_bs P_HKY(bs | ref, t) P(read | bs)) where
//               P(read | bs) is the class table row `cls` of the model and ref is "ACGT"[refc] (refc 4: any other base).
//  On an unsupported path every column contributes `unsup`.
struct Base {
    double unsup;
    double sup;
    int32_t cls;
    uint8_t refc;
    uint8_t special;
};

// Precompute checks that the old code ran on every path (they throw); kept as (chunk, kind) and evaluated per model,
// because whether a supported/unsupported case occurs at a chunk depends on the model's path list.
enum ViolationKind : uint8_t { V_SUP_N = 1, V_SUP_S = 2, V_UNSUP_INF = 3, V_UNSUP_BAD = 4, V_NORMAL_CHECK = 5 };

struct Read {
    std::vector<uint32_t> chunkNode;   // compact graph-node index of every alignment chunk
    std::vector<uint32_t> chunkEnd;    // end of every chunk in `bases`
    std::vector<Base> bases;
    std::vector<std::pair<uint32_t, uint8_t>> violations;   // normally empty
    // columns needed to re-evaluate V_NORMAL_CHECK (only filled when that check can fire: mappability or P(mapped) > 1)
    struct NormalCheck { uint32_t base; char readc; char refb; int bq; int Lseq; int di; double pcm; double mappability; };
    std::vector<NormalCheck> normalChecks;
};

struct ClassKey {      // P(read base | post-mutation base) depends on these only
    int readBaseIX;    // 0..3 (non-ACGT read bases count as A, as before)
    int bq;            // base quality (index into qscore_vec)
    int Lseq;          // read length (row of subDeamDiNuc)
    int di;            // damage index (column of subDeamDiNuc)
    bool operator<(const ClassKey &o) const {
        if (readBaseIX != o.readBaseIX) return readBaseIX < o.readBaseIX;
        if (bq != o.bq) return bq < o.bq;
        if (Lseq != o.Lseq) return Lseq < o.Lseq;
        return di < o.di;
    }
    bool operator==(const ClassKey &o) const { return readBaseIX == o.readBaseIX && bq == o.bq && Lseq == o.Lseq && di == o.di; }
};

struct ReadStore {
    // identity of the inputs it was built from (ajvar builds it once and reuses it for models A, B and K)
    std::string gamfile;
    long long gamSize = -1, gamMtime = -1;
    const void *graph = nullptr;
    size_t nPathsScanned = 0;
    uint64_t inputsHash = 0;   // tables and path lists it depends on (tm_read_store: read_store_inputs_hash)

    std::vector<Read> reads;
    std::vector<std::string> seq, quality;
    std::vector<int32_t> mapq;
    std::vector<char> paired;

    std::vector<long long> nodeID;                 // compact graph node -> graph node id
    std::vector<std::string> sidName;              // interned path names of nodepaths (of the touched nodes)
    std::vector<std::vector<uint32_t>> sidNodes;   // sid -> sorted compact nodes whose nodepaths list it
    std::vector<ClassKey> classKey;                // class id -> key
    size_t nBases = 0;
    double buildSeconds = 0;
};

struct Model {
    uint64_t uid = 0;                                // unique per precompute call in this process (cache keys)
    std::shared_ptr<const ReadStore> store;
    std::vector<std::array<double, 4>> dse, dseND;   // per class: P(read | bs) with the endogenous / the modern damage

    // the old detailMap keys: every name of the precompute's path list (slot = its index); keep[slot] = it passed the
    // pruned-set test (otherwise its entry existed but stayed empty); pid[slot] = pathNameToID[name] (kept slots only)
    std::unordered_map<std::string, int> slotOfName;
    std::vector<char> keep;
    std::vector<int> pid;
    std::vector<std::vector<uint32_t>> sidsOfPid;    // path id -> the interned names that map to it

    // membership[slot]: bit set over the compact graph nodes (built on first use; NOT thread-safe: build before parallel loops)
    mutable std::vector<std::vector<uint64_t>> member;
    mutable std::vector<char> built;
    mutable size_t nBuilt = 0;

    int slot(const std::string &name) const {
        auto it = slotOfName.find(name);
        return it == slotOfName.end() ? -1 : it->second;
    }
    const uint64_t *membership(int s) const {
        if (!built[s]) {
            std::vector<uint64_t> bits((store->nodeID.size() + 63) / 64, 0);
            for (uint32_t sid : sidsOfPid[pid[s]])
                for (uint32_t c : store->sidNodes[sid]) bits[c >> 6] |= (uint64_t) 1 << (c & 63);
            member[s] = std::move(bits);
            built[s] = 1;
            ++nBuilt;
        }
        return member[s].data();
    }
    static bool test(const uint64_t *bits, uint32_t c) { return (bits[c >> 6] >> (c & 63)) & 1; }
};

}  // namespace tmpc
