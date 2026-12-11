#pragma once
#include "soibean.h"
#include "bdsg/hash_graph.hpp"
#include "vg/vg.pb.h"
#include "vg/io/basic_stream.hpp"
#include "vg/io/alignment_emitter.hpp"
#include "vg/io/alignment_io.hpp"
#include "vg/io/json2pb.h"
#include "vg/io/stream.hpp"
#include "vg/io/vpkg.hpp"
#include "vg/io/protobuf_iterator.hpp"
#include "utility.hpp"
#include "alignment.hpp"
#include "AlignmentInfo.h"
#include "libgab.h"
#include "vgan_utils.h"
#include "MCMC.h"
#include "TMPrecompute.h"
#include <omp.h>
#include <sys/stat.h>
#include <chrono>
#include <map>
#include <set>
#include <exception>
//#define DEBUG_LLS
//#define DEBUGANALYSEGAM
//#define DEBUGDAMAGE
//#define DEBUGLLM
//#define LOG_INTERMEDIATE_VALUES

#ifdef LOG_INTERMEDIATE_VALUES
    #define LOG_VALUE(var, value, name, read_base, ref_base, bpd) \
        std::cerr << "Variable: " << #var << " = " << std::setprecision(20) << value \
                  << ", Name: " << name \
                  << ", Read Base: " << read_base \
                  << ", Ref Base: " << ref_base \
                  << ", BPD: [" << bpd[0] << ", " << bpd[1] << ", " << bpd[2] << ", " << bpd[3] << "]" \
                  << std::endl;
#else
    #define LOG_VALUE(var, value, name, read_base, ref_base, bpd)
#endif


using namespace std;
using namespace google::protobuf;
namespace fs = std::filesystem;

// ===================================================================================================================
// TrailMix / ajvar precompute (see TMPrecompute.h for the layout).
//
// Every number is produced by the same expression, with the same arguments, as in the old per-path loop of this function
// (kept in git history; the column classification order N -> S -> gap -> regular is unchanged), so the sampler's
// likelihoods are bit-identical. What changed:
//  * the read data are stored once per read instead of once per (read, path); a path is a bit set over graph nodes
//    (Model::membership), built when the sampler first uses it;
//  * the read data do not depend on the model, so ajvar builds them once and reuses them for models A, B and K
//    (tm_read_store); only the small per-class damage/error table and the path flags are rebuilt per model;
//  * the path-name sanitizer (3 std::regex per read x chunk x path, 97 % of the old run time) runs once per name
//    (it is idempotent on the already-sanitized names it receives: checked on all 12,849 ajvardb and 126 publication names);
//  * the reads are processed in parallel (results written to per-read slots in GAM order).
// ===================================================================================================================

namespace tmpc_detail {

struct NodeInfoPC { double mappability; };

// P(read base | post-mutation base bs) of one column class with the model's damage (subDeamDiNuc) and the modern damage
// (dmg_none): the expressions of the old precompute, unchanged.
// The rows are computed for every class up front, while the old code evaluated them only for columns on a kept, supporting path.
// The damage tables have no row for a read length outside MINLENGTHFRAGMENT..MAXLENGTHFRAGMENT (rows below are empty, the table
// ends at MAXLENGTHFRAGMENT): for such a class nothing is read, the row is NaN and false is returned (precompute_GAM then checks that
// no kept path supports a column of that class; the old code read past the table there).
static inline bool class_row_in_range(const tmpc::ClassKey &k, const vector<vector<diNucleotideProb>> &tab) {
    return k.Lseq >= 0 && (size_t) k.Lseq < tab.size() && k.di >= 0 && (size_t) k.di < tab[k.Lseq].size();
}
static inline bool class_row(const tmpc::ClassKey &k, const vector<double> &qscore_vec, vector<vector<diNucleotideProb>> &subDeamDiNuc,
                             vector<vector<diNucleotideProb>> &subNone, double out[4], double outND[4]) {
    if (!class_row_in_range(k, subDeamDiNuc) || !class_row_in_range(k, subNone)) {
        for (int bs = 0; bs < 4; bs++) out[bs] = outND[bs] = std::numeric_limits<double>::quiet_NaN();
        return false;
    }
    const int readBaseIX = k.readBaseIX;
    const int base_quality = k.bq;
    for (int bs = 0; bs < 4; bs++) {
        double accDamage = 0.0;
        double accNoDamage = 0.0;
        for (int bd = 0; bd < 4; bd++) {
            double pSeqErr = (bd == readBaseIX) ? (1 - qscore_vec[base_quality]) : (qscore_vec[base_quality] / 3);
            accDamage += subDeamDiNuc[k.Lseq][k.di].p[bs][bd] * pSeqErr;
            accNoDamage += subNone[k.Lseq][k.di].p[bs][bd] * pSeqErr;
        }
        out[bs] = max(0.0001, min(1.0, accDamage));
        outND[bs] = max(0.0001, min(1.0, accNoDamage));
    }
    return true;
}

// the old precompute's BaseInfo::logLikelihood(NoDamage) of a regular supported column. The sampler never reads it; it is
// needed only for the old range check (V_NORMAL_CHECK) and for the BaseInfo verification dump.
static inline void normal_dead_values(char readc, char refc, int base_quality, int Lseq, int di, double p_correctly_mapped, double mappability,
                                      const vector<double> &qscore_vec, vector<vector<diNucleotideProb>> &subDeamDiNuc,
                                      vector<vector<diNucleotideProb>> &subNone, double &ll, double &llND) {
    double probBasePreDamage[4];
    for (int bpd = 0; bpd < 4; bpd++) probBasePreDamage[bpd] = 1e-2;
    for (int bpo = 0; bpo < 4; bpo++) {
        if ("ACGT"[bpo] == refc) probBasePreDamage[bpo] = 1 - qscore_vec[base_quality];
        else probBasePreDamage[bpo] = qscore_vec[base_quality] / 3;
    }
    double probBasePostDamage[4];
    double probBasePostDamage_none[4];
    for (int bpd = 0; bpd < 4; bpd++) { probBasePostDamage[bpd] = 1e-6; probBasePostDamage_none[bpd] = 1e-6; }
    for (int bpd = 0; bpd < 4; bpd++) {
        for (int bpo = 0; bpo < 4; bpo++) {
            double probability = subDeamDiNuc[Lseq][di].p[bpo][bpd];
            double probability_contaminant = subNone[Lseq][di].p[bpo][bpd];
            probBasePostDamage[bpd] += probBasePreDamage[bpo] * probability;
            probBasePostDamage_none[bpd] += probBasePreDamage[bpo] * probability_contaminant;
        }
        probBasePostDamage_none[bpd] = max(0.0001, probBasePostDamage_none[bpd]);
        probBasePostDamage_none[bpd] = min(1.0, probBasePostDamage_none[bpd]);
        probBasePostDamage[bpd] = max(0.0001, probBasePostDamage[bpd]);
        probBasePostDamage[bpd] = min(1.0, probBasePostDamage[bpd]);
    }
    auto nucleotideToIndex = [](char nucleotide) {
        switch (toupper(static_cast<unsigned char>(nucleotide))) {
            case 'A': return 0;
            case 'C': return 1;
            case 'G': return 2;
            case 'T': return 3;
            default:  return 0;
        }
    };
    double log_lik_marg = log(probBasePostDamage[nucleotideToIndex(readc)]);
    double log_lik_marg_no_damage = log(probBasePostDamage_none[nucleotideToIndex(readc)]);
    ll = log_lik_marg + log(p_correctly_mapped) + log(mappability);
    llND = log_lik_marg_no_damage + log(p_correctly_mapped) + log(mappability);
}

static inline long long file_mtime(const string &f) {
    struct stat st;
    return ::stat(f.c_str(), &st) == 0 ? (long long) st.st_mtime : -1;
}
static inline long long file_size(const string &f) {
    struct stat st;
    return ::stat(f.c_str(), &st) == 0 ? (long long) st.st_size : -1;
}

// One read of the GAM -> its columns (model independent). Throws as the old code for an inconsistent alignment.
static void build_read(const bdsg::HashGraph &graph, const vg::Alignment &a, const vector<vector<string>> &nodepaths, const vector<double> &qscore_vec,
                       int minid, Trailmix_struct &d, tmpc::Read &R, vector<tmpc::ClassKey> &keys, vector<long long> &nodeIdOfChunk,
                       std::unordered_map<long long, NodeInfoPC> &nodeMemo) {
    static const std::unordered_map<char, int> nucleotide_index = {{'A', 0}, {'C', 1}, {'G', 2}, {'T', 3}};
    double p_correctly_mapped = 1 - d.incorrect_mapping_vec[a.mapping_quality()];
    p_correctly_mapped = max(p_correctly_mapped, 0.001);

    auto&& [graph_seq, read_seq, mppg_sizes] = reconstruct_graph_sequence(graph, a.path(), a.sequence());
    size_t Lseq = a.sequence().size();

    // reconstruct_graph_sequence() pushes one mppg_sizes entry per EDIT, not per mapping, and every
    // mismatch/indel splits a node match into several edits. Entry i therefore belongs to the mapping
    // (graph node) that owns the i-th edit -- NOT to mapping i.
    vector<int> entry_to_mapping;
    for (int mi = 0; mi < a.path().mapping_size(); ++mi) {
        for (int ei = 0; ei < a.path().mapping(mi).edit_size(); ++ei) {
            entry_to_mapping.push_back(mi);
        }
    }
    if (entry_to_mapping.size() != mppg_sizes.size()) {
        throw std::runtime_error("precompute_GAM: edit count does not match the reconstructed segment count for read " + a.name());
    }

    int colStart = 0;        // column offset of the current chunk in graph_seq/read_seq
    int readPosAtChunk = 0;  // 0-based read position of the chunk's first base
    R.chunkNode.reserve(mppg_sizes.size());
    R.chunkEnd.reserve(mppg_sizes.size());
    R.bases.reserve(read_seq.size());
    nodeIdOfChunk.clear();

    for (int i = 0; i < mppg_sizes.size(); ++i) {
        const long long nID = a.path().mapping()[entry_to_mapping[i]].position().node_id();
        auto itNode = nodeMemo.find(nID);
        if (itNode == nodeMemo.end()) {
            NodeInfoPC ni;
            const int pangenome_base = d.pangenome_map.at(std::to_string(nID));
            ni.mappability = max(0.1, d.mappabilities[pangenome_base]);
            (void) nodepaths.at(nID - minid);   // the old code read this list per chunk (.at: throws for a node outside the graph)
            itNode = nodeMemo.emplace(nID, ni).first;
        }
        const double mappability = itNode->second.mappability;

        // the old code took substr(colStart, mppg_sizes[i]) of both strings (throws past the end, clamps the length)
        if ((size_t) colStart > graph_seq.size() || (size_t) colStart > read_seq.size()) throw std::out_of_range("basic_string::substr");
        const int len = (int) std::min<size_t>(mppg_sizes.at(i), graph_seq.size() - colStart);
        const char *nodeSeq = graph_seq.data() + colStart;
        const char *partReadSeq = read_seq.data() + colStart;

        int readPosEnd = readPosAtChunk;
        for (int s = 0; s < len; ++s) {
            // 0-based read position of this column ('-' columns are deletions: no read base)
            const int readPos = readPosEnd;
            if (partReadSeq[s] != '-') ++readPosEnd;
            const int qualityIndex = std::min<int>(readPos, (int)a.quality().size() - 1);
            const int damageIndex = std::min<int>(readPos, (int)Lseq - 1);
            int base_quality = a.quality()[qualityIndex];

            tmpc::Base b;
            b.cls = -1;
            b.refc = 4;
            b.special = 1;
            b.sup = 0.0;
            // supported case (same order of tests as the old per-path loop)
            if (nodeSeq[s] == 'N' || partReadSeq[s] == 'N') {
                b.sup = log((1-qscore_vec[base_quality]) / 3) + log(p_correctly_mapped) ;
                if (b.sup >= 0.0) R.violations.emplace_back((uint32_t) i, (uint8_t) tmpc::V_SUP_N);
            } else if (nodeSeq[s] == 'S' || partReadSeq[s] == 'S') {
                b.sup = log((1 - qscore_vec[base_quality]) / 3) + log(p_correctly_mapped) ;
                if (b.sup >= 0.0) R.violations.emplace_back((uint32_t) i, (uint8_t) tmpc::V_SUP_S);
            } else if (nodeSeq[s] == '-' || partReadSeq[s] == '-') {
                b.sup = log(0.02);
            } else {
                b.special = 0;
                switch (nodeSeq[s]) { case 'A': b.refc = 0; break; case 'C': b.refc = 1; break; case 'G': b.refc = 2; break; case 'T': b.refc = 3; break; default: b.refc = 4; }
                auto itRB = nucleotide_index.find(partReadSeq[s]);
                tmpc::ClassKey key{itRB != nucleotide_index.end() ? itRB->second : 0, base_quality, (int) Lseq, damageIndex};
                b.cls = (int32_t) keys.size();     // local index; replaced by the global class id after the read pass
                keys.push_back(key);
                // the old range check of the (unused) BaseInfo::logLikelihood can only fire if log(mappability) or
                // log(P(correctly mapped)) is positive (the damage term is a log of a probability <= 1)
                if (mappability > 1.0 || p_correctly_mapped > 1.0) {
                    R.normalChecks.push_back({(uint32_t) R.bases.size(), partReadSeq[s], nodeSeq[s], base_quality, (int) Lseq, damageIndex, p_correctly_mapped, mappability});
                    R.violations.emplace_back((uint32_t) i, (uint8_t) tmpc::V_NORMAL_CHECK);
                }
            }
            // unsupported case
            if (s % 4 != 0) {
                b.unsup = log(1 - (qscore_vec[base_quality])) + log(p_correctly_mapped);
                if (isinf(b.unsup)) R.violations.emplace_back((uint32_t) i, (uint8_t) tmpc::V_UNSUP_INF);
                else if (isnan(b.unsup) || b.unsup > 1e-5) R.violations.emplace_back((uint32_t) i, (uint8_t) tmpc::V_UNSUP_BAD);
            } else {
                b.unsup = log((qscore_vec[50]));
            }
            R.bases.push_back(b);
        }
        R.chunkEnd.push_back((uint32_t) R.bases.size());
        nodeIdOfChunk.push_back(nID);
        colStart += mppg_sizes.at(i);
        readPosAtChunk = readPosEnd;
    }
}

// Fingerprint of everything besides the GAM and the graph that the stored values depend on: the quality and mapping-error tables,
// the mappabilities and the node -> pangenome-position map (by value), minid, and the node path lists (by identity and shape: the
// object, its size and its total number of entries; ajvar and trailmix build them once per run and never change them).
static uint64_t read_store_inputs_hash(const vector<vector<string>> &nodepaths, const vector<double> &qscore_vec, int minid, const Trailmix_struct &d) {
    uint64_t h = 1469598103934665603ULL;
    auto mix = [&h](const void *p, size_t n) { const unsigned char *c = (const unsigned char *) p; for (size_t i = 0; i < n; ++i) { h ^= c[i]; h *= 1099511628211ULL; } };
    auto mixv = [&](const vector<double> &v) { const uint64_t n = v.size(); mix(&n, sizeof n); if (n) mix(v.data(), n * sizeof(double)); };
    mixv(qscore_vec);
    mixv(d.incorrect_mapping_vec);
    mixv(d.mappabilities);
    const uint64_t npm = d.pangenome_map.size(); mix(&npm, sizeof npm);
    for (const auto &kv : d.pangenome_map) { const uint64_t l = kv.first.size(); mix(&l, sizeof l); mix(kv.first.data(), l); mix(&kv.second, sizeof kv.second); }
    mix(&minid, sizeof minid);
    const void *np = (const void *) &nodepaths; mix(&np, sizeof np);
    uint64_t nnp = nodepaths.size(), tot = 0;
    for (const auto &v : nodepaths) tot += v.size();
    mix(&nnp, sizeof nnp); mix(&tot, sizeof tot);
    return h;
}

// Model-independent read data, built once per run (per translation unit) for a given GAM, graph, path lists and tables.
static shared_ptr<const tmpc::ReadStore> tm_read_store(const bdsg::HashGraph &graph, const string &gamfilename, const vector<vector<string>> &nodepaths,
                                                       const vector<double> &qscore_vec, int minid, Trailmix_struct &d) {
    static shared_ptr<const tmpc::ReadStore> cache;
    const long long sz = file_size(gamfilename), mt = file_mtime(gamfilename);
    const uint64_t inputs = read_store_inputs_hash(nodepaths, qscore_vec, minid, d);
    if (cache && cache->gamfile == gamfilename && cache->gamSize == sz && cache->gamMtime == mt && cache->graph == (const void *) &graph
        && cache->nPathsScanned == nodepaths.size() && cache->inputsHash == inputs) {
        return cache;
    }
    cache.reset();
    auto T0 = std::chrono::steady_clock::now();
    auto S = make_shared<tmpc::ReadStore>();
    S->gamfile = gamfilename; S->gamSize = sz; S->gamMtime = mt; S->graph = (const void *) &graph; S->nPathsScanned = nodepaths.size();
    S->inputsHash = inputs;

    std::ifstream gam_file(gamfilename, std::ios::binary);
    vg::io::ProtobufIterator<vg::Alignment> iter(gam_file);

    const int nthreads = std::max<int>(1, (int) d.n_threads);
    const size_t batchSize = 4096;
    vector<vector<tmpc::ClassKey>> readKeys;          // per stored read: its class keys (local order)
    vector<vector<long long>> readNodeIds;            // per stored read: graph node id of each chunk
    std::unordered_map<long long, NodeInfoPC> nodeMemoGlobal;
    int n_reads = 0;

    vector<vg::Alignment> batch;
    batch.reserve(batchSize);
    auto flush = [&]() {
        const size_t n = batch.size();
        if (n == 0) return;
        vector<tmpc::Read> R(n);
        vector<vector<tmpc::ClassKey>> K(n);
        vector<vector<long long>> N(n);
        vector<char> used(n, 0);
        // per-thread node memo (filled with the same values as the global one; merged afterwards)
        vector<std::unordered_map<long long, NodeInfoPC>> memo(nthreads, nodeMemoGlobal);
        std::exception_ptr err = nullptr;
        #pragma omp parallel for num_threads(nthreads) schedule(dynamic, 16)
        for (long j = 0; j < (long) n; ++j) {
            const vg::Alignment &a = batch[j];
            if (a.identity() == 0) continue;
            try {
                build_read(graph, a, nodepaths, qscore_vec, minid, d, R[j], K[j], N[j], memo[omp_get_thread_num()]);
                used[j] = 1;
            } catch (...) {
                #pragma omp critical
                { if (!err) err = std::current_exception(); }
            }
        }
        if (err) std::rethrow_exception(err);
        for (auto &m : memo) for (auto &kv : m) nodeMemoGlobal.emplace(kv.first, kv.second);
        for (size_t j = 0; j < n; ++j) {
            if (!used[j]) continue;
            const vg::Alignment &a = batch[j];
            S->reads.push_back(std::move(R[j]));
            readKeys.push_back(std::move(K[j]));
            readNodeIds.push_back(std::move(N[j]));
            S->seq.push_back(a.sequence());
            S->quality.push_back(a.quality());
            S->mapq.push_back(a.mapping_quality());
            S->paired.push_back(a.read_paired());
        }
        batch.clear();
    };
    for (; iter.has_current(); iter.advance()) {
        ++n_reads;
        if (n_reads % 10 == 0) {
            cerr << "On read: " << (int)(n_reads / 2) << endl;
        }
        batch.push_back(*iter);
        if (batch.size() == batchSize) flush();
    }
    flush();
    gam_file.close();

    // compact graph-node indices (sorted node ids) and class ids (first appearance in GAM order)
    {
        std::set<long long> ids;
        for (auto &v : readNodeIds) ids.insert(v.begin(), v.end());
        S->nodeID.assign(ids.begin(), ids.end());
        std::unordered_map<long long, uint32_t> compact;
        for (size_t c = 0; c < S->nodeID.size(); ++c) compact[S->nodeID[c]] = (uint32_t) c;
        std::map<tmpc::ClassKey, int32_t> classOf;
        for (size_t r = 0; r < S->reads.size(); ++r) {
            auto &R = S->reads[r];
            for (size_t c = 0; c < R.chunkEnd.size(); ++c) R.chunkNode.push_back(compact.at(readNodeIds[r][c]));
            for (auto &b : R.bases) {
                if (b.special) continue;
                const tmpc::ClassKey &k = readKeys[r][b.cls];
                auto it = classOf.find(k);
                if (it == classOf.end()) { it = classOf.emplace(k, (int32_t) S->classKey.size()).first; S->classKey.push_back(k); }
                b.cls = it->second;
            }
            S->nBases += R.bases.size();
            vector<tmpc::ClassKey>().swap(readKeys[r]);
            vector<long long>().swap(readNodeIds[r]);
        }
    }
    // intern the path names listed at the touched nodes: sid -> compact nodes
    {
        std::unordered_map<string, uint32_t> sidOf;
        for (uint32_t c = 0; c < S->nodeID.size(); ++c) {
            for (const auto &path : nodepaths.at(S->nodeID[c] - minid)) {
                auto it = sidOf.find(path);
                if (it == sidOf.end()) {
                    it = sidOf.emplace(path, (uint32_t) S->sidName.size()).first;
                    S->sidName.push_back(path);
                    S->sidNodes.emplace_back();
                }
                auto &v = S->sidNodes[it->second];
                if (v.empty() || v.back() != c) v.push_back(c);
            }
        }
    }
    S->buildSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count();
    cerr << "[precompute] read store: " << S->reads.size() << " reads, " << S->nBases << " columns, " << S->nodeID.size() << " graph nodes, "
         << S->classKey.size() << " column classes, " << S->sidName.size() << " path names; " << S->buildSeconds << " s" << endl;
    cache = S;
    return cache;
}

}  // namespace tmpc_detail

#ifdef AJVAR_DEBUG_HOOKS
// Verification hook (AJVAR_DEBUG_DUMP_BASEINFO=<prefix>): one line per (read, precomputed path) with a 64-bit FNV-1a hash of
// every BaseInfo field the old precompute stored, rebuilt from the compact store, written to <prefix>.<call>.bi
// (call = 0, 1, ... per precompute in this process). Same format as the reference build's dump.
static void dbg_dump_baseinfo(const vector<AlignmentInfo*> &reads, const vector<string> &pathNames, const vector<double> &qscore_vec,
                              vector<vector<diNucleotideProb>> &subDeamDiNuc, Trailmix_struct &d, const vector<char> &readChars, const vector<char> &refChars) {
    const char *pre = std::getenv("AJVAR_DEBUG_DUMP_BASEINFO");
    if (!pre || reads.empty()) return;
    static int call = 0;
    FILE *f = std::fopen((string(pre) + "." + to_string(call++) + ".bi").c_str(), "w");
    if (!f) return;
    const tmpc::Model &M = *reads[0]->tm;
    const tmpc::ReadStore &S = *M.store;
    using BaseInfo = AlignmentInfo::BaseInfo;
    size_t gidx = 0;
    vector<size_t> baseOffset(S.reads.size() + 1, 0);
    for (size_t r = 0; r < S.reads.size(); ++r) baseOffset[r + 1] = baseOffset[r] + S.reads[r].bases.size();
    for (size_t r = 0; r < reads.size(); ++r) {
        const tmpc::Read &R = S.reads[reads[r]->tmRead];
        const size_t off = baseOffset[reads[r]->tmRead];
        double p_correctly_mapped = 1 - d.incorrect_mapping_vec[S.mapq[reads[r]->tmRead]];
        p_correctly_mapped = max(p_correctly_mapped, 0.001);
        for (const auto &pn : pathNames) {
            const int sl = M.slot(pn);
            uint64_t h = 1469598103934665603ULL;
            auto mix = [&](const void *p, size_t n) { const unsigned char *c = (const unsigned char *) p; for (size_t i = 0; i < n; ++i) { h ^= c[i]; h *= 1099511628211ULL; } };
            size_t nb = 0, nch = 0;
            if (sl >= 0 && M.keep[sl]) {
                const uint64_t *bits = M.membership(sl);
                size_t b0 = 0;
                nch = R.chunkEnd.size();
                for (size_t c = 0; c < R.chunkEnd.size(); ++c) {
                    const uint64_t len = R.chunkEnd[c] - b0; mix(&len, sizeof len);
                    const bool sup = tmpc::Model::test(bits, R.chunkNode[c]);
                    const double mappability = max(0.1, d.mappabilities[d.pangenome_map.at(std::to_string(S.nodeID[R.chunkNode[c]]))]);
                    for (size_t b = b0; b < R.chunkEnd[c]; ++b) {
                        const tmpc::Base &x = R.bases[b];
                        BaseInfo bi;
                        bi.referenceBase = refChars[off + b];
                        if (!sup) {
                            bi.readBase = '-'; bi.pathSupport = false; bi.logLikelihood = bi.logLikelihoodNoDamage = x.unsup;
                        } else if (x.special) {
                            bi.readBase = readChars[off + b]; bi.pathSupport = true; bi.logLikelihood = bi.logLikelihoodNoDamage = x.sup;
                        } else {
                            bi.readBase = readChars[off + b]; bi.pathSupport = true;
                            const tmpc::ClassKey &k = S.classKey[x.cls];
                            tmpc_detail::normal_dead_values(bi.readBase, bi.referenceBase, k.bq, k.Lseq, k.di, p_correctly_mapped, mappability, qscore_vec,
                                                            subDeamDiNuc, d.dmg_none.subDeamDiNuc, bi.logLikelihood, bi.logLikelihoodNoDamage);
                            for (int q = 0; q < 4; ++q) { bi.damageSeqErrProb[q] = M.dse[x.cls][q]; bi.damageSeqErrProbNoDamage[q] = M.dseND[x.cls][q]; }
                        }
                        mix(&bi.readBase, 1); mix(&bi.referenceBase, 1); mix(&bi.pathSupport, 1);
                        mix(&bi.logLikelihood, 8); mix(&bi.logLikelihoodNoDamage, 8);
                        mix(bi.damageSeqErrProb, 32); mix(bi.damageSeqErrProbNoDamage, 32);
                        ++nb;
                    }
                    b0 = R.chunkEnd[c];
                }
            }
            std::fprintf(f, "%zu %s %zu %zu %016llx\n", r, pn.c_str(), nch, nb, (unsigned long long) h);
        }
    }
    (void) gidx;
    std::fclose(f);
}

// For the BaseInfo dump only: the read and reference character of every column (the compact store keeps classes).
static void dbg_column_chars(const bdsg::HashGraph &graph, const string &gamfilename, vector<char> &readChars, vector<char> &refChars) {
    std::ifstream gam_file(gamfilename, std::ios::binary);
    vg::io::ProtobufIterator<vg::Alignment> iter(gam_file);
    for (; iter.has_current(); iter.advance()) {
        const vg::Alignment &a = *iter;
        if (a.identity() == 0) continue;
        auto&& [graph_seq, read_seq, mppg_sizes] = reconstruct_graph_sequence(graph, a.path(), a.sequence());
        size_t col = 0;
        for (size_t i = 0; i < mppg_sizes.size(); ++i) {
            const size_t len = std::min<size_t>(mppg_sizes[i], graph_seq.size() - col);
            for (size_t s = 0; s < len; ++s) { readChars.push_back(read_seq[col + s]); refChars.push_back(graph_seq[col + s]); }
            col += mppg_sizes[i];
        }
    }
}
#endif // AJVAR_DEBUG_HOOKS

static vector<AlignmentInfo*>* precompute_GAM(
    const bdsg::HashGraph& graph,
    string gamfilename,
    vector<Clade*>* clade_vec,
    const vector<vector<string>>& nodepaths,
    vector<string>& pathNames,
    const vector<double>& qscore_vec,
    bool trailmix,
    int minid,
    bool singlesource,
    vector<vector<diNucleotideProb>>& subDeamDiNuc,
    shared_ptr<Trailmix_struct> dta = NULL
)
{
    if (gamfilename.empty()) {
        throw std::runtime_error(gamfilename + " is empty. Aborting.");
    }
    if (nodepaths.empty()) {
        throw std::runtime_error("Node paths vector is empty. Aborting.");
    }
    if (pathNames.empty()) {
        throw std::runtime_error("Path names vector is empty. Aborting.");
    }
    if (qscore_vec.empty()) {
        throw std::runtime_error("Quality score vector is empty. Aborting.");
    }
    auto Tm = std::chrono::steady_clock::now();

    // Graph path name -> index into dta->path_names. nodepaths holds the RAW graph path names
    // (e.g. "HV2a1*1") while dta->path_names holds the sanitized ones ("HV2a1_1"), so register both
    // spellings. Names that match neither are skipped; the old operator[] lookup silently inserted
    // them as index 0, which made that unrelated path look supported on those nodes.
    std::unordered_map<std::string, int> pathNameToID;
    for (size_t pi = 0; pi < dta->path_names.size(); ++pi) {
        pathNameToID[dta->path_names[pi]] = pi;
        auto orig = dta->originalPathNames.find(dta->path_names[pi]);
        if (orig != dta->originalPathNames.end()) {
            pathNameToID[orig->second] = pi;
        }
    }

    // The path list: sanitizer once per name (the old per-chunk calls are no-ops after the first, see above), the
    // pruned-set test of every path (paths outside the search space and with their parent outside it got an empty entry),
    // and the path id of every kept path, in the same order as before.
    auto M = make_shared<tmpc::Model>();
    { static uint64_t next_uid = 0; M->uid = ++next_uid; }
    M->keep.assign(pathNames.size(), 0);
    M->pid.assign(pathNames.size(), 0);
    {
        auto sanitize = [](std::string& path_name) {
            std::regex pattern2("^([A-Za-z])_$");
            path_name = std::regex_replace(path_name, pattern2, "$1");
            std::regex pattern3("\\+([0-9]+)\\+\\(([0-9]+)\\)");
            path_name = std::regex_replace(path_name, pattern3, "_$1__$2_");
            std::replace(path_name.begin(), path_name.end(), '+', '_');
            std::replace(path_name.begin(), path_name.end(), '\'', '_');
            std::replace(path_name.begin(), path_name.end(), '*', '_');
            std::replace(path_name.begin(), path_name.end(), '@', '_');
            std::replace(path_name.begin(), path_name.end(), '(', '_');
            std::replace(path_name.begin(), path_name.end(), ')', '_');
            if (!path_name.empty() && path_name.back() == '*') {
                path_name.back() = '_';
            }
            if (path_name.size() == 1) {
                path_name += "_";
            }
            std::regex patternEnd("\\.(1|2)$");
            path_name = std::regex_replace(path_name, patternEnd, "");
        };
        MCMC mcmc;
        for (size_t m = 0; m < pathNames.size(); ++m) {
            sanitize(pathNames[m]);
            if (!M->slotOfName.emplace(pathNames[m], (int) m).second) {
                throw std::runtime_error("precompute_GAM: duplicate path name " + pathNames[m]);
            }
            auto p = dta->tree->nodes[dta->path_node_map[pathNames[m]]];
            bool in_pruned = mcmc.is_in_pruned_set(p, dta);
            bool in_pruned_parent = true;
            if (p->parent) {
                in_pruned_parent = mcmc.is_in_pruned_set(p->parent, dta);
            }
            if (!in_pruned && !in_pruned_parent) {
                continue;
            }
            M->keep[m] = 1;
            M->pid[m] = pathNameToID[pathNames[m]];
        }
    }
    M->member.assign(pathNames.size(), {});
    M->built.assign(pathNames.size(), 0);

    // model-independent read data (built once per run)
    M->store = tmpc_detail::tm_read_store(graph, gamfilename, nodepaths, qscore_vec, minid, *dta);
    const tmpc::ReadStore &S = *M->store;

    // interned graph path names -> path ids of this path list
    M->sidsOfPid.assign(dta->path_names.size() + 1, {});
    for (uint32_t sid = 0; sid < S.sidName.size(); ++sid) {
        auto it = pathNameToID.find(S.sidName[sid]);
        if (it != pathNameToID.end()) {
            if ((size_t) it->second >= M->sidsOfPid.size()) M->sidsOfPid.resize(it->second + 1);
            M->sidsOfPid[it->second].push_back(sid);
        }
    }

    // per-class damage/error rows of this model
    M->dse.resize(S.classKey.size());
    M->dseND.resize(S.classKey.size());
    vector<char> classOutOfRange;    // classes without a damage-table row (read length outside MINLENGTHFRAGMENT..MAXLENGTHFRAGMENT)
    for (size_t c = 0; c < S.classKey.size(); ++c) {
        if (!tmpc_detail::class_row(S.classKey[c], qscore_vec, subDeamDiNuc, dta->dmg_none.subDeamDiNuc, M->dse[c].data(), M->dseND[c].data())) {
            if (classOutOfRange.empty()) classOutOfRange.assign(S.classKey.size(), 0);
            classOutOfRange[c] = 1;
        }
    }
    // Such a row must never be used: the sampler reads a class row only on a kept path that supports the column's chunk. Check that
    // (rare: ajvar drops these reads at ingestion; `vgan trailmix` keeps them). Builds the membership of every kept path when it runs.
    if (!classOutOfRange.empty()) {
        size_t nOut = 0;
        for (char o : classOutOfRange) nOut += o;
        cerr << "[precompute] " << nOut << " column classes have a read length outside the damage table (" << dta->dmg.MINLENGTHFRAGMENT << ".."
             << dta->dmg.MAXLENGTHFRAGMENT << " bp); checking that no path in the search space supports them" << endl;
        for (size_t r = 0; r < S.reads.size(); ++r) {
            const tmpc::Read &R = S.reads[r];
            size_t b0 = 0;
            for (size_t c = 0; c < R.chunkEnd.size(); b0 = R.chunkEnd[c], ++c) {
                bool hit = false;
                for (size_t b = b0; b < R.chunkEnd[c] && !hit; ++b) hit = !R.bases[b].special && classOutOfRange[R.bases[b].cls];
                if (!hit) continue;
                for (size_t m = 0; m < pathNames.size(); ++m) {
                    if (M->keep[m] && tmpc::Model::test(M->membership((int) m), R.chunkNode[c]))
                        throw std::runtime_error("precompute_GAM: read " + to_string(r) + " of length " + to_string(S.seq[r].size()) +
                                                 " is outside the damage tables (" + to_string(dta->dmg.MINLENGTHFRAGMENT) + ".." +
                                                 to_string(dta->dmg.MAXLENGTHFRAGMENT) + " bp) and lies on path " + pathNames[m]);
                }
            }
        }
    }

    // the old precompute's range checks, where a kept path takes the corresponding branch (normally nothing to check).
    // Note: a single violation builds the membership bit sets of ALL kept paths (anySup / anyUnsup need every kept path), i.e. the
    // lazy membership is lost for that model. Kept that way on purpose: violations do not occur on valid input, and when they do the
    // run usually ends with the old exception anyway.
    for (size_t r = 0; r < S.reads.size(); ++r) {
        const tmpc::Read &R = S.reads[r];
        for (const auto &v : R.violations) {
            const uint32_t node = R.chunkNode[v.first];
            bool anySup = false, anyUnsup = false;
            for (size_t m = 0; m < pathNames.size(); ++m) {
                if (!M->keep[m]) continue;
                if (tmpc::Model::test(M->membership((int) m), node)) anySup = true; else anyUnsup = true;
            }
            switch (v.second) {
                case tmpc::V_SUP_N: if (anySup) throw std::runtime_error("info.loglikelihood is greater than 0 N"); break;
                case tmpc::V_SUP_S: if (anySup) throw std::runtime_error("info.loglikelihood is greater than 0 SSS"); break;
                case tmpc::V_UNSUP_INF: if (anyUnsup) throw runtime_error("THIS IS INF"); break;
                case tmpc::V_UNSUP_BAD: if (anyUnsup) throw runtime_error("UNSUPPORTED SHOULD NOT HAPPEN"); break;
                case tmpc::V_NORMAL_CHECK:
                    if (anySup) {
                        for (const auto &nc : R.normalChecks) {
                            if (nc.base < (v.first == 0 ? 0 : R.chunkEnd[v.first - 1]) || nc.base >= R.chunkEnd[v.first]) continue;
                            double ll, llND;
                            tmpc_detail::normal_dead_values(nc.readc, nc.refb, nc.bq, nc.Lseq, nc.di, nc.pcm, nc.mappability, qscore_vec,
                                                            subDeamDiNuc, dta->dmg_none.subDeamDiNuc, ll, llND);
                            if (ll >= 1e-2) {
                                cerr << "info.logLikelihood: " << ll << endl;
                                throw std::runtime_error("info.loglikelihood is greater than 0 D");
                            }
                        }
                    }
                    break;
            }
        }
    }
    // membership built for the checks above is kept; reset the counter so it reports the sampler's own use
    M->nBuilt = 0;
    for (auto &b : M->built) if (b) ++M->nBuilt;

    vector<AlignmentInfo*>* read_vec = new vector<AlignmentInfo*>();
    read_vec->reserve(S.reads.size());
    for (size_t r = 0; r < S.reads.size(); ++r) {
        AlignmentInfo* ai = new AlignmentInfo();
        ai->seq = S.seq[r];
        ai->mapping_quality = S.mapq[r];
        ai->quality_scores = S.quality[r];
        ai->is_paired = S.paired[r];
        ai->tm = M;
        ai->tmRead = (uint32_t) r;
        read_vec->emplace_back(ai);
    }
    size_t nKept = 0;
    for (char k : M->keep) nKept += k;
    cerr << "[precompute] model tables: " << pathNames.size() << " paths (" << nKept << " in the search space), " << S.classKey.size()
         << " column classes; " << std::chrono::duration<double>(std::chrono::steady_clock::now() - Tm).count() << " s" << endl;

#ifdef AJVAR_DEBUG_HOOKS
    if (std::getenv("AJVAR_DEBUG_DUMP_BASEINFO")) {
        vector<char> readChars, refChars;
        dbg_column_chars(graph, gamfilename, readChars, refChars);
        dbg_dump_baseinfo(*read_vec, pathNames, qscore_vec, subDeamDiNuc, *dta, readChars, refChars);
    }
#endif
    return read_vec;
}  // end of static function

static vector<AlignmentInfo*>* precompute_GAM_trailmix(shared_ptr<Trailmix_struct>& dta) {
    assert(!dta->path_names.empty());
    assert(!dta->qscore_vec.empty());
    vector<Clade*>* null_clade_vec = NULL;

    return precompute_GAM(dta->graph,
                          dta->rpvg_gamfilename,
                          null_clade_vec,
                          dta->nodepaths,
                          dta->path_names,
                          dta->qscore_vec,
                          true,
                          dta->minid,
                          true,
                          dta->dmg.subDeamDiNuc,
                          dta);
}

