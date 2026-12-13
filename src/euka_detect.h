#pragma once
// euka_detect.h -- the group detection rule of euka, in one place (used by readGAM_Euka.h and both output paths of Euka.cpp).
//
// classic  (vgan <= 4.0.3): a group is detected iff
//     #(bins with entropy > E and int(coverage) == 0) <= maxBins,  #(bins with entropy > E) >= minBins,  reads >= minFrag.
//   Bin coverage is in read equivalents (a read adds 1/#nodes of its path to every node it touches), so int(coverage) == 0
//   also flags bins touched by part of a read; and a fixed maxBins cannot fit every sequencing depth: at low depth a true
//   group leaves many bins empty, at high depth cross-mapped reads from related taxa fill some bins of a wrong group.
//
// adaptive (--detect adaptive): a bin is EMPTY iff no read touched it (coverage == 0.0), and a group is detected iff
//   1. reads >= minFrag                                          (absolute floor)
//   2. reads >= minRelAbund * N                                  (N = reads assigned to all groups of the sample: the noise
//                                                                 from cross-mapping grows with N, as for quicksand's FamPct)
//   3. empty <= max( emptyK * nb * exp(-emptyC * reads / nb) + emptySlack ,  depthA - depthB * log10(N / depthN0) )
//                                                                (nb bins; first term: empty bins expected if the group's
//                                                                 reads fell uniformly; second: depth-dependent allowance)
//   4. NOT ( >= blockShare of the coverage lies in ONE contiguous run of touched bins AND >= blockMin bins are untouched )
//                                                                (reads of other taxa pile up in one conserved stretch of
//                                                                 the reference, e.g. Grapsoidea bins 3-6, Papilionoidea
//                                                                 bin 1 in the benchmark; reads of a present taxon scatter)
//   minBins / entropy keep their meaning (bins with entropy <= E are ignored in 3 and in the bin count).
#include <vector>
#include <tuple>
#include <cmath>
#include <algorithm>
#include <string>

struct EukaDetectParams {
    bool adaptive = false;
    // shared
    unsigned int minFrag = 10;
    unsigned int minBins = 6;
    double entropy = 1.17;
    // classic
    int maxBins = 0;
    // adaptive
    double minRelAbund = 0.005;
    double emptyK = 0.5;
    double emptyC = 0.5;
    double emptySlack = 1.0;
    double depthA = 8.0;
    double depthB = 6.0;
    double depthN0 = 577.5;    // reference N (median assigned reads of the benchmark samples); only shifts depthA
    double blockShare = 0.75;
    int blockMin = 5;          // <= 0 disables rule 4
};
// adaptive defaults above = the single setting that matched or beat quicksand (same database) at every depth, for mammals and
// for all tetrapod+arthropod groups, with no false call on the 450 main benchmark samples (score/v6_zero, euka_adaptive.py):
//   HYBD;entropy=0;minFrag=5;minBins=0;r=0.005;c=0.5;k=0.5;s=1;a=8;b=6;q=0.75;zc=5
// adaptive mode also changes the defaults of the shared filters to minFrag 5, minBins 0, entropy 0 (unless given).

inline EukaDetectParams EUKA_DETECT;   // set once from the command line (Euka::run)

// chunk: (first node, last node, entropy, coverage) per bin; the last element of a clade's chunk vector is not a bin.
inline bool euka_group_detected(const std::vector<std::tuple<int, int, double, double>> &chunk, unsigned int reads,
                                double totalReads, const EukaDetectParams &p = EUKA_DETECT) {
    if (reads < p.minFrag) return false;
    const size_t nbins = chunk.empty() ? 0 : chunk.size() - 1;
    unsigned int nhi = 0, empty = 0;
    int touched = 0;
    double total = 0.0, run = 0.0, bestRun = 0.0;        // rule 4 is judged on all bins
    for (size_t k = 0; k < nbins; k++) {
        const double cov = std::get<3>(chunk[k]);
        if (cov > 0.0) { touched++; total += cov; run += cov; bestRun = std::max(bestRun, run); }
        else run = 0.0;
        if (std::get<2>(chunk[k]) > p.entropy) {
            nhi++;
            if (p.adaptive ? !(cov > 0.0) : (static_cast<int>(cov) == 0)) empty++;
        }
    }
    if (nhi < p.minBins) return false;
    if (!p.adaptive) return (int)empty <= p.maxBins;

    if (reads < p.minRelAbund * totalReads) return false;
    const double nb = std::max<double>(nbins, 1.0);
    double allow = p.emptyK * nhi * std::exp(-p.emptyC * reads / nb) + p.emptySlack;
    if (p.depthB != 0.0 && totalReads > 0)
        allow = std::max(allow, p.depthA - p.depthB * std::log10(totalReads / p.depthN0));
    if (empty > allow + 1e-9) return false;
    const int untouched = (int)nbins - touched;
    if (p.blockMin > 0 && total > 0.0 && bestRun / total >= p.blockShare - 1e-9 && untouched >= p.blockMin) return false;
    return true;
}

// N = reads assigned to all groups (clade_vec holds 6 entries per group, the group itself at i*6+1)
template <class CladeVecPtr>
inline double euka_sum_counts(const CladeVecPtr &clade_vec, size_t ngroups) {
    double s = 0.0;
    for (size_t i = 0; i < ngroups; i++) s += clade_vec->at(i * 6 + 1)->count;
    return s;
}
