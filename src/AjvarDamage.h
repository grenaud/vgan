#pragma once
// ajvar: post-mortem deamination estimation from a GAM aligned to the TrailMix mtDNA pangenome.
//
// The mixture has an endogenous (deaminated) and a contaminant (≈ not deaminated) source. The damage measured on ALL reads is
//     overall(d) = pi_e * endo(d) + (1 - pi_e) * contam(d),   contam(d) = kappa * endo(d)
// so   endo(d) = overall(d) / (pi_e + (1 - pi_e) * kappa)
// (e.g. 50 % endogenous, overall C>T 0.15 at the terminal base, kappa = 0 -> endogenous 0.30).
// pi_e is the fraction of READS that are endogenous: at distance d from a read end every read contributes the same number of
// bases (one), so the read fraction is the right weight for the terminal positions that carry the damage.
#include <array>
#include <cstdint>
#include <random>
#include <string>
#include <vector>
#include "bdsg/hash_graph.hpp"

namespace ajvar_ {

// Substitution counts at one fixed distance from a read end. Indices are A,C,G,T = 0..3; c[g][r] = graph base g, read base r.
using SubCounts = std::array<std::array<uint64_t, 4>, 4>;

struct EndCounts {
    int L = 40;                          // number of positions from each end that are tabulated
    std::vector<SubCounts> end5, end3;   // [d] = distance d from the 5' / 3' end (d = 0 is the terminal base)
    SubCounts interior{};                // bases at least L from both ends: baseline (divergence, errors)
    uint64_t n_reads = 0, n_bases = 0;
};

// One substitution type (e.g. C>T) at one end: counts, baseline, and the fitted excess over the baseline
//     p(d) = b + A1 exp(-d/tau1) + A2 exp(-d/tau2)      (A2 = 0 when one exponential describes the data)
// A sharp terminal component plus a long shoulder is the typical shape of post-mortem damage (Briggs et al.).
struct EndCurve {
    std::string name;                    // "5p_CT", "3p_GA", "3p_CT"
    std::vector<double> n, k;            // observations of the reference base, and how many show the substitution
    double base = 0.0;                   // interior baseline rate b
    double base_n = 0.0;
    double A1 = 0.0, tau1 = 1.0, A2 = 0.0, tau2 = 10.0;
    double A = 0.0, tau = 1.0;           // summaries: excess at d = 0 (A1 + A2) and amplitude-weighted decay length (bases)
    bool two_component = false;
    double A_lo = 0.0, A_hi = 0.0;       // 95 % bootstrap interval of A
    double tau_lo = 0.0, tau_hi = 0.0;
    struct Draw { double A1, tau1, A2, tau2; };
    std::vector<Draw> draws;             // parametric-bootstrap draws (point estimate NOT included)
    double raw_rate(int d) const { return n[d] > 0 ? k[d] / n[d] : 0.0; }
    double excess(int d) const;          // fitted excess at distance d
};

struct DamageData {
    int L = 40;
    std::string library = "double";      // "double": C>T at 5', G>A at 3'.  "single": C>T at both ends
    bool library_auto = true;
    bool detected = false;               // significant terminal excess found
    EndCurve ct5, ga3, ct3;
    uint64_t n_reads = 0, n_bases = 0;
    const EndCurve &three() const { return library == "single" ? ct3 : ga3; }
};

// A damage profile that can be handed to Damage::initDeamProbabilities (via .prof files) or used directly.
struct Profile {
    std::vector<double> five;            // [d] C>T probability at distance d from the 5' end
    std::vector<double> three;           // [d] G>A (double) or C>T (single) at distance d from the 3' end (d = 0 is the last base)
    bool three_is_ga = true;
    // Interior (non-terminal) substitution rate of the same type. It is NOT part of five/three (those are the excess over it; the consensus
    // model handles the baseline separately), but the profiles handed to the TrailMix sampler must contain it: with a zero plateau every
    // C>T / G>A mismatch away from the read ends is only a sequencing error (1e-6) and the per-read likelihood saturates for heavily deaminated reads.
    double base_five = 0.0, base_three = 0.0;
};

// Count substitutions by distance from the read ends. Strand-aware by construction (a GAM stores the read in sequencing
// orientation and the path in the orientation the read walks the graph).
EndCounts count_end_substitutions(const std::string &gam_file, const bdsg::HashGraph &graph, int L, unsigned min_mapq, unsigned min_len);

// Fit the damage curves. library = "double" | "single" | "auto". rng seeds the parametric bootstrap.
// threads: the bootstrap fits run in parallel (the random draws are made serially first; the result does not depend on the thread count).
DamageData estimate_damage(const EndCounts &counts, const std::string &library, unsigned n_boot, std::mt19937_64 &rng, int threads = 1);

// pi_e = fraction of reads that are endogenous; kappa = contaminant deamination relative to the endogenous one.
// draw < 0 -> point estimate, otherwise bootstrap draw index (taken modulo the number of draws).
Profile endogenous_profile(const DamageData &d, double pi_e, double kappa, int draw = -1);
Profile overall_profile(const DamageData &d, int draw = -1);
Profile scaled_profile(const Profile &p, double factor);

// Writes <stem>_5p.prof and <stem>_3p.prof in the 12-column format read by Damage::initDeamProbabilities. The last row is the
// baseline (zero) because Damage replicates the last row out to the maximum fragment length.
void write_prof_files(const Profile &p, const std::string &path5p, const std::string &path3p, int rows);

// Human-readable table (one row per end/substitution/distance) with counts, raw and fitted rates.
void write_damage_table(const DamageData &d, const std::string &path);

} // namespace ajvar_
