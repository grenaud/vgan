#pragma once
// ajvar: endogenous-genome inference from a mixture of endogenous (deaminated, short) and contaminant (modern, long) reads.
//
// The mtDNA pangenome is a multiple-sequence-alignment graph: every one of its haplotype paths spans the same NCOLS alignment
// columns (a haplotype lacking a column carries an N node). A node therefore sits at a fixed column, and reads can be piled up on
// those columns whatever the haplotype they resemble. Per column the model is Schmutzi's joint endoCaller model: unknown endogenous
// base b_e and contaminant base b_c, every read is endogenous with probability w_j (damage + fragment length, prior counted once):
//     P(obs | b_e, b_c) = w_j * P_endo(obs | b_e, damage_endo) + (1 - w_j) * P_cont(obs | b_c, damage_modern)
// The contaminant base has an informative prior from the contaminant haplotype placed on the tree (unlike Schmutzi's flat 0.25).
// Each replicate draws the contamination rate and the damage profile from their posteriors; replicates are merged by conscons.
#include <algorithm>
#include <array>
#include <cstdint>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>
#include "AjvarDamage.h"
#include "bdsg/hash_graph.hpp"

namespace ajvar_ {

// ---- column frame -----------------------------------------------------------------------------------------------
// The frame is the sequence of columns of one reference path (H2a2a1, rCRS-like). Haplotype paths do NOT all have the same
// length (indels), so a node cannot be placed by its offset in an arbitrary path. Instead:
//   * a node ON the reference path owns the columns [node_col, node_end) exactly;
//   * a node OFF it (alternative allele) lies in a bubble between two reference nodes and is assigned the reference interval
//     [node_col, node_end) it bypasses, plus its offset (chain_off) within the alternative chain that crosses the bubble.
// Alternative bases beyond the interval are insertions, a chain shorter than the interval is a deletion.
struct ColumnFrame {
    int ncols = 0;
    std::vector<int32_t> node_col;       // node id -> first reference column of the node / bubble (-1 = unknown)
    std::vector<int32_t> node_end;       // one past the last reference column of the node / bubble
    std::vector<int32_t> chain_off;      // offset of an alternative node within its chain (0 for reference nodes)
    std::vector<uint8_t> is_ref;
    std::vector<int32_t> node_len;
    std::vector<uint8_t> col_gappy;      // 1 if most haplotypes carry an N node there (alignment-only columns)
    std::string reference_name;          // path used to define the frame
    std::string reference_seq;           // that path's sequence per column (N where the haplotype lacks the column)
    int n_alt_nodes = 0;                 // nodes projected through a bubble
    int n_unplaced = 0;                  // nodes on no path (their reads are skipped)
};

// Builds the frame from the graph's own paths. Throws if the graph is not an MSA graph.
// node_pathcount[i] = number of haplotype paths through node (min_id + i); used to flag alignment-only (gappy) columns.
ColumnFrame build_column_frame(const bdsg::HashGraph &graph, const std::string &preferred_reference,
                               const std::vector<size_t> &node_pathcount, size_t n_paths);

// Sequence of a haplotype path per alignment column (`missing`, default N, where the haplotype lacks the column; an N node of the path, e.g. an
// ambiguous base of a tip, is N whatever `missing` is).
std::string path_column_sequence(const bdsg::HashGraph &graph, const ColumnFrame &frame, const std::string &path_name, char missing = 'N');

// Columns after which a haplotype path carries inserted bases relative to the frame (sorted, unique).
std::vector<int32_t> path_insertion_columns(const bdsg::HashGraph &graph, const ColumnFrame &frame, const std::string &path_name);

// ---- pileup -----------------------------------------------------------------------------------------------------
struct Obs {                              // one aligned read base at one column (read orientation values)
    uint32_t read;
    uint8_t base;                         // read base in sequencing orientation: 0..3 = ACGT, 4 = gap (deletion)
    uint8_t qual;                         // Phred base quality
    uint8_t rev;                          // 1 if the read maps to the reverse strand (column-forward base is the complement)
    uint8_t mapq;
    uint16_t d5, d3;                      // distance to the read's 5' and 3' end (sequencing orientation)
};

struct Insertion {                        // an insertion observed after a column
    uint32_t read;
    std::string seq;                      // inserted bases in column-forward orientation
    uint8_t mapq;
};

struct ReadInfo {
    uint16_t length = 0;
    uint8_t mapq = 0;
    bool rev = false;
    // damage-informative template positions: (type, distance) with outcome, see Pileup::finish_reads
    std::vector<std::array<uint16_t, 2>> ev5c;   // 5' end, template C:  [distance, 1 = read shows T, 0 = read shows C]
    std::vector<std::array<uint16_t, 2>> ev3g;   // 3' end, template G:  [distance, 1 = read shows A, 0 = read shows G]
    std::vector<std::array<uint16_t, 2>> ev3c;   // 3' end, template C:  [distance, 1 = read shows T, 0 = read shows C]
    std::vector<std::array<uint16_t, 2>> ev5g;   // 5' end, template G:  [distance, 1 = read shows A, 0 = read shows G]
};

struct Pileup {
    ColumnFrame frame;
    std::vector<std::vector<Obs>> cols;                 // per column
    std::vector<std::vector<Insertion>> ins;            // per column (insertion after the column)
    std::vector<ReadInfo> reads;
    uint64_t n_obs = 0;
    uint64_t n_reads_used = 0;
    // Observation types (index_observation_types): every quantity the emission model reads from an observation, packed into 32 bits (obs_key).
    // The observations of column x are k = ooff[x] .. ooff[x + 1] - 1 (in the order of cols[x]); otype[k] is the type of observation k and
    // tkey[t] the key of type t (types numbered in order of first appearance). Per-type tables of emissions / log emissions then give exactly the
    // values the per-observation computation gives, with one evaluation per type instead of one per observation (high coverage: many observations, few types).
    std::vector<size_t> ooff;
    std::vector<uint32_t> otype, tkey;
};

// Distances from a read end at or beyond OBS_DCLAMP are stored as OBS_DCLAMP in the key: the damage profiles have OBS_DCLAMP (= the tabulated
// 40) entries and the emission uses 0 beyond them, so the key keeps every distinction the emission makes (checked at use: profiles longer than
// OBS_DCLAMP fall back to the per-observation computation).
const int OBS_DCLAMP = 40;
inline uint32_t obs_key(const Obs &o) {
    return (uint32_t) o.base | ((uint32_t) o.qual << 3) | ((uint32_t) (o.rev ? 1 : 0) << 11) | ((uint32_t) o.mapq << 12)
         | ((uint32_t) std::min<int>(o.d5, OBS_DCLAMP) << 20) | ((uint32_t) std::min<int>(o.d3, OBS_DCLAMP) << 26);
}
inline Obs obs_of_key(uint32_t k) {
    Obs o;
    o.read = 0; o.base = (uint8_t) (k & 7u); o.qual = (uint8_t) ((k >> 3) & 255u); o.rev = (uint8_t) ((k >> 11) & 1u); o.mapq = (uint8_t) ((k >> 12) & 255u);
    o.d5 = (uint16_t) ((k >> 20) & 63u); o.d3 = (uint16_t) ((k >> 26) & 63u);
    return o;
}
// Fills Pileup::ooff / otype / tkey (called by build_pileup; call again if cols are changed).
void index_observation_types(Pileup &P);

// ---- path-independent indel layout (endogenous consensus only) --------------------------------------------------
// The pileup puts a read's bases on the columns of the graph path the read was aligned to. Paths that cross the same indel can put the same
// sequence on different columns: an alternative chain is projected left-justified onto the reference interval it bypasses, while other paths
// carry the length difference elsewhere (e.g. at a placeholder column of the alignment). Reads with the same sequence then disagree column by
// column, and the per-column calls can combine the base that one group of reads puts on a column with the base that another group puts on the
// next column. The result is an insertion that no read carries (rCRS 192.1 and the AC repeat at 513). harmonize_indel_layout re-places every read on one
// canonical layout within each window of columns with indel evidence (a read gap away from the read ends, or an insertion). The read's bases in
// the window are aligned to the frame's reference sequence there (placeholder columns, N, are free to skip and the read's extra bases go on
// them before they become insertions; a run of gaps costs an opening penalty, so a substitution is not rewritten as a deletion plus an
// insertion; ties put gaps leftmost), so the layout of a read that spans the window depends on its sequence, not on its graph path. A read
// that starts or ends inside the window is aligned to the best fitting gap pattern of the spanning reads (or of the re-laid priors), with no
// insertion within 5 bases of its end. Reads whose layout is already canonical are left untouched. The per-column sequences in `seqs`
// (haplotype priors; '-' = the haplotype lacks the column, any other character occupies it) are laid out again in the same windows in the
// same way. A window longer than 120 columns is split by raising the evidence threshold (windows_split); one that cannot be split is left as
// built (windows_too_long). Pileup::n_obs is left as built. Used by the consensus stage only (after every estimate).
struct IndelLayoutStats { int windows = 0, windows_changed = 0, windows_too_long = 0, windows_split = 0; long reads_changed = 0; };
IndelLayoutStats harmonize_indel_layout(Pileup &P, const std::vector<std::string *> &seqs);

// Pile up all mapped reads of the GAM on the frame's columns.
Pileup build_pileup(const std::string &gam_file, const bdsg::HashGraph &graph, const ColumnFrame &frame, unsigned min_len, unsigned min_mapq);

// ---- replicate calls --------------------------------------------------------------------------------------------
// Alleles at a column: 0..3 = A,C,G,T, 4 = gap. A call keeps the two most probable alleles.
struct ColumnCall {
    uint8_t best = 5, second = 5;        // 5 = no coverage / none
    float err = 1.0f;                    // posterior probability that the best allele is wrong (sum over the other alleles)
    float p_second = 0.0f;               // posterior probability of the second allele
    uint16_t cov = 0;
};
struct InsertionCall {                   // an insertion called after a column
    std::string seq;
    float p = 0;                         // posterior probability that the endogenous genome carries it
};
struct ReplicateCall {
    std::vector<ColumnCall> cols;
    std::vector<std::vector<InsertionCall>> ins;     // per column (usually empty)
    double contamination = 0;            // draw used (fraction of reads)
    double mean_w = 0;                   // mean read endogenous probability
};

struct ReplicateModel {
    // inputs shared by every replicate
    const Pileup *pileup = nullptr;
    const DamageData *damage = nullptr;
    std::vector<double> cont_prior;      // per column x 4: contaminant haplotype allele probabilities (flattened, size ncols*5)
    double kappa = 0.02;                 // modern deamination relative to endogenous
    double len_mu_e = 4.1, len_sd_e = 0.4, len_mu_c = 5.1, len_sd_c = 0.3;   // log-normal fragment length of each source
    bool use_length = true;
    std::string endo_prior_seq;          // optional: sequence (per column) of the placed endogenous haplotype, used as a mild prior on the endogenous base
    double endo_prior_odds = 3.0;        // prior odds of that base against each other base (1 = flat)
    std::vector<double> len_lp_e, len_lp_c;   // optional non-parametric fragment-length log densities (index = length); empty = log-normal
    double divergence = 0.01;            // probability that a read base differs from its template for reasons other than damage
    double mismap_floor = 1e-3;
};

// One independent inference given a draw of the endogenous fraction pi_e and of the damage profile (bootstrap index).
ReplicateCall call_replicate(const ReplicateModel &m, double pi_e, int damage_draw, std::mt19937_64 &rng);
// The replicate-independent part of call_replicate (insertion hypotheses and observation probabilities per junction), computed once for many replicates.
struct InsColumn {
    static const int MAXH = 6;           // "no insertion" + the 5 most frequent inserted strings
    int x = 0;
    std::vector<std::string> H;
    std::vector<uint32_t> read;          // observations: the read ...
    std::vector<double> po;              // ... and P(observation | allele h) per allele h (read.size() x H.size())
};
struct ReplicatePrep { std::vector<InsColumn> ins; };
ReplicatePrep prepare_replicates(const ReplicateModel &m);
// the same replicate as call_replicate(m, pi_e, damage_draw, rng), with the shared part precomputed
ReplicateCall call_replicate(const ReplicateModel &m, double pi_e, int damage_draw, std::mt19937_64 &rng, const ReplicatePrep *prep);

// Allele prior (A,C,G,T,gap per column, flattened) around a contaminant haplotype sequence given per column
// (N / '-' = the haplotype lacks the column = gap allele). eps = probability that the contaminant differs from that haplotype.
std::vector<double> contaminant_prior_from_sequence(const std::string &column_seq, double eps);
std::vector<double> flat_prior(int ncols);

// Fit log-normal fragment-length distributions of the two sources by EM over all reads (soft assignments, damage evidence
// included, pi_e fixed). Returns false (and leaves m unchanged) if the two components do not separate.
bool fit_length_models(ReplicateModel &m, double pi_e, int damage_draw);

// Per-read log-likelihoods of the observations at the columns where two haplotype sequences (per column, as path_column_sequence) differ.
// le: under the first sequence, lc: under the second; 0 for reads without an observation there (uninformative by sequence, still informative by length). e_is_endogenous: the first sequence is the
// ancient (deaminated) source and the second the modern one, or the other way round.
void diagnostic_read_loglik(const ReplicateModel &m, double pi_e, int damage_draw, const std::string &e_seq, const std::string &c_seq, bool e_is_endogenous,
                            std::vector<double> &le, std::vector<double> &lc);

// The same for both role assignments in one pass over the observations: (le1, lc1) = e_is_endogenous true, (le2, lc2) = false (identical values).
void diagnostic_read_loglik_both(const ReplicateModel &m, double pi_e, int damage_draw, const std::string &e_seq, const std::string &c_seq,
                                 std::vector<double> &le1, std::vector<double> &lc1, std::vector<double> &le2, std::vector<double> &lc2);
// Per observation type: log emission of A, C, G, T under the ancient (la) and the modern (lm) source at (pi_e, damage_draw), for many
// diagnostic_read_loglik calls at the same pi_e (the placement over the whole tree). ok = false: not available (the overload below then computes per observation).
struct DiagLogTable { std::vector<double> la, lm; bool ok = false; double pi_e = 0; int draw = -1; };
DiagLogTable diagnostic_log_table(const ReplicateModel &m, double pi_e, int damage_draw, int threads = 1);
// diagnostic_read_loglik(m, T.pi_e, T.draw, ...) from the table: identical values
void diagnostic_read_loglik(const ReplicateModel &m, const DiagLogTable &T, const std::string &e_seq, const std::string &c_seq, bool e_is_endogenous,
                            std::vector<double> &le, std::vector<double> &lc);

// Sparse form for many genome pairs: adds the terms to le / lc (which the caller keeps at 0 between calls) and appends every read that receives a term
// to `touched` (once; mark[read] = 1). Same values, same per-read summation order as the overload above.
void diagnostic_read_loglik_add(const ReplicateModel &m, const DiagLogTable &T, const std::string &e_seq, const std::string &c_seq, bool e_is_endogenous,
                                std::vector<double> &le, std::vector<double> &lc, std::vector<char> &mark, std::vector<uint32_t> &touched);

// Terminal deamination evidence of every read (all columns, not only the differing ones): log-likelihood of the read's damage-informative template positions
// (ev5c / ev3g or ev3c) under the endogenous (ancient) damage profile scaled for the ancient fraction pi_anc and under the modern one (kappa x that).
// The endogenous profile is overall damage / (pi_anc + (1 - pi_anc) kappa), so a small ancient fraction needs an impossible damage rate and is penalized by the
// read-level mixture when the observed damage is high.
void damage_read_loglik(const ReplicateModel &m, double pi_anc, int damage_draw, std::vector<double> &lanc, std::vector<double> &lmod);

// Columns where two per-column sequences differ (both A/C/G/T) outside dense runs of differences (the columns used by diagnostic_read_loglik).
std::vector<char> diagnostic_columns(const std::string &a, const std::string &b);

// ---- whole-pile likelihoods of explicit genome hypotheses (k = 1 / k = 2 report, see run_models in Ajvar.cpp) -------------------------------
// Unlike diagnostic_read_loglik these score EVERY observation at a FIXED set of columns that does not depend on the genomes compared, so the
// log-likelihoods of a single-genome and of a two-genome hypothesis are on the same scale and can be compared directly.
//
// Genome sequences for these functions are per-column sequences in which a column the genome LACKS is '-' (path_column_sequence with
// missing = '-') and an ambiguous base of the genome (an N node of the graph) is 'N'. Alleles (full_allele): A/C/G/T -> 0..3, '-' -> 4 (the
// gap allele), anything else -> 5 (unknown base: emission = the mean of the four base emissions, i.e. a uniform prior over A, C, G, T).
const int K_ALLELES = 6;
int full_allele(char c);

// The fixed observation mask: columns x with 40 <= x < ncols - 220 (the ends of the linearized alignment, as in diagnostic_columns) that are not
// within 12 columns of a length-/alignment-unstable column (>= min_frac of the tree's n_seq sequences are not A/C/G/T there: a gap, a skipped
// column or an N; nonacgt_count[x] >= min_frac * n_seq) or of an alignment-only column (frame.col_gappy == 1). It depends only on the database.
// (PhyloTree tip sequences code the length-polymorphic stretches, e.g. the poly-C runs, as N, so N must count.)
std::vector<char> full_mask(const ColumnFrame &frame, const std::vector<int> &nonacgt_count, size_t n_seq, double min_frac = 0.01);

// Per-read log-likelihood of all its observations at the masked-in columns under ONE genome (per-column sequence, alleles as full_allele):
// sum of log emission(observation, allele, profile) with the emission model and conventions of diagnostic_read_loglik (ancient source: endogenous
// damage profile for the ancient fraction pi_anc; modern source: kappa x that; mismapping floor from the mapping quality). Read gap observations
// are scored (the emission handles them), insertions are not. Reads without a masked-in observation get NaN.
// Deterministic for any number of threads (per-observation terms are summed per read in column order).
void full_read_loglik(const ReplicateModel &m, double pi_anc, int damage_draw, const std::string &seq, bool ancient, const std::vector<char> &mask,
                      std::vector<double> &ll, int threads = 1);
// The same for both sources at once (ancient: ll_anc, modern: ll_mod); identical values to two full_read_loglik calls, in one pass over the pileup.
void full_read_loglik_both(const ReplicateModel &m, double pi_anc, int damage_draw, const std::string &seq, const std::vector<char> &mask,
                           std::vector<double> &ll_anc, std::vector<double> &ll_mod, int threads = 1);

// Per column and allele (full_allele, 0..5) the summed log emission of all observations at that column (0 for masked-out columns), flattened
// as S[x * K_ALLELES + allele]. The single-genome log-likelihood of any per-column sequence g is sum_x S[x * K_ALLELES + allele(g[x])] (= the sum
// over reads of full_read_loglik for g, up to floating-point summation order). Slot 5 (unknown base) is the column sum of the per-observation
// log-mean, stored separately (it is not the log-mean of the column sums).
std::vector<double> column_allele_loglik(const ReplicateModel &m, double pi_anc, int damage_draw, bool ancient, const std::vector<char> &mask, int threads = 1);

// Reusable per-(genome, mask) index for full_read_loglik_both: the log emission of an observation for the genome's allele at its column depends only on
// a few of its fields (which ones depends on the allele and the template base: e.g. a non-deaminable template base only on base quality, match and mapping
// quality), so all observations are grouped by that reduced key once; every call then evaluates one emission per key and source and gathers (identical
// values, one evaluation per key instead of per observation). Rebuilt automatically when the genome, the mask or the library type changes.
struct KAlleleCache {
    bool built = false, single = false;
    std::string seq;
    std::vector<char> mask;
    std::vector<uint32_t> rk;            // per masked-in observation, read-major: the key ids of read j's observations are rk[rofs[j] .. rofs[j + 1] - 1], in column order
    std::vector<size_t> rofs;
    std::vector<Obs> rep;                // per key id: a representative observation
    std::vector<uint8_t> rep_allele;     // per key id: the allele (full_allele)
};
void full_read_loglik_both(const ReplicateModel &m, double pi_anc, int damage_draw, const std::string &seq, const std::vector<char> &mask,
                           std::vector<double> &ll_anc, std::vector<double> &ll_mod, int threads, KAlleleCache *cache);

// Per masked-in observation and allele the log emission: value of observation k (in column order, then in the order of Pileup::cols[x]) and allele
// a at v[k * K_ALLELES + a]; the observations of column x are k = off[x] .. off[x + 1] - 1. Used by the partner search of the k-model report.
struct ObsAlleleTable { std::vector<size_t> off; std::vector<double> v; };
ObsAlleleTable observation_allele_loglik(const ReplicateModel &m, double pi_anc, int damage_draw, bool ancient, const std::vector<char> &mask, int threads = 1);

// Majority correction for the k-model genomes (NOT majority_sequence, whose depth ignores gap observations and which can overwrite a true
// deletion): depth counts every observation of the column including read gaps; a column is replaced by a base only when that base holds
// >= min_frac of all observations at depth >= min_depth; a gap allele ('-') is never replaced, an ambiguous 'N' is.
std::string kmodel_majority_sequence(const Pileup &PU, const std::string &fallback, int min_depth, double min_frac);

// Majority base per column where clear (>= min_frac of >= min_depth reads), `fallback` elsewhere.
std::string majority_sequence(const Pileup &PU, const std::string &fallback, int min_depth, double min_frac);

// Per-read endogenous probability for a given pi_e / damage draw (damage + length evidence, prior counted once).
std::vector<float> read_endogenous_prob(const ReplicateModel &m, double pi_e, int damage_draw);

// Replicate file: gzip text. See conscons for the reader.
void write_replicates(const std::string &path, const ColumnFrame &frame, const std::vector<ReplicateCall> &reps);

} // namespace ajvar_
