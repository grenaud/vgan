#pragma once
#include "forward_declarations.h"
#include "Clade.h"
#include <map>
#include <Eigen/Dense>
//#include <nlopt.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/gamma.hpp>
//#include "TrailMix.h"
#include "Trailmix_struct.h"
#include "TMPrecompute.h"
//#include "tree.h"
#include <vector>
#include <random>
#include <unordered_set>

// Deterministic chains (ajvar --seed, or the verification hook AJVAR_DEBUG_CHAIN_SEED of an AJVAR_DEBUG_HOOKS build): when a chain entropy source is installed,
// every hardware-entropy draw of the TrailMix chain (std::random_device) comes from it instead, a std::mt19937_64 seeded with
// seed * 1000003 + chain index (run_tree_proportion), so a run can be repeated and two builds compared trace by trace.
// Default (no seed): each chain draws one 64-bit seed from std::random_device and then runs this same seeded path (see run_tree_proportion).
inline std::mt19937_64 *&mcmc_entropy_source() { static std::mt19937_64 *src = nullptr; return src; }
inline unsigned long long &mcmc_chain_seed_override() { static unsigned long long s = 0; return s; }   // 0: none (ajvar --seed sets it)
inline unsigned int mcmc_entropy(std::random_device &rd) { std::mt19937_64 *s = mcmc_entropy_source(); return s ? (unsigned int) ((*s)() >> 32) : rd(); }
// as mcmc_entropy, but constructs the std::random_device only when it is used (seeded chains do not need one)
inline unsigned int mcmc_entropy_draw() {
    std::mt19937_64 *s = mcmc_entropy_source();
    if (s) return (unsigned int) ((*s)() >> 32);
    std::random_device rd;
    return rd();
}
inline std::mt19937 &mcmc_sample_normal_seeded_gen() { static std::mt19937 g; return g; }

//#define DEBUGHKY
//#define DEBUGPAIN3
//#define DEBUGDIAGNOSTIC
using namespace std;


struct RunTreeProportionParams {
    spidir::Node* root = NULL;
    vector<vector<double>> probMatrix;
    spidir::Tree* tr; // Changed to a regular pointer
    vector<int> sources;
    bool RPVG = false;
    unsigned int maxIter = 1000000;
    unsigned int burn = 100000;
    unsigned int chains = 4;
    bool soibean = true;
    const vector<AlignmentInfo*>* align;
    double logLike;
    std::array<double, 256> freqs;

    // Constructor that takes a pointer to the tree
    RunTreeProportionParams(spidir::Tree* tree) : tr(tree) {}
};


typedef struct PosTree {
    spidir::Node* pos;
    double pos_branch;
    double theta;
    double branch_place_anc;
    double branch_place_der;

} PosTree;


typedef struct MCMCiteration {
    int n_components;
    vector<double> proportions;
    vector<double> max_branch_lens;
    vector<PosTree> positions_tree;
    double logLike;
} MCMCiteration;





class MCMC {

double proposal_sd = 1.0; // proposal SD
// HKY transition/transversion ratio. Must equal the 22 used to normalize mu (see initializeParams / soibean.cpp);
// the previous "1/22" was integer division, i.e. 0, which made transitions far LESS likely than transversions.
double kappa = 22.0;
double factor = pow(15.0, 15);


private:
    

public:
    void run_rpvg_haplotype_transcripts(shared_ptr<Trailmix_struct>& dta);
    void run_trailmix(shared_ptr<Trailmix_struct> &dta);
    const vector<long double> generate_proposal(vector<long double> &current_vec, const double &alpha, const bool branch_pos);
    const std::vector<long double> sample_normal_euka(std::vector<long double>& x, long double alpha);
    std::vector<double> sample_normal(std::vector<double>& x, double alpha);
    void generateNumbers(double num1);

    template<typename T> const vector<T> softmax(vector<T> &log_vec);
    void run_rpvg_haplotypes(shared_ptr<Trailmix_struct>& dta);
    vector<long double> run(int iter, int burnin, double tol, const vector<long double> &init_vec, vector<Clade *> * clade_vec, vector<int> &clade_list_id);
    
    long double get_proposal_likelihood(const vector <long double> &proposal_vec, vector<Clade *> * clade_vec, vector<int> &clade_list_id);

    std::vector<MCMCiteration> run_tree_proportion(RunTreeProportionParams params, std::vector<MCMCiteration> state_t_vec, const bdsg::HashGraph& graph, vector<vector<string>> nodepaths, string num, int n_threads, int numPaths, int chainindex, double con);

    // TrailMix-specific overload of run_tree_proportion (Trailmix_struct-driven, used by run_trailmix.cpp).
    // Kept alongside (not replacing) the soibean-facing overload above.
    std::vector<MCMCiteration> run_tree_proportion(RunTreeProportionParams &params, std::vector<MCMCiteration> &state_t_vec, const bdsg::HashGraph& graph, \
                             const vector<vector<string>> &nodepaths, string num, shared_ptr<Trailmix_struct> &dta, bool running_trailmix, int chain);

#ifdef AJVAR_DEBUG_HOOKS
    // verification harness (debug_score.h): the chain's likelihood of one state, single-threaded; per_read = the per-read terms
    double debug_state_loglik(RunTreeProportionParams &params, MCMCiteration &state_t_1, shared_ptr<Trailmix_struct> &dta, vector<double> &per_read);
#endif

    void updatePosition(PosTree &current_position, double move_distance, bool move_forward);
    //double moveBackward(PosTree &current_position, double move_distance_abs);
    //double moveForward(PosTree &current_position, double move_distance_abs);
    //void checkPositionErrors(const PosTree &current_position, double move_distance);
    //const double calculateEuclideanDistance(const std::vector<double> &vec1, const std::vector<double> &vec2);
    //const std::vector<double> getPatristicDistances(const spidir::Tree* tr, const spidir::Node* node);
    //double calculateDistanceToLeaf(const spidir::Tree* tr, const spidir::Node* current, const spidir::Node* leaf, double currentDistance, std::unordered_set<const spidir::Node*>& visited);
    pair<unordered_map<string, vector<vector<double>>>, double> processMCMCiterations(const std::vector<MCMCiteration> MCMCiterationsVec, int k, string num, int chain, const spidir::Tree* tr, int numofleafs);

    // TrailMix-specific overload of processMCMCiterations (Trailmix_struct-driven).
    pair<unordered_map<string, vector<vector<double>>>, double> processMCMCiterations(shared_ptr<Trailmix_struct>& dta, const std::vector<MCMCiteration> &MCMCiterations, int k, const string &num, int chain, \
                                                                                        spidir::Tree* tr, int numofleafs);

    // TrailMix-specific helpers (used by run_tree_proportion's Trailmix_struct overload).
    bool is_in_pruned_set(spidir::Node* p, shared_ptr<Trailmix_struct> &dta);
    void add_nodes_at_depth(spidir::Node* p, const int depth, shared_ptr<Trailmix_struct> &dta);
    // NOTE: findLCA/calculateDistanceToAncestor/calculateEuclideanDistance/getQuantile2(double)/
    // isNodeInTree are NOT re-declared here -- equivalents already exist as in-class inline
    // definitions further down in this file and are reused as-is by the TrailMix additions.
    double calculateRhat(const std::vector<double>& means, const std::vector<double>& variances, int chainLength, int numChains);
    inline const double calculateDistanceToLeaf(const std::shared_ptr<spidir::Tree> &tr, const spidir::Node* current, const spidir::Node* leaf, double currentDistance, \
                               std::unordered_set<const spidir::Node*>& visited);
    // New overload (non-const spidir::Tree*) of getPatristicDistances, used by TrailMix's processMCMCiterations.
    inline const std::vector<double> getPatristicDistances(spidir::Tree* tr, spidir::Node* node, int numofLeafs, double posonbranch);
    double log_diff_exp(double logA, double logB) {
        if (logB >= logA) {
            throw std::runtime_error("logB must be less than logA");
        }
        else if (logA == -INFINITY && logB == -INFINITY) {
            return -INFINITY;
        }
        else {
            return logA + log1p(-exp(logB - logA));
        }
    }



    // =================================================================================================================
    // SOIBEAN FIX [FIX 5] -- ported from the TrailMix overload below (see also the [FIX 1-4] notes above analyse_GAM in
    // getLCAfromGAM.h, which produces the per-base data used here).
    //
    // Per-base likelihood of the read base given the reference base of this path and the time t spent on the branch:
    //     P(read | ref, t) = SUM_bs  P_HKY(bs | ref, t) * P(read | bs)
    // P_HKY is computed below. P(read | bs) = deamination then sequencing error, for each of the four possible
    // post-mutation bases bs, comes precomputed from analyse_GAM in detail.damageSeqErrProb[bs].
    //
    // What was wrong:
    //   (1) The loop that combined the HKY probabilities used  (1 - branch_len)  when the base matched and  branch_len/3
    //       when it did not. branch_len is `con`, which soibean.cpp sets to the SHORTEST BRANCH OF THE REFERENCE TREE
    //       (or 0.01). That is a property of how finely the tree is resolved, not of this read, its quality, or its
    //       damage; it was standing in for a sequencing error rate.
    //   (2) detail.logLikelihood was then added. That value came from analyse_GAM, where the damage term always summed to
    //       exactly 1 (log = 0), so the damage profile never influenced the result.
    //   Both are replaced by the sum over bs above, which contains sequencing error and damage in the right order.
    //   The branch_len argument is kept so the callers do not change, but it is no longer used.
    // =================================================================================================================
    inline double computeBaseLogLike(const AlignmentInfo* read, RunTreeProportionParams &params, const int basevec, const int base, const string &pathName, const double t, const double branch_len)
    {
        // Store the repeated map lookup in a reference
        const auto detail = read->detailMap.at(pathName).at(basevec).at(base);

        const double purinfreq = params.freqs['R'];
        const double pyrinfreq = params.freqs['Y'];
        const double mu = params.freqs['M'];
        const double obaseFreq = params.freqs[detail.readBase];
        const char refb = detail.referenceBase;
        const char readb = detail.readBase;

#ifdef DEBUGPAIN3  // Debugging block start
        cerr << "Debugging Information START" << endl;

        cerr << "Input Variables:" << endl;
        cerr << "basevec: " << basevec << endl;
        cerr << "base: " << base << endl;
        cerr << "pathName: " << pathName << endl;
        cerr << setprecision(14)<< "t: " << t << endl;
        cerr << setprecision(14)<< "branch_len: " << branch_len << endl;

        cerr << "Intermediate Variables:" << endl;
        cerr<< setprecision(14) << "purinfreq: " << purinfreq << endl;
        cerr<< setprecision(14) << "pyrinfreq: " << pyrinfreq << endl;
        cerr<< setprecision(14) << "mu: " << mu << endl;
        cerr << setprecision(14)<< "obaseFreq: " << obaseFreq << endl;
        cerr << setprecision(14)<< "refb: " << refb << endl;
        cerr << setprecision(14)<< "readb: " << readb << endl;

#endif
        

        double probBaseHKY[4];
        for (int bpd = 0; bpd < 4; bpd++) {
            probBaseHKY[bpd] = 0.0;
        }

        for (int bpo = 0; bpo < 4; bpo++) {
            char rb = "ACGT"[bpo];
            //cerr << "base " << rb << " iteration " << bpo << endl;
            if (rb == refb) {
                // no mutation
                if (rb == 'A' || rb == 'G') {
                    const double A = 1 + purinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / purinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = ((purinfreq - params.freqs[rb]) / purinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    probBaseHKY[bpo] = jut1 + jut11;
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        cerr << "log like A & G match " << probBaseHKY[bpo] << " for base " << refb << endl;
                        throw runtime_error("HKY is invalid for log like A & G match");
                    }

                    

                }
                // case 2: we have a match but the base is a Pyrimidine
                else if (rb == 'C' || rb == 'T') {
                    const double A = 1 + pyrinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / pyrinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = ((pyrinfreq - params.freqs[rb]) / pyrinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    probBaseHKY[bpo] = jut1 + jut11;
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        cerr << "log like C & T match " << probBaseHKY[bpo] << " for base " << refb << endl;
                        throw runtime_error("HKY is invalid for log like C & T match");
                    }
                    

                }
            } else {
                // case 1: we have a mismatch and the base is a Purine
                if ((rb == 'A' && refb == 'G') || (rb == 'G' && refb == 'A')) {
                    const double A = 1 + purinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / purinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = (params.freqs[rb] / purinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    if(jut1 > jut11){
                        probBaseHKY[bpo] = jut1 - jut11;
                    }else{
                        probBaseHKY[bpo] = jut11 - jut1;
                    }
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        cerr << "log like C & T match " << probBaseHKY[bpo] << " for base " << refb << endl;
                        throw runtime_error("HKY is invalid for log like C & T match.");
                    }


                    

                }
                // case 2: we have a mismatch and the base is a Pyrimidine
                else if ((rb == 'C' && refb == 'T') || (rb == 'T' && refb == 'C')) {
                    const double A = 1 + pyrinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / pyrinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = (params.freqs[rb] / pyrinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    if(jut1 > jut11){
                        probBaseHKY[bpo] = jut1-jut11;
                    }else{
                        probBaseHKY[bpo] = jut11-jut1;
                    }
                    
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        cerr << "log like C & T mismatch " << probBaseHKY[bpo] << " for base " << refb << endl;
                        throw runtime_error("HKY is invalid for log like C & T mismatch.");
                    }
                    

                } else {
                    probBaseHKY[bpo] = params.freqs[rb] * (1 - exp(-(mu * t)));
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }

                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo]) || probBaseHKY[bpo] < 1e-8){
                        cerr << "log like the trash " << probBaseHKY[bpo] << " for base " << refb << endl;
                        throw runtime_error("HKY loglikemarg is invalid for trash.");
                    }

                }
            }
        } // end filling probability matrix.

        // [FIX 5] sum over the post-mutation base bs of  P_HKY(bs | ref, t) * P(read | bs)  (see the explanation above)
        // OLD: double log_lik_marg = -std::numeric_limits<double>::infinity();
        // OLD: for (int bpd = 0; bpd < 4; bpd++) {
        // OLD: if ("ACGT"[bpd] == readb) {
        // OLD: log_lik_marg = oplusInitnatl(log_lik_marg, (log(probBaseHKY[bpd])  + log((1 -branch_len) ))); //+ log((1- (branch_len*0.1)) )
        // OLD:
        // OLD: } else {
        // OLD: log_lik_marg = oplusInitnatl(log_lik_marg, (log(probBaseHKY[bpd])  + log((branch_len/3)))); //+ log(((branch_len*0.1)/3))
        // OLD:
        // OLD: }
        // OLD: }
        double prob_total = 0.0;
        for (int bs = 0; bs < 4; bs++) {
            prob_total += probBaseHKY[bs] * detail.damageSeqErrProb[bs];
        }
        double log_lik_marg = log(prob_total);
        if (log_lik_marg > 1e-8){
            log_lik_marg = log(0.999999999);
        }
        if (isnan(log_lik_marg) || isinf(log_lik_marg) || log_lik_marg > 1e-8){
            cerr << "post HKY:" << endl;
            for (int bpd = 0; bpd < 4; bpd++) {
                cerr << setprecision(15) << bpd << "\t" << probBaseHKY[bpd] << endl;
            }
            cerr << setprecision(15) << "log_lik_marg:" << log_lik_marg << " p=" << exp(log_lik_marg) << endl;
            cerr << setprecision(15) << "detail map log like " << detail.logLikelihood << endl;

            throw runtime_error("HKY loglikemarg is invalid.");}

#ifdef DEBUGHKY
        cerr << "post HKY:" << endl;
        for (int bpd = 0; bpd < 4; bpd++) {
            cerr << setprecision(15) << bpd << "\t" << probBaseHKY[bpd] << endl;
        }
        cerr << setprecision(15) << "log_lik_marg:" << log_lik_marg << " p=" << exp(log_lik_marg) << endl;
        cerr << setprecision(15) << "detail map log like " << detail.logLikelihood << endl;
        //if (readb != refb){throw std::runtime_error("Mismatch ");}
#endif
        // [FIX 5] the precomputed scalar (detail.logLikelihood) is NOT added any more: the damage and sequencing-error evidence
        // is already inside prob_total above, adding it again would count it twice.
        // OLD: log_lik_marg = log_lik_marg + detail.logLikelihood;
        if (isnan(log_lik_marg) || isinf(log_lik_marg) || log_lik_marg > 1e-8){
            cerr << setprecision(15) << "log_lik_marg:" << log_lik_marg << " p=" << exp(log_lik_marg) << endl;
            cerr << setprecision(15) << "detail map log like " << detail.logLikelihood << endl;

            throw runtime_error("HKY loglikemarg is invalid.");}
        return log_lik_marg;
    }

    // TrailMix sampler: per-column likelihood of a regular column on a supported path (Figure 2 of the TrailMix manuscript:
    // mutation (HKY, function of branch time t) -> deamination -> sequencing error, marginalized over the post-mutation
    // base b_s):  P(readBase | refBase, t) = sum_bs P_HKY(bs | refBase, t) * P(readBase | bs).
    // damageSeqErr = P(readBase | bs) of the column's class (endogenous or modern damage). The HKY expressions, their
    // order, clamps and checks are those of the former computeBaseLogLike(dta, read, ...) overload; special columns
    // (N / soft clip / gap) return their precomputed constant as before. Used as the reference implementation; the chain
    // uses the per-iteration tables of TMKernel (same expressions, bit-identical).
  inline double computeBaseLogLikeTM(RunTreeProportionParams &params, const tmpc::Base &b, const double *damageSeqErr, const double t)
    {
        if (b.special) return b.sup;

        const double purinfreq = params.freqs['R'];
        const double pyrinfreq = params.freqs['Y'];
        const double mu = params.freqs['M'];
        const char refb = b.refc < 4 ? "ACGT"[b.refc] : 'N';   // any non-ACGT reference base gives the same four terms

        double probBaseHKY[4];
        for (int bpd = 0; bpd < 4; bpd++) {
            probBaseHKY[bpd] = 0.0;
        }

        for (int bpo = 0; bpo < 4; bpo++) {
            char rb = "ACGT"[bpo];
            //cerr << "base " << rb << " iteration " << bpo << endl;
            if (rb == refb) {
                // no mutation
                if (rb == 'A' || rb == 'G') {
                    const double A = 1 + purinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / purinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = ((purinfreq - params.freqs[rb]) / purinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    probBaseHKY[bpo] = jut1 + jut11;
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        cerr << "log like A & G match " << probBaseHKY[bpo] << " for base " << refb << endl;
                        throw runtime_error("HKY is invalid for log like A & G match");
                    }

                    

                }
                // case 2: we have a match but the base is a Pyrimidine
                else if (rb == 'C' || rb == 'T') {
                    const double A = 1 + pyrinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / pyrinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = ((pyrinfreq - params.freqs[rb]) / pyrinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    probBaseHKY[bpo] = jut1 + jut11;
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        cerr << "log like C & T match " << probBaseHKY[bpo] << " for base " << refb << endl;
                        throw runtime_error("HKY is invalid for log like C & T match");
                    }
                    

                }
            } else {
                // case 1: we have a mismatch and the base is a Purine
                if ((rb == 'A' && refb == 'G') || (rb == 'G' && refb == 'A')) {
                    const double A = 1 + purinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / purinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = (params.freqs[rb] / purinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    if(jut1 > jut11){
                        probBaseHKY[bpo] = jut1 - jut11;
                    }else{
                        probBaseHKY[bpo] = jut11 - jut1;
                    }
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        cerr << "log like C & T match " << probBaseHKY[bpo] << " for base " << refb << endl;
                        throw runtime_error("HKY is invalid for log like C & T match.");
                    }


                    

                }
                // case 2: we have a mismatch and the base is a Pyrimidine
                else if ((rb == 'C' && refb == 'T') || (rb == 'T' && refb == 'C')) {
                    const double A = 1 + pyrinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / pyrinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = (params.freqs[rb] / pyrinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    if(jut1 > jut11){
                        probBaseHKY[bpo] = jut1-jut11;
                    }else{
                        probBaseHKY[bpo] = jut11-jut1;
                    }
                    
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        cerr << "log like C & T mismatch " << probBaseHKY[bpo] << " for base " << refb << endl;
                        throw runtime_error("HKY is invalid for log like C & T mismatch.");
                    }
                    

                } else {
                    probBaseHKY[bpo] = params.freqs[rb] * (1 - exp(-(mu * t)));
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }

                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo]) || probBaseHKY[bpo] < 1e-8){
                        cerr << "log like the trash " << probBaseHKY[bpo] << " for base " << refb << endl;
                        throw runtime_error("HKY loglikemarg is invalid.");
                    }

                }
            }
        } // end filling probability matrix.

        // Marginalize over the hidden post-mutation state b_s: weight each
        // HKY transition probability P(bs | refb, t) (probBaseHKY[bs], just
        // computed above) by the precomputed P(readb | bs) that already
        // chains deamination then sequencing error, and sum. This replaces
        // (not adds to) the precomputed per-base marginal -- it IS the full
        // chain, not an alternative to it.
        double prob_total = 0.0;
        for (int bs = 0; bs < 4; bs++) {
            prob_total += probBaseHKY[bs] * damageSeqErr[bs];
        }
        double log_lik_marg = log(prob_total);
        if (log_lik_marg > 1e-8){
            log_lik_marg = log(0.999999999);
        }


        if (isnan(log_lik_marg) || isinf(log_lik_marg) || log_lik_marg > 1e-8){
            cerr << "post HKY:" << endl;
            for (int bpd = 0; bpd < 4; bpd++) {
                cerr << setprecision(15) << bpd << "\t" << probBaseHKY[bpd] << endl;
            }
            cerr << setprecision(15) << "log_lik_marg:" << log_lik_marg << " p=" << exp(log_lik_marg) << endl;
            cerr << setprecision(15) << "detail map log like " << b.sup << endl;
            cerr << "UNUSUAL HKY" << endl;
            throw runtime_error("HKY loglikemarg is invalid.");
                                                                              }

#ifdef DEBUGHKY
        cerr << "post HKY:" << endl;
        for (int bpd = 0; bpd < 4; bpd++) {
            cerr << setprecision(15) << bpd << "\t" << probBaseHKY[bpd] << endl;
        }
        cerr << setprecision(15) << "log_lik_marg:" << log_lik_marg << " p=" << exp(log_lik_marg) << endl;
        cerr << setprecision(15) << "detail map log like " << b.sup << endl;
        //if (readb != refb){throw std::runtime_error("Mismatch ");}
#endif

        if (isnan(log_lik_marg) || isinf(log_lik_marg) || log_lik_marg > 1e-8){
            
            cerr << setprecision(15) << "log_lik_marg:" << log_lik_marg << " p=" << exp(log_lik_marg) << endl;
            cerr << setprecision(15) << "detail map log like " << b.sup << endl;
            cerr << setprecision(15) << "detail map log like no damage " << b.sup << endl;

            throw runtime_error("HKY loglikemarg is invalid.");}

//cerr << setprecision(15) << "log_lik_marg:" << log_lik_marg << " p=" << exp(log_lik_marg) << endl;

        // NOTE on MAPQ / GenMap mappability: they are deliberately NOT added here. Adding log(P(correctly mapped)) + log(mappability)
        // to every supported base (the old behavior, before the Figure-2 change) was tried again and breaks the placements: for a
        // low-MAPQ read it sums to hundreds of log units over the read, which then hits the per-read clamp in
        // MCMC::run_tree_proportion (log 1e-10) for EVERY path, so such reads carry no information (L2a1d + U6a6a became
        // Neanderthal_Stajnia + Node6, mean logL -21.9k -> -63.9k). The manuscript describes a per-base mixture, not a product;
        // see CLAUDE.md before changing this.
        return log_lik_marg;
    }



    // ---------------------------------------------------------------------------------------------------------------
    // Chain kernel tables (bit-identical to computeBaseLogLikeTM): for a branch time t, the HKY row P(bs | ref, t) of every
    // reference class (A, C, G, T, other) is built ONCE with exactly the expressions, order and clamps of the per-column code
    // (which rebuilt it for every column: 6 exp per column). A row whose old checks would have thrown keeps the message and
    // throws when a column uses it, as before.
    struct TMHky { double row[5][4]; const char *err[5]; };
    inline void tmHkyTable(RunTreeProportionParams &params, const double t, TMHky &H) {
        const double purinfreq = params.freqs['R'];
        const double pyrinfreq = params.freqs['Y'];
        const double mu = params.freqs['M'];
        for (int rc = 0; rc < 5; ++rc) {
        H.err[rc] = nullptr;
        const char refb = rc < 4 ? "ACGT"[rc] : 'N';
        double probBaseHKY[4];
        for (int bpd = 0; bpd < 4; bpd++) {
            probBaseHKY[bpd] = 0.0;
        }

        for (int bpo = 0; bpo < 4; bpo++) {
            char rb = "ACGT"[bpo];
            //cerr << "base " << rb << " iteration " << bpo << endl;
            if (rb == refb) {
                // no mutation
                if (rb == 'A' || rb == 'G') {
                    const double A = 1 + purinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / purinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = ((purinfreq - params.freqs[rb]) / purinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    probBaseHKY[bpo] = jut1 + jut11;
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        if (!H.err[rc]) H.err[rc] = "HKY is invalid for log like A & G match";
                    }

                    

                }
                // case 2: we have a match but the base is a Pyrimidine
                else if (rb == 'C' || rb == 'T') {
                    const double A = 1 + pyrinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / pyrinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = ((pyrinfreq - params.freqs[rb]) / pyrinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    probBaseHKY[bpo] = jut1 + jut11;
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        if (!H.err[rc]) H.err[rc] = "HKY is invalid for log like C & T match";
                    }
                    

                }
            } else {
                // case 1: we have a mismatch and the base is a Purine
                if ((rb == 'A' && refb == 'G') || (rb == 'G' && refb == 'A')) {
                    const double A = 1 + purinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / purinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = (params.freqs[rb] / purinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    if(jut1 > jut11){
                        probBaseHKY[bpo] = jut1 - jut11;
                    }else{
                        probBaseHKY[bpo] = jut11 - jut1;
                    }
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        if (!H.err[rc]) H.err[rc] = "HKY is invalid for log like C & T match.";
                    }


                    

                }
                // case 2: we have a mismatch and the base is a Pyrimidine
                else if ((rb == 'C' && refb == 'T') || (rb == 'T' && refb == 'C')) {
                    const double A = 1 + pyrinfreq * (kappa - 1);
                    //cerr << "A "  << A << endl;
                    const double jut1 = params.freqs[rb] + params.freqs[rb] * ((1 / pyrinfreq) - 1) * exp(-(mu * t));
                    //cerr << "jut1 " << jut1 << endl;
                    const double jut11 = (params.freqs[rb] / pyrinfreq) * exp(-(mu * t * A));
                    //cerr << "jut11 " << jut11 << endl;
                    if(jut1 > jut11){
                        probBaseHKY[bpo] = jut1-jut11;
                    }else{
                        probBaseHKY[bpo] = jut11-jut1;
                    }
                    
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }
                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo])|| probBaseHKY[bpo] < 1e-8){
                        if (!H.err[rc]) H.err[rc] = "HKY is invalid for log like C & T mismatch.";
                    }
                    

                } else {
                    probBaseHKY[bpo] = params.freqs[rb] * (1 - exp(-(mu * t)));
                    if(probBaseHKY[bpo] < 1e-8){
                        probBaseHKY[bpo] = 1e-8;
                    }

                    if (isnan(probBaseHKY[bpo]) || isinf(probBaseHKY[bpo]) || probBaseHKY[bpo] < 1e-8){
                        if (!H.err[rc]) H.err[rc] = "HKY loglikemarg is invalid.";
                    }

                }
            }
        } // end filling probability matrix.
        for (int bs = 0; bs < 4; bs++) H.row[rc][bs] = probBaseHKY[bs];
        }
    }
    // per regular column: the marginalization of computeBaseLogLikeTM with the row of the column's reference class
    static inline double tmColumnLL(const TMHky &H, const tmpc::Base &x, const double *damageSeqErr) {
        if (x.special) return x.sup;
        if (H.err[x.refc]) { cerr << "HKY row invalid for reference class " << (int) x.refc << endl; throw runtime_error(H.err[x.refc]); }
        const double *probBaseHKY = H.row[x.refc];
        double prob_total = 0.0;
        for (int bs = 0; bs < 4; bs++) {
            prob_total += probBaseHKY[bs] * damageSeqErr[bs];
        }
        double log_lik_marg = log(prob_total);
        if (log_lik_marg > 1e-8){
            log_lik_marg = log(0.999999999);
        }
        if (isnan(log_lik_marg) || isinf(log_lik_marg) || log_lik_marg > 1e-8){
            cerr << setprecision(15) << "log_lik_marg:" << log_lik_marg << " p=" << exp(log_lik_marg) << endl;
            cerr << "UNUSUAL HKY" << endl;
            throw runtime_error("HKY loglikemarg is invalid.");
        }
        return log_lik_marg;
    }
    // tmPathAdd with the per-iteration HKY table (the chain's hot loop)
    inline void tmPathAddTab(double &acc, const tmpc::Model &M, const tmpc::Read &r, const uint64_t *bits, const TMHky &H, const bool is_ancient) {
        if (!bits) return;
        const std::array<double, 4> *tab = is_ancient ? M.dse.data() : M.dseND.data();
        const tmpc::Base *bases = r.bases.data();
        uint32_t b0 = 0;
        for (size_t c = 0; c < r.chunkNode.size(); ++c) {
            const uint32_t b1 = r.chunkEnd[c];
            if (tmpc::Model::test(bits, r.chunkNode[c])) {
                for (uint32_t b = b0; b < b1; ++b) {
                    const tmpc::Base &x = bases[b];
                    double mutationLogLikelihood = x.special ? x.sup : tmColumnLL(H, x, tab[x.cls].data());
                    acc += mutationLogLikelihood;
                }
            } else {
                for (uint32_t b = b0; b < b1; ++b) acc += bases[b].unsup;
            }
            b0 = b1;
        }
    }
    // Per-source cache of the clamped per-read child/parent sums of the multi-source likelihood. In an iteration only one
    // source moves (the others keep node and branch position unless the prune loop moves them), so their per-read sums are
    // reused instead of recomputed: two entries per source (the current state's and the last proposal's), keyed by everything
    // the sums depend on (precompute, node, branch position, damage flag). Values are those the full computation produces.
    struct TMCacheEntry { const void *node = nullptr; uint64_t bpBits = 0; bool anc = false; bool valid = false; uint64_t stamp = 0; vector<double> rl, rlp; };
    struct TMCache {
        const void *model = nullptr; uint64_t uid = 0; const void *align = nullptr; size_t n = 0; std::array<double, 7> freq{};
        vector<std::array<TMCacheEntry, 2>> src;
        uint64_t clock = 0;
        size_t hits = 0, misses = 0, evals = 0;
    };
    TMCache tmCache;
    // "Missing key in detailMap" (a state's parent path is not in the precompute; only states outside the search space, which are
    // rejected) used to be printed for every read at every such evaluation (engine logs of up to 2.6 GB). It is now printed once
    // per path name per chain; the number of evaluations with a missing parent is in the [chain N] statistics line.
    std::unordered_set<string> tmMissingReported;
    unsigned long long tmMissingEvals = 0;

    // Adds the columns of one read on one path to acc, column by column in alignment order (the order of the old loops over
    // detailMap[path][chunk][column]): supported chunks (the chunk's graph node is on the path) -> computeBaseLogLikeTM,
    // unsupported chunks -> the precomputed constant. bits = the path's membership (nullptr: no data for this path).
    inline void tmPathAdd(double &acc, RunTreeProportionParams &params, const tmpc::Model &M, const tmpc::Read &r, const uint64_t *bits, const double t, const bool is_ancient) {
        if (!bits) return;
        const auto &tab = is_ancient ? M.dse : M.dseND;
        uint32_t b0 = 0;
        for (size_t c = 0; c < r.chunkNode.size(); ++c) {
            const uint32_t b1 = r.chunkEnd[c];
            if (tmpc::Model::test(bits, r.chunkNode[c])) {
                for (uint32_t b = b0; b < b1; ++b) {
                    const tmpc::Base &x = r.bases[b];
                    double mutationLogLikelihood = computeBaseLogLikeTM(params, x, x.special ? nullptr : tab[x.cls].data(), t);
                    acc += mutationLogLikelihood;
                }
            } else {
                for (uint32_t b = b0; b < b1; ++b) acc += r.bases[b].unsup;
            }
            b0 = b1;
        }
    }
    // the old detailMap had an entry for this name in this read (precomputed path, or inserted by an earlier lookup)
    static bool tmPresent(const AlignmentInfo *read, int slot, const string &name) {
        if (slot >= 0) return true;
        for (const auto &s : read->tmInserted) if (s == name) return true;
        return false;
    }

    // The sampler's likelihood of a state (the read loop of run_tree_proportion): logL and, if per_read != nullptr, every
    // read's term. pruned = all sources and their parents are in the search space.
    double eval_state_loglik(RunTreeProportionParams &params, MCMCiteration &state_t_1, const vector<string> &pathNames, const vector<string> &parentpathNames,
                             bool pruned, shared_ptr<Trailmix_struct> &dta, vector<double> *per_read);

    double calculateLogWeightedAverage(double logValueChild, double weightChild, double logValueParent, double weightParent) {

        // Log-sum-exp trick to compute log(a + b) from log(a) and log(b)
        double maxLogValue = std::max(logValueChild + std::log(weightChild), logValueParent + std::log(weightParent));
        double logSumExp = maxLogValue + std::log(std::exp(logValueChild + std::log(weightChild) - maxLogValue) + std::exp(logValueParent + std::log(weightParent) - maxLogValue));
        
        double logWeightSum = std::log(weightChild + weightParent);
        
        if (std::isinf(logWeightSum)) {
            std::cerr << "Error: Denominator is zero. Cannot compute log weighted average." << std::endl;
            return -std::numeric_limits<double>::infinity();
        }

        double logWeightedAverage = logSumExp - logWeightSum;

        return logWeightedAverage;
    }


   
    const int factorial(int n){
    if (n < 0) {
        // Invalid input, return an error value or throw an exception
        // depending on your requirements
        // For simplicity, let's return -1.0
        return -1.0L;
    } else if (n == 0) {
        // Base case: factorial of 0 is 1
        return 1.0L;
    } else {
        // Recursive case: factorial of n is n multiplied by factorial of (n-1)
        return static_cast<long double>(n) * factorial(n - 1);
    }
                             };

    // NOTE: vestigial/unused (references a "branch_combos" field that doesn't exist on
    // Trailmix_struct in either this codebase or upstream vgan_dev, and isn't called
    // anywhere); left as a type-correct stub rather than guessing at long-gone intent.
    int getBCIndex(const std::shared_ptr<Trailmix_struct>& dta, const std::vector<unsigned int>& combo) {
        return -1;
    }

    unsigned long long nChooseK(int n, int k) {
    if (k > n) {
        return 0;
    }

    // Optimization to reduce the number of multiplications
    if (k > n/2) {
        k = n - k;
    }

    unsigned long long result = 1;
    for (int i = 1; i <= k; ++i) {
        if (result > ULLONG_MAX / n) {
            // Handle overflow, if needed
            throw std::overflow_error("Integer overflow in nChooseK");
        }
        result *= n--;
        result /= i;
    }
    return result;
}


void get_proposal_sd(double acceptanceRate, int currentIteration, int totalIterations) {
    // Define ranges
    double minSD = 1e2;
    double maxSD = 1e2;

    // Increase the base adaptation rate
    double baseAdaptationRate = 0.1;

    // Define cutoff for adaptation: stop adapting after 50% of total iterations
    int cutoffIteration = totalIterations / 2;

    // The total number of iterations, used for adjusting the target acceptance rate
    int maxIterations = totalIterations;

    // Only adapt if we haven't reached the cutoff
    if (currentIteration < cutoffIteration) {

        // Adaptation rate decreases slowly as iterations progress, but doesn't get too small
        double adaptationRate = baseAdaptationRate / (1 + 0.001 * currentIteration);

        // Adjust the target acceptance rate dynamically based on progress in iterations
        double initialTargetAcceptanceRate = 0.50; // initial rate
        double finalTargetAcceptanceRate = 0.23; // final rate
        double targetAcceptanceRate = initialTargetAcceptanceRate -
            ((initialTargetAcceptanceRate - finalTargetAcceptanceRate) * currentIteration / maxIterations);

        // Adjust proposal SD
        if (acceptanceRate > targetAcceptanceRate) {
            proposal_sd = std::max(minSD, proposal_sd / (1.0 + adaptationRate));
        } else if (acceptanceRate < targetAcceptanceRate) {
            proposal_sd = std::min(maxSD, proposal_sd * (1.0 + adaptationRate));
        }
    }
}

// TrailMix-specific overload of get_proposal_sd (takes proposal_sd/acceptance_rate as
// explicit ref params rather than using the class member directly).
inline void get_proposal_sd(double& proposal_sd_ref, double& acceptance_rate, int current_iteration, int total_iterations, int burn_in) {
    std::mt19937 gen(mcmc_entropy_draw());

    std::uniform_int_distribution<> range_choice(0,5);
    int choice = range_choice(gen);

    if (choice == 0) {
        std::uniform_real_distribution<> range(1e-4, 1e-3);
        proposal_sd_ref = range(gen);
    } else if (choice == 1) {
        std::uniform_real_distribution<> range(1e-2, 1e-1);
        proposal_sd_ref = range(gen);
    } else if (choice == 2) {
        std::uniform_real_distribution<> range(1e-1, 1.0);
        proposal_sd_ref = range(gen);
    } else if (choice == 3) {
        std::uniform_real_distribution<> range(1.0, 10.0);
        proposal_sd_ref = range(gen);
    } else if (choice == 4) {
        std::uniform_real_distribution<> range(10.0, 100.0);
        proposal_sd_ref = range(gen);
    } else if (choice == 5) {
        std::uniform_real_distribution<> range(300.0, 800.0);
        proposal_sd_ref = range(gen);
    }
}

long double getQuantile2(const std::vector<long double>& sortedData, double q) {
    if (sortedData.empty()) {
        throw std::runtime_error("Vector is empty");
    }
    
    if (q < 0.0 || q > 1.0) {
        throw std::invalid_argument("Quantile must be between 0 and 1");
    }

    const auto n = sortedData.size();
    const auto index = (n - 1) * q;
    const auto lowerIndex = static_cast<size_t>(floor(index));
    const auto upperIndex = static_cast<size_t>(ceil(index));

    if (lowerIndex == upperIndex) {
        return sortedData[lowerIndex];
    } else {
        const auto frac = index - lowerIndex;
        return (1.0 - frac) * sortedData[lowerIndex] + frac * sortedData[upperIndex];
    }
}

// Generate thetaVec and max_branch_lens
std::pair<std::vector<double>, std::vector<double>> generateThetaVecAndMaxBranchLens(const std::vector<PosTree>& current_positions) {
    std::vector<double> thetaVec;
    std::vector<double> max_branch_lens;

    for (auto& p : current_positions) {
        thetaVec.emplace_back(max(0.001, p.theta));
        max_branch_lens.emplace_back(p.pos->dist);
    }

    return make_pair(thetaVec, max_branch_lens);
}

// Generate a vector of random numbers
std::vector<double> generateRandomNumbers(int size) {
    std::mt19937 gen(mcmc_entropy_draw());
    std::uniform_real_distribution<> dis(0.0, 1.0);

    std::vector<double> random_numbers(size);
    double sum = 0.0;

    for (double &num : random_numbers) {
        num = dis(gen);
        sum += num;
    }

    for (double &num : random_numbers) {
        num /= sum;
    }

    return random_numbers;
}



// Initialize the MCMCiteration state
MCMCiteration initializeState(RunTreeProportionParams& params) {
    MCMCiteration state;
    state.n_components = params.sources.size();

    // Generate random numbers
    std::vector<double> random_numbers = generateRandomNumbers(state.n_components);

    // Initialize current_positions
    state.positions_tree = initializePositions(random_numbers, params);

    // Generate thetaVec and max_branch_lens
    auto [thetaVec, max_branch_lens] = generateThetaVecAndMaxBranchLens(state.positions_tree);

    state.proportions = thetaVec;
    state.max_branch_lens = max_branch_lens;

    //std::vector<long double> LLvec_init = get_LLvec_init(state, params);
    double likelihood_t = params.logLike;
    state.logLike = likelihood_t;

    return state;
}

// Initialize current_positions
std::vector<PosTree> initializePositions(const std::vector<double>& random_numbers, RunTreeProportionParams& params) {
    std::vector<PosTree> current_positions(random_numbers.size());
    int index = 0;

    for (auto& p : current_positions) {
        p.pos = params.tr->nodes[params.sources[index]];
        p.pos_branch = 0.5;//1.0 / random_numbers.size();
        p.theta = random_numbers[index];
        p.branch_place_anc = 0.5;
        p.branch_place_der = 0.5;
        index++;
    }

    return current_positions;
}

// TrailMix-specific overloads of initializeState/initializePositions, which take an
// optional MCMC seed vector (dta->seed). Kept alongside (not replacing) the soibean-facing
// overloads above.
inline std::vector<PosTree> initializePositions(const std::vector<double>& random_numbers, RunTreeProportionParams& params, vector<double> &seed) {
    std::vector<PosTree> current_positions(random_numbers.size());
    int index = 0;

    for (auto& p : current_positions) {
        p.pos = params.tr->nodes[params.sources[index]];
        p.pos_branch = 0.0001;
        double seed_sum = std::accumulate(seed.begin(), seed.end(), 0.0);
        if (seed_sum == 1.0) {
            p.theta = seed[index];
        } else {
            p.theta = random_numbers[index];
        }
        p.branch_place_anc = 0.5;
        p.branch_place_der = 0.5;
        index++;
    }

    return current_positions;
}

inline MCMCiteration initializeState(RunTreeProportionParams& params, vector<double> &seed) {
    MCMCiteration state;
    state.n_components = params.sources.size();

    std::vector<double> random_numbers = generateRandomNumbers(state.n_components);
    state.positions_tree = initializePositions(random_numbers, params, seed);

    auto [thetaVec, max_branch_lens] = generateThetaVecAndMaxBranchLens(state.positions_tree);

    state.proportions = thetaVec;
    state.max_branch_lens = max_branch_lens;

    double likelihood_t = params.logLike;
    state.logLike = likelihood_t;

    return state;
}

double getQuantile2(const std::vector<double>& sortedData, double q) {
    if (sortedData.empty()) {
        throw std::runtime_error("Vector is empty");
    }
    
    if (q < 0.0 || q > 1.0) {
        throw std::invalid_argument("Quantile must be between 0 and 1");
    }

    const auto n = sortedData.size();
    const auto index = (n - 1) * q;
    const auto lowerIndex = static_cast<size_t>(floor(index));
    const auto upperIndex = static_cast<size_t>(ceil(index));

    if (lowerIndex == upperIndex) {
        return sortedData[lowerIndex];
    } else {
        const auto frac = index - lowerIndex;
        return (1.0 - frac) * sortedData[lowerIndex] + frac * sortedData[upperIndex];
    }
}

// Function to check if a node belongs to a given tree
bool isNodeInTree(const spidir::Tree* tree, spidir::Node* node) {
    for (int i = 0; i < tree->nodes.size(); ++i) {
        if (tree->nodes[i] == node) {
            return true;
        }
    }
    return false;
}
// Function to find the lowest common ancestor (LCA) of two nodes in a given tree
    spidir::Node* findLCA(const spidir::Tree* tree, spidir::Node* node1, spidir::Node* node2) {
    if (tree == nullptr || node1 == nullptr || node2 == nullptr) {
        throw std::runtime_error("Tree or node pointers are null.");
    }
    if (!isNodeInTree(tree, node1) || !isNodeInTree(tree, node2)) {
        throw std::runtime_error("One or both nodes do not belong to the provided tree.");
    }
    std::unordered_map<spidir::Node*, bool> ancestors;
    // Traverse ancestors of the first node and mark them
    spidir::Node* current = node1;
    while (current != nullptr) {
        ancestors[current] = true;
        current = current->parent;
    }
    // Traverse ancestors of the second node to find the common ancestor
    current = node2;
    while (current != nullptr) {
        if (ancestors.find(current) != ancestors.end()) {
            return current;  // Return the LCA node
        }
        current = current->parent;
    }
    throw std::runtime_error("No common ancestor found.");
}


// Function to calculate the distance to an ancestor node
double calculateDistanceToAncestor(spidir::Node* startNode, spidir::Node* ancestor) {
    double distance = 0.0;
    spidir::Node* current = startNode;
    while (current != nullptr && current != ancestor) {
        distance += (current->dist);
        current = current->parent;
    }
    return current == ancestor ? distance : -1.0; // Return -1 if ancestor is not found
}

const std::vector<double> getPatristicDistances(const spidir::Tree* tr, spidir::Node* node, int numofLeafs, double posonbranch) {
    if (!tr || !node) {
        throw std::runtime_error("Tree or node is null.");
    }
    std::vector<double> distances(numofLeafs, std::numeric_limits<double>::max());
    for (size_t i = 0; i < tr->nodes.size(); ++i) {
        const auto &leafNode = tr->nodes[i];
        if (!leafNode || !leafNode->isLeaf()) {
            continue;
        }
        spidir::Node* lca = findLCA(tr, node, leafNode);
        double distanceToLCAFromNode = calculateDistanceToAncestor(node, lca) - posonbranch;
        double distanceToLCAFromLeaf = calculateDistanceToAncestor(leafNode, lca);
        if (distanceToLCAFromNode >= 0.0 && distanceToLCAFromLeaf >= 0.0) {
            distances[i] = distanceToLCAFromNode + distanceToLCAFromLeaf;

        } else {
            //std::cerr << "Error calculating distance for leaf ID " << leafNode->name << std::endl;
        }
    }
    
    return distances;
}


const long double calculateEuclideanDistance(const std::vector<double> &vec1, const std::vector<double> &vec2) {
    if (vec1.empty() || vec2.empty()) {
        throw std::runtime_error("Input vectors are empty.");
    }

    size_t minSize = std::min(vec1.size(), vec2.size());
    if (minSize == 0) {
        throw std::runtime_error("One of the vectors is empty.");
    }

    long double sum = 0.0;
    for (size_t i = 0; i < minSize; ++i) {
        if (vec1[i] == std::numeric_limits<double>::max() || vec2[i] == std::numeric_limits<double>::max()) {
            //std::cerr << "Warning: Skipping comparison at index " << i << " due to invalid value." << std::endl;
            continue;
        }
        double diff = vec1[i] - vec2[i];
        sum += diff * diff;
    }
    return sqrt(sum);
}



    MCMC();
    MCMC(const MCMC & other);
    ~MCMC();
    MCMC & operator= (const MCMC & other);
};

// computes the softmax of the proposal vector.
// normalises so each proposal vector sums up to 1
template <typename T> const vector<T> MCMC::softmax(vector<T> &log_vec){
        long double K = 0.0;

        for (size_t i = 0; i<log_vec.size(); i++){

                K += exp(log_vec.at(i));
#ifdef DEBUGGENERATEVEC
                cerr << "sum to k " << K << endl;
#endif

        }
#ifdef DEBUGGENERATEVEC
        cerr << "K " << K << endl;
#endif

        vector<T> transformed_log_vec;
        for(size_t i = 0; i < log_vec.size(); i++){
                transformed_log_vec.emplace_back(exp(log_vec.at(i))/K);
        }

        return transformed_log_vec;
}




