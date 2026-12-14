// ajvar -- contamination estimation and endogenous genome inference for ancient hominin mtDNA.
//
// Pipeline (see docs/ajvar/DESIGN.md):
//   1. load the TrailMix mtDNA pangenome ONCE
//   2. map reads with the damage-aware SAFARI giraffe (the same subprocess TrailMix uses)
//   3. RPVG with k=2 sources -> initial two-source mixture
//   4. overall deamination profile from the GAM; endogenous profile = overall / endogenous fraction
//   5. two MCMC models (source 1 endogenous / source 2 endogenous), several chains each; pick the best
//   6. endogenous consensus with posterior-sampled contamination + damage, consensus of consensuses
//
// This translation unit reuses the TrailMix engine without modifying it. Trailmix's pipeline helpers are
// private members, so they are reached through the explicit-instantiation member-pointer trick below.
// Headers that define non-inline functions (trailmix_functions.h, tree.h, rpvg_main.hpp ...) are NOT included
// (duplicate symbols); the few free functions needed are re-declared and resolved from the existing objects.
#include "Ajvar.h"
#include "AjvarConsensus.h"
#include "AjvarDamage.h"
#include "ConsCons.h"
#include "TrailMix.h"
#include "precompute.h"
#include "fastq_order.h"
#ifdef AJVAR_DEBUG_HOOKS
#include "debug_score.h"   // verification harness: development builds only (compiled with -DAJVAR_DEBUG_HOOKS)
#endif
#include "io/register_libvg_io.hpp"
#include <vg/io/vpkg.hpp>
#include <sys/stat.h>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
#include <chrono>
#include <cstring>
#include <fstream>
#include <set>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <unordered_map>
#include <unordered_set>
#include <array>
#include <map>

// ---- free functions defined (non-inline) in existing objects; re-declared here, resolved at link time
int rpvg_main(int, char**);
std::vector<std::string> buildRpvgArguments(const std::shared_ptr<Trailmix_struct>&);
std::vector<std::string> buildRpvgArgumentsHaplotypeTranscripts(const std::shared_ptr<Trailmix_struct>&);
spidir::Tree make_tree_from_dnd(std::shared_ptr<Trailmix_struct>&);

// ---- access to private Trailmix members without touching TrailMix.h (explicit-instantiation trick, no macro)
namespace ajvar_ {
template <typename Tag, typename Tag::type M> struct Robber { friend typename Tag::type steal(Tag) { return M; } };
#define AJV_STEAL(NAME, RET, ARGS) \
  struct Tag_##NAME { using type = RET (Trailmix::*) ARGS; friend type steal(Tag_##NAME); }; \
  template struct Robber<Tag_##NAME, &Trailmix::NAME>;
#define AJV_CALL(obj, NAME, ...) ((obj).*steal(Tag_##NAME()))(__VA_ARGS__)
AJV_STEAL(readPHG, void, (shared_ptr<Trailmix_struct>&))
AJV_STEAL(load_mappabilities, void, (shared_ptr<Trailmix_struct>&))
AJV_STEAL(load_pangenome_map, void, (shared_ptr<Trailmix_struct>&))
AJV_STEAL(create_path_node_map, void, (shared_ptr<Trailmix_struct>&))
AJV_STEAL(load_hap_combos, void, (shared_ptr<Trailmix_struct>&))
AJV_STEAL(load_tpms, void, (shared_ptr<Trailmix_struct>&))
AJV_STEAL(initializeParams, void, (RunTreeProportionParams&, shared_ptr<Trailmix_struct>&))
AJV_STEAL(get_seed_source_estimates, void, (shared_ptr<Trailmix_struct>&, const vector<string>&))
AJV_STEAL(map_giraffe, void, (const string&, shared_ptr<Trailmix_struct>&))
AJV_STEAL(modifyPathNameInPlace, void, (shared_ptr<Trailmix_struct>&, string&, bool))
AJV_STEAL(paths_through_node, vector<string>, (const bdsg::HashGraph&, const bdsg::handle_t&))
} // namespace ajvar_

namespace ajvar_ {

using Clock = std::chrono::steady_clock;
static double secs(Clock::time_point a) { return std::chrono::duration<double>(Clock::now() - a).count(); }

// ------------------------------------------------------------------------------------------------ options
enum class Stage { Setup = 0, Map = 1, Rpvg = 2, Damage = 3, Models = 4, Consensus = 5, All = 6 };

static Stage parse_stage(const string &s) {
    if (s == "setup") return Stage::Setup;
    if (s == "map") return Stage::Map;
    if (s == "rpvg") return Stage::Rpvg;
    if (s == "damage") return Stage::Damage;
    if (s == "models") return Stage::Models;
    if (s == "consensus") return Stage::Consensus;
    throw runtime_error("[ajvar] unknown stage '" + s + "' (setup|map|rpvg|damage|models|consensus)");
}

struct Options {
    string fq1, fq2, gam;
    bool interleaved = false;
    string out = "ajvar_out";
    string tm_dir;                 // resolved in run()
    string graph_prefix = "graph";
    string tmp_dir;                // default: <out>_tmp
    unsigned threads = 1;
    string library = "auto";       // double | single | auto
    unsigned chains = 4;
    int iter = 6000;
    int burnin = 2000;
    int depth = 10;
    unsigned replicates = 1000;
    double modern_damage = 0.02;   // modern contaminant deamination as a fraction of the endogenous profile
    unsigned min_len = 20;         // reads shorter than this are not used (Damage needs >= 15)
    unsigned long long seed = 0;   // 0 = random
    bool keep_tmp = false;
    double endo_prior_odds = 3.0;        // prior odds of the placed endogenous haplotype's base against each other base in the consensus (1 = no prior)
    bool no_mcmc = false;                // skip the MCMC placement models: roles, fraction and placements from the pile only
    // second-genome search when RPVG's pair is degenerate: "exhaustive" scores every tree node (default); "spread" scores --spread-leaves evenly spaced leaves per role, anchored on the
    // RPVG k=1 haplotype (non-archaic contaminant leaves, archaic ones allowed for the endogenous role), only when RPVG's k=2 pair is degenerate; "spread-all" also instead of the
    // exhaustive search when a distinct pair shows no contamination
    string candidate_search = "exhaustive";
    unsigned spread_leaves = 16;
    bool role_damage = true;             // pile role test: decide which genome is ancient with every read's terminal damage evidence (all columns, profile over the ancient fraction) included; --no-role-damage switches it off
    bool rpvg_k1 = true;                 // spread searches: run RPVG with k=1 for the anchor (false: the dominant source of the k=2 pair)
    bool k1_model = true;                // MCMC mode: also run the one-source sampler model K (k = 1, reported in <out>_k_models.tsv only); --no-k1-model skips it
    // Candidate restrictions (opt-in, 2026-12-14; see setup_restrictions). Off by default: every tree node can be either genome.
    bool present_day_contaminant = false;   // --present-day-contaminant: the contaminant must be a present-day human node (not archaic, not an ancestor of the human/archaic split)
    string sample_species = "any";          // --sample-species modern | archaic | any: the tree nodes allowed as the endogenous genome
    string archaic_clade;                   // --archaic-clade NODE: root of the archaic clade (default: the MRCA of the archaic anchor genomes of the database)
    bool length_term = true;                // --no-length-term: no fragment-length term in the mixture likelihood of the estimate (ablation)
    bool verbose = false;
    Stage stop_after = Stage::All;
    // hidden, for development: skip RPVG/MCMC and assume "ENDOGENOUS_NAME,CONTAMINANT_NAME" with this endogenous fraction
    string debug_sources;
    double debug_pi = 0.5;
};

// ------------------------------------------------------------------------------------------------ logging
static std::ostream *g_log = &std::cerr;
static void logmsg(const string &m) {
    (*g_log) << "[ajvar] " << m << endl;
}

// Silences the very chatty engine output (precompute progress etc.) by sending std::cerr to a file for a scope.
struct CerrToFile {
    std::ofstream f;
    std::streambuf *old = nullptr;
    explicit CerrToFile(const string &path) {
        f.open(path, std::ios::app);
        old = std::cerr.rdbuf(f.rdbuf());
    }
    ~CerrToFile() { std::cerr.rdbuf(old); }
};

// ------------------------------------------------------------------------------------------------ pipeline state
struct Context {
    Options opt;
    string cwdProg;
    shared_ptr<Trailmix_struct> dta;
    unique_ptr<spidir::Tree> tree;
    Trailmix tm;                         // only used to reach private members via AJV_CALL
    string out_dir;                      // directory part of opt.out ("" = cwd)
    // mapping / reads
    size_t n_reads_total = 0, n_reads_unmapped = 0, n_reads_short = 0, n_reads_used = 0;
    // RPVG
    vector<string> source_paths;         // longname of the two signature nodes (path names as in the tree)
    vector<int> source_nodes;            // spidir node ids of the two signature nodes
    vector<double> rpvg_props;           // initial proportions (normalized) of the two sources
    double rpvg_posterior = 0;
    // contaminant discovery: RPVG's best two-haplotype combination can be one haplotype twice (a clean sample) or two near-identical ones;
    // the second source is then found by scanning a panel of clade representatives (discover_contaminant)
    bool scan_needed = false;
    string scan_reason;
    bool scan_done = false, scan_detected = true;
    double scan_delta_ll = 0, scan_pi_first = 1.0, scan_tree_distance = NAN;
    string scan_candidate;
    size_t scan_panel_size = 0;
    vector<double> scan_pi_first_draws;  // posterior draws of the fraction of source 1 given the best panel contaminant (flat prior, no length term)
    int k1_node = -1;                    // RPVG k=1 haplotype (anchor of the spread search), spidir node id; -1 = not available
    string k1_name;
    double k1_prob = NAN;
    struct Scenario { string stage, scenario, endo, cont; double start_contamination = NAN, contamination = NAN, loglik = NAN, margin = NAN; bool chosen = false; };
    vector<Scenario> scenarios;          // every scenario that was scored (written to <out>_scenarios.tsv)
    // damage
    DamageData damage;
    std::unique_ptr<Pileup> pileup;      // the reads piled up on the alignment columns (built once, used by the contaminant search and the consensus)
    vector<string> node_seq;             // per tree node: its sequence per alignment column (N where the node has no path); built on demand
    vector<char> node_has_seq;
    vector<vector<int32_t>> node_gapcols;   // per tree node: the columns its path skips (node_seq has N there, the k-model scores them as the gap allele)
    // archaic clade and candidate restrictions (setup_restrictions)
    int archaic_root = -1;                  // tree node at the root of the archaic clade; -1 = none found
    vector<char> archaic;                   // per tree node: in the archaic clade (the root and everything below it); empty if archaic_root < 0
    vector<char> endo_ok, cont_ok;          // per tree node: allowed as the endogenous / the contaminant genome; EMPTY = every node allowed (no restriction)
    string endo_restriction = "any", cont_restriction = "any";
    std::mt19937_64 rng;
};
static inline bool endo_allowed(const Context &C, int n) { return C.endo_ok.empty() || (n >= 0 && n < (int) C.endo_ok.size() && C.endo_ok[n]); }
static inline bool cont_allowed(const Context &C, int n) { return C.cont_ok.empty() || (n >= 0 && n < (int) C.cont_ok.size() && C.cont_ok[n]); }
static inline bool restricted(const Context &C) { return !C.endo_ok.empty() || !C.cont_ok.empty(); }
// role assignment "anc is the ancient (endogenous) genome, mod the contaminant" allowed by the restrictions
static inline bool roles_allowed(const Context &C, int anc, int mod) { return endo_allowed(C, anc) && cont_allowed(C, mod); }

static bool file_exists(const string &p) { return std::filesystem::exists(p); }

static void require_file(const string &p, const string &what) {
    if (!file_exists(p)) throw runtime_error("[ajvar] missing " + what + ": " + p);
}

static string add_slash(string s) { if (!s.empty() && s.back() != '/') s += '/'; return s; }

// ------------------------------------------------------------------------------------------------ pantranscriptome check
// RPVG's haplotype-transcript pass needs one row per graph haplotype in pantranscriptome.txt. A graph directory whose file was
// built for a different (smaller) graph makes RPVG abort with an assertion deep inside its inference. Detect that up front and,
// instead of touching the user's files, build a corrected file in the run's temporary directory (symlinks for everything else).
static void ensure_pantranscriptome(Context &C) {
    auto &d = *C.dta;
    vector<string> expected;
    d.graph.for_each_path_handle([&](const handlegraph::path_handle_t &h) {
        expected.emplace_back("_gbwt_ref_" + d.graph.get_path_name(h) + "_0_0");
    });
    std::unordered_set<string> have;
    {
        std::ifstream f(d.graph_dir + "pantranscriptome.txt");
        string line;
        getline(f, line);                                        // header
        while (getline(f, line)) {
            const size_t tab = line.find('\t');
            have.insert(tab == string::npos ? line : line.substr(0, tab));
        }
    }
    size_t missing = 0;
    for (const auto &n : expected) if (!have.count(n)) ++missing;
    if (missing == 0) return;

    const string overlay = add_slash(C.opt.tmp_dir) + "ajvardb/";
    std::filesystem::create_directories(overlay);
    for (const auto &e : std::filesystem::directory_iterator(d.graph_dir)) {
        if (e.path().filename() == "pantranscriptome.txt") continue;
        const auto link = std::filesystem::path(overlay) / e.path().filename();
        if (!std::filesystem::exists(link)) std::filesystem::create_symlink(std::filesystem::canonical(e.path()), link);
    }
    {
        std::ofstream f(overlay + "pantranscriptome.txt");
        f << "Name\tLength\tTranscript\tHaplotypes\n";
        size_t i = 0;
        for (const auto &n : expected) f << n << '\t' << 16584 << '\t' << "ENST" << ++i << '\t' << n << '\n';
    }
    logmsg("WARNING: " + d.graph_dir + "pantranscriptome.txt lists " + to_string(have.size()) + " haplotypes but the graph has " + to_string(expected.size())
           + " (" + to_string(missing) + " missing); RPVG would abort. Using a pantranscriptome generated from the graph's paths: " + overlay);
    d.graph_dir = overlay;
}

// ------------------------------------------------------------------------------------------------ setup
static void setup_context(Context &C) {
    const Options &o = C.opt;
    auto T0 = Clock::now();

    // all reference files must exist before we spend minutes loading the graph
    const string pfx = o.tm_dir + o.graph_prefix;
    for (const char *ext : {".og", ".gbwt", ".gg", ".xg", ".giraffe.gbz", ".dist", ".min", ".ry"})
        require_file(pfx + ext, string("graph file ") + ext);
    for (const char *f : {"haps.treefile", "mappability.tsv", "parsed_pangenome_mapping", "pantranscriptome.txt"})
        require_file(o.tm_dir + f, string("TrailMix file ") + f);
    require_file(C.cwdProg + "../dep/safari_vg/bin/vg", "SAFARI mapper (dep/safari_vg/bin/vg)");
    require_file(C.cwdProg + "../share/vgan/damageProfiles/none.prof", "damage profile none.prof");

    C.dta = make_shared<Trailmix_struct>();
    auto &d = *C.dta;
    d.graph_dir = o.tm_dir;
    d.graph_prefix = o.graph_prefix;
    d.cwdProg = C.cwdProg;
    d.tmpdir = add_slash(o.tmp_dir);
    std::filesystem::create_directories(d.tmpdir);
    d.rpvg_gamfilename = d.tmpdir + "reads_" + random_string(7) + ".gam";
    d.TM_outputfilename = o.out + "_";
    d.n_threads = o.threads;
    d.k = 2;
    d.fastq1filename = o.fq1;
    d.fastq2filename = o.fq2;
    d.interleaved = o.interleaved;
    d.gamfilename = o.gam;
    d.running_trailmix = true;
    d.cont_mode = true;
    d.iter = o.iter;
    d.burnin = o.burnin;
    d.chains = o.chains;
    d.depth = o.depth;
    d.randStart = false;
    d.treePath = o.tm_dir + "haps.treefile";
    d.qscore_vec = get_qscore_vec();
    d.is_ancient_vec = vector<bool>{true, false};

    logmsg("loading GBWT index and GBWT graph ...");
    d.gbwt = vg::io::VPKG::load_one<gbwt::GBWT>(pfx + ".gbwt");
    d.gbwtgraph = vg::io::VPKG::load_one<gbwtgraph::GBWTGraph>(pfx + ".gg");

    C.tree.reset(new spidir::Tree(make_tree_from_dnd(C.dta)));
    if (C.tree->nodes.size() == 0) throw runtime_error("[ajvar] the tree (haps.treefile) is empty");
    d.tree = C.tree.get();

    const string none = C.cwdProg + "../share/vgan/damageProfiles/none.prof";
    d.none_prof = none;
    d.deam5pfreqE = none;      // SAFARI is run with no damage prior for the first mapping, like trailmix's default
    d.deam3pfreqE = none;

    logmsg("deserialising graph " + pfx + ".og (this is the slow part; done once) ...");
    {
        CerrToFile quiet(o.out + "_engine.log");
        AJV_CALL(C.tm, readPHG, C.dta);
        AJV_CALL(C.tm, load_mappabilities, C.dta);
        AJV_CALL(C.tm, load_pangenome_map, C.dta);
    }
    for (int Q = 0; Q != 100; ++Q) d.incorrect_mapping_vec.emplace_back(get_p_incorrectly_mapped(Q));
    ensure_pantranscriptome(C);

    // sanity: every leaf of the tree must exist as a graph path (otherwise MCMC crashes mid-run)
    {
        std::unordered_set<string> have(d.path_names.begin(), d.path_names.end());
        size_t miss = 0;
        for (int ni = 0; ni < C.tree->nodes.size(); ++ni) {
            auto *n = C.tree->nodes[ni];
            if (n && n->isLeaf()) {
                string nm = n->longname; AJV_CALL(C.tm, modifyPathNameInPlace, C.dta, nm, false);
                if (!have.count(nm) && !have.count(n->longname)) ++miss;
            }
        }
        if (miss) logmsg("WARNING: " + to_string(miss) + " tree leaves have no matching graph path; check that --ajvardb and --dbprefix belong together");
    }

    for (unsigned i = d.minid; i < d.minid + d.nodevector.size(); ++i)
        d.nodepaths.emplace_back(AJV_CALL(C.tm, paths_through_node, d.graph, d.graph.get_handle(i)));

    ostringstream ss;
    ss << "setup done in " << fixed << setprecision(1) << secs(T0) << " s: " << d.path_names.size() << " graph paths, "
       << C.tree->nodes.size() << " tree nodes (" << d.n_leaves << " leaves), node ids " << d.minid << ".." << d.maxid;
    logmsg(ss.str());
}

// ------------------------------------------------------------------------------------------------ mapping + GAM ingestion
// Reads an alignment stream (FIFO from SAFARI, or a GAM file), drops reads that cannot be used downstream, and writes
// dta->rpvg_gamfilename (the file RPVG and the precompute step consume).
static void ingest_gam(Context &C, const string &source) {
    auto &d = *C.dta;
    std::ifstream in(source, std::ios::binary);
    if (!in) throw runtime_error("[ajvar] cannot open alignment stream " + source);
    vector<vg::Alignment> keep;
    function<void(vg::Alignment&)> lambda = [&](vg::Alignment &a) {
        ++C.n_reads_total;
        const bool mapped = a.identity() != 0 && a.path().mapping_size() > 0;
        if (!mapped) { ++C.n_reads_unmapped; keep.emplace_back(a); return; }   // RPVG/precompute ignore these; kept for counting
        if (a.sequence().size() < max<size_t>(C.opt.min_len, d.dmg.MINLENGTHFRAGMENT)) { ++C.n_reads_short; return; }
        if (a.sequence().size() > d.dmg.MAXLENGTHFRAGMENT) { ++C.n_reads_short; return; }   // the damage tables stop at 1000 bp
        ++C.n_reads_used;
        keep.emplace_back(a);
    };
    vg::io::for_each(in, lambda);
    // The mapper emits alignments in thread-completion order, which differs between runs with more than one thread. Everything downstream (pileup read
    // ids, the order of the observations within a column, the sampler's sums over reads; MCMC mode, the pile and RPVG all read the GAM written below)
    // follows this order, so the reads are put back into their order in the FASTQ input (fastq_order.h; ties: sequence, qualities, mapping quality,
    // path). Output is then identical for a fixed seed and any thread count. A GAM given with -g is used in its own order.
    if (C.opt.gam.empty()) {
        size_t unmatched = 0;
        vector<size_t> perm;
        try {
            perm = fqorder::input_order(keep, d.fastq1filename, d.fastq2filename, &unmatched);
        } catch (const std::exception &e) {
            throw runtime_error(string("[ajvar] cannot read the FASTQ input to restore the read order: ") + e.what());
        }
        fqorder::apply_order(keep, perm);
        if (unmatched && unmatched == keep.size())
            logmsg("WARNING: none of the " + to_string(unmatched) + " alignments has a read name found when re-reading the FASTQ input (a pipe or stdin cannot be read twice?); "
                   "they are ordered by name, so results do not depend on -t but are not those of the input order");
        else if (unmatched) logmsg("WARNING: " + to_string(unmatched) + " alignments have a read name that is not in the FASTQ input; they are placed last, by name");
    }
    {
        auto emitter = vg::io::VGAlignmentEmitter(d.rpvg_gamfilename, "GAM", d.n_threads);
        emitter.emit_mapped_single(move(keep));
    }
    if (C.n_reads_used == 0) throw runtime_error("[ajvar] no mapped reads (of " + to_string(C.n_reads_total) + ") - nothing to analyze");
}

static void map_reads(Context &C) {
    auto T0 = Clock::now();
    auto &d = *C.dta;
    if (!C.opt.gam.empty()) {
        logmsg("using pre-mapped alignments " + C.opt.gam);
        ingest_gam(C, C.opt.gam);
    } else {
        logmsg("mapping reads with SAFARI giraffe (" + to_string(C.opt.threads) + " threads) ...");
        string fifo = d.tmpdir + "gam_" + random_string(9);
        d.fifo_A = fifo.c_str();
        if (mkfifo(d.fifo_A, 0600) != 0) throw runtime_error("[ajvar] mkfifo failed for " + fifo);
        d.pid1 = fork();
        if (d.pid1 < 0) throw runtime_error("[ajvar] fork failed");
        if (d.pid1 == 0) {
            // the SAFARI binary takes its thread count from OpenMP's environment (trailmix passes no -t)
            setenv("OMP_NUM_THREADS", to_string(C.opt.threads).c_str(), 1);
            setenv("TMPDIR", d.tmpdir.c_str(), 1);
            AJV_CALL(C.tm, map_giraffe, string(""), C.dta);
            _exit(0);
        }
        ingest_gam(C, fifo);
        int st = 0; waitpid(d.pid1, &st, 0);
        std::filesystem::remove(fifo);
        if (WIFEXITED(st) && WEXITSTATUS(st) != 0) throw runtime_error("[ajvar] mapping process failed");
    }
    ostringstream ss;
    ss << "mapping done in " << fixed << setprecision(1) << secs(T0) << " s: " << C.n_reads_total << " reads, "
       << C.n_reads_used << " usable, " << C.n_reads_unmapped << " unmapped, " << C.n_reads_short << " shorter than min length";
    logmsg(ss.str());
}

// ------------------------------------------------------------------------------------------------ RPVG (k=2)
static void run_rpvg(Context &C) {
    auto T0 = Clock::now();
    auto &d = *C.dta;
    if (const char *reuse = getenv("AJVAR_DEBUG_RPVG_DIR")) {          // development aid: reuse rpvg_hap.txt / rpvg_ht.txt of an earlier run
        for (const char *f : {"rpvg_hap.txt", "rpvg_ht.txt"})
            std::filesystem::copy_file(string(reuse) + "/" + f, d.tmpdir + f, std::filesystem::copy_options::overwrite_existing);
        logmsg(string("reusing RPVG output from ") + reuse);
    } else {
    logmsg("running RPVG (k=2 haplotype mixture) ...");
    // The two passes read the same GAM and do not depend on each other (each spends most of its time clustering and in a
    // single-threaded Gibbs run), so they run side by side. TrailMix runs them one after the other.
    pid_t pids[2] = {-1, -1};
    for (int pass = 0; pass < 2; ++pass) {
        pids[pass] = fork();
        if (pids[pass] < 0) throw runtime_error("[ajvar] fork failed for RPVG");
        if (pids[pass] == 0) {
            freopen((C.opt.out + "_engine.log").c_str(), "a", stderr);
            auto args = pass == 0 ? buildRpvgArguments(C.dta) : buildRpvgArgumentsHaplotypeTranscripts(C.dta);
            std::vector<char*> av;
            for (auto &s : args) av.push_back(const_cast<char*>(s.c_str()));
            int rc = rpvg_main((int) av.size(), av.data());
            _exit(rc == 0 ? 0 : 3);
        }
    }
    for (int pass = 0; pass < 2; ++pass) {
        int st = 0; waitpid(pids[pass], &st, 0);
        if (!WIFEXITED(st) || WEXITSTATUS(st) != 0)
            throw runtime_error("[ajvar] RPVG pass " + to_string(pass) + " failed (see " + C.opt.out + "_engine.log)");
    }
    }
    // keep a copy of the raw RPVG output next to the results
    for (auto &p : {pair<string,string>{"rpvg_hap.txt", "_rpvg_haplotypes.txt"}, {"rpvg_ht.txt", "_rpvg_haplotype_transcripts.txt"}})
        if (file_exists(d.tmpdir + p.first))
            std::filesystem::copy_file(d.tmpdir + p.first, C.opt.out + p.second, std::filesystem::copy_options::overwrite_existing);

    {
        CerrToFile quiet(C.opt.out + "_engine.log");
        d.tpms.clear(); d.hap_combos.clear();
        AJV_CALL(C.tm, load_hap_combos, C.dta);
        AJV_CALL(C.tm, load_tpms, C.dta);
        AJV_CALL(C.tm, create_path_node_map, C.dta);
    }
    ostringstream ss;
    ss << "RPVG done in " << fixed << setprecision(1) << secs(T0) << " s: " << d.hap_combos.size() << " haplotype combinations, "
       << d.tpms.size() << " haplotype-transcript estimates";
    logmsg(ss.str());
}

// ------------------------------------------------------------------------------------------------ RPVG (k=1)
// The most probable single haplotype (RPVG with ploidy 1): the anchor ("the endogenous genome" in one role, "the contaminant" in the other) of the spread search.
// Run only when the search needs it; the output is cached like the k=2 passes (AJVAR_DEBUG_RPVG_DIR/rpvg_hap_k1.txt).
static void run_rpvg_k1(Context &C) {
    auto T0 = Clock::now();
    auto &d = *C.dta;
    if (C.k1_node >= 0) return;
    const string out = d.tmpdir + "rpvg_hap_k1.txt";
    bool reused = false;
    if (const char *reuse = getenv("AJVAR_DEBUG_RPVG_DIR")) {
        const string src = string(reuse) + "/rpvg_hap_k1.txt";
        if (file_exists(src)) {
            std::filesystem::copy_file(src, out, std::filesystem::copy_options::overwrite_existing);
            reused = true;
            logmsg("reusing the RPVG k=1 output from " + src);
        }
    }
    if (!reused) {
        logmsg("running RPVG (k=1, the most probable single haplotype) ...");
        const unsigned k_old = d.k;
        d.k = 1;
        auto args = buildRpvgArguments(C.dta);
        d.k = k_old;
        for (size_t i = 0; i + 1 < args.size(); ++i) if (args[i] == "-o") args[i + 1] = d.tmpdir + "rpvg_hap_k1";
        // A plain fork() + rpvg_main() in the child hangs when this process has already run OpenMP regions (the inherited thread pool is dead in the child; seen in the whole-tree
        // fallback of spread-all), so the child is a fresh process: this binary again, through the hidden option --internal-rpvg (handled first in Ajvar::run).
        char exe[4096];
        const ssize_t en = readlink("/proc/self/exe", exe, sizeof(exe) - 1);
        if (en <= 0) throw runtime_error("[ajvar] cannot locate this executable for RPVG k=1");
        exe[en] = 0;
        vector<string> sargs = {exe, "ajvar", "--internal-rpvg"};
        sargs.insert(sargs.end(), args.begin(), args.end());
        std::vector<char*> av;
        for (auto &a : sargs) av.push_back(const_cast<char*>(a.c_str()));
        av.push_back(nullptr);
        const int logfd = open((C.opt.out + "_engine.log").c_str(), O_WRONLY | O_APPEND | O_CREAT, 0644);
        pid_t pid = fork();
        if (pid < 0) throw runtime_error("[ajvar] fork failed for RPVG k=1");
        if (pid == 0) {                                                // only async-signal-safe calls between fork and exec
            if (logfd >= 0) dup2(logfd, 2);
            execv(exe, av.data());
            _exit(4);
        }
        if (logfd >= 0) close(logfd);
        int st = 0; waitpid(pid, &st, 0);
        if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) throw runtime_error("[ajvar] RPVG (k=1) failed (see " + C.opt.out + "_engine.log)");
    }
    if (!file_exists(out)) throw runtime_error("[ajvar] RPVG (k=1) wrote no output: " + out);
    std::filesystem::copy_file(out, C.opt.out + "_rpvg_k1_haplotypes.txt", std::filesystem::copy_options::overwrite_existing);
    // rows: Name_1 ClusterID HaplotypingProbability (header first); the most probable haplotype overall
    ifstream in(out);
    string line;
    vector<string> head;
    string best_name; double best_p = -1;
    while (getline(in, line)) {
        istringstream ls(line);
        vector<string> f; string t;
        while (ls >> t) f.push_back(t);
        if (f.empty()) continue;
        if (head.empty()) { head = f; continue; }
        if (f.size() < 2) continue;
        double pr = NAN;
        try { pr = stod(f.back()); } catch (...) { continue; }
        if (pr > best_p) { best_p = pr; best_name = f[0]; }
    }
    if (best_name.empty()) { logmsg("RPVG k=1 returned no haplotype; the anchor is taken from the k=2 pair"); return; }
    string nm = best_name;
    if (nm.rfind("_gbwt_ref_", 0) == 0) {                          // the same name normalization as Trailmix::load_hap_combos
        nm = nm.substr(10);
        const size_t pos = nm.find("_0_0");
        if (pos != string::npos) nm = nm.substr(0, pos);
    }
    AJV_CALL(C.tm, modifyPathNameInPlace, C.dta, nm, false);
    auto it = d.path_node_map.find(nm);
    if (it == d.path_node_map.end()) { logmsg("RPVG k=1 haplotype " + best_name + " is not in the tree; the anchor is taken from the k=2 pair"); return; }
    C.k1_node = d.tree->nodes[it->second]->name;
    C.k1_name = d.originalPathNames.count(d.tree->nodes[it->second]->longname) ? d.originalPathNames[d.tree->nodes[it->second]->longname] : best_name;
    C.k1_prob = best_p;
    ostringstream ss;
    ss << "RPVG k=1 done in " << fixed << setprecision(1) << secs(T0) << " s: haplotype " << C.k1_name << " (probability " << setprecision(3) << best_p << ")";
    logmsg(ss.str());
}

// Distance (sum of branch lengths) between two tree nodes.
static double tree_distance(spidir::Node *a, spidir::Node *b) {
    std::unordered_map<spidir::Node*, double> up;
    double s = 0;
    for (auto *n = a; n; n = n->parent) { up[n] = s; s += n->dist; }
    s = 0;
    for (auto *n = b; n; n = n->parent) {
        auto it = up.find(n);
        if (it != up.end()) return it->second + s;
        s += n->dist;
    }
    return NAN;
}

static string node_label_of(Context &C, int node) {
    auto &d = *C.dta;
    const string ln = C.tree->nodes[node]->longname;
    auto it = d.originalPathNames.find(ln);
    return it != d.originalPathNames.end() ? it->second : ln;
}

// ------------------------------------------------------------------------------------------------ archaic clade, candidate restrictions
// The archaic clade is found on the tree, not from a list of archaic genomes: its root is the most recent common ancestor of the archaic anchor
// genomes of the database (Chagyrskaya 8 MK388903.1 and the Denisovan MT576650.1-MT576653.1; in ajvardb Node6213, the Neanderthal + Denisovan
// clade with all 25 archaic tips), or the node given with --archaic-clade. Every node at or below that root is archaic. The nodes on the path from
// the root's parent up to the tree root are ancestors of the human/archaic split. Every other node is a present-day human node: a haplotype of the
// human tree or a reconstructed ancestor of human haplotypes only.
//   --present-day-contaminant      the contaminant must be a present-day human node
//   --sample-species modern        the endogenous genome must be a present-day human node (anatomically modern human samples)
//   --sample-species archaic       the endogenous genome must be in the archaic clade (Neanderthal / Denisovan samples)
// Without these options (the default) endo_ok / cont_ok stay empty and every tree node is a candidate for both roles, as before.
static void setup_restrictions(Context &C) {
    const Options &o = C.opt;
    const size_t nn = C.tree->nodes.size();
    auto node_at = [&](size_t n) { return C.tree->nodes[n]; };
    string how;
    if (!o.archaic_clade.empty()) {
        for (size_t n = 0; n < nn && C.archaic_root < 0; ++n)
            if (node_at(n) && (node_label_of(C, (int) n) == o.archaic_clade || node_at(n)->longname == o.archaic_clade)) C.archaic_root = (int) n;
        if (C.archaic_root < 0) throw runtime_error("[ajvar] --archaic-clade: no tree node is called '" + o.archaic_clade + "'");
        how = "given with --archaic-clade";
    } else {
        static const char *ACC[] = {"MK388903.1", "MT576650.1", "MT576651.1", "MT576652.1", "MT576653.1"};
        vector<int> anchors;
        for (size_t n = 0; n < nn; ++n) if (node_at(n) && node_at(n)->isLeaf()) {
            const string lb = node_label_of(C, (int) n);
            for (const char *a : ACC) if (lb == a) anchors.push_back((int) n);
        }
        if (!anchors.empty()) {
            spidir::Node *m = node_at(anchors[0]);
            for (size_t i = 1; i < anchors.size(); ++i) {
                std::unordered_set<spidir::Node*> up;
                for (auto *x = m; x; x = x->parent) up.insert(x);
                auto *x = node_at(anchors[i]);
                while (x && !up.count(x)) x = x->parent;
                if (x) m = x;
            }
            C.archaic_root = m->name;
            how = "MRCA of " + to_string(anchors.size()) + " archaic anchor genomes";
        }
    }
    vector<char> split_anc(nn, 0);
    size_t n_arch = 0, n_arch_tips = 0;
    if (C.archaic_root >= 0) {
        spidir::Node *m = node_at(C.archaic_root);
        C.archaic.assign(nn, 0);
        for (size_t n = 0; n < nn; ++n) if (node_at(n))
            for (auto *x = node_at(n); x; x = x->parent) if (x == m) { C.archaic[n] = 1; ++n_arch; n_arch_tips += node_at(n)->isLeaf(); break; }
        for (auto *x = m->parent; x; x = x->parent) split_anc[x->name] = 1;
    }
    const bool want = o.present_day_contaminant || o.sample_species != "any";
    if (!want) return;
    if (C.archaic_root < 0)
        throw runtime_error("[ajvar] --present-day-contaminant / --sample-species need the archaic clade, but none of the archaic anchor genomes (MK388903.1, MT576650.1-MT576653.1) "
                            "is a tip of this tree; give its root with --archaic-clade");
    vector<char> present(nn, 0);
    size_t n_present = 0;
    spidir::Node *hm = nullptr;                                          // MRCA of the present-day tips (logged)
    for (size_t n = 0; n < nn; ++n) if (node_at(n) && !C.archaic[n] && !split_anc[n]) {
        present[n] = 1; ++n_present;
        if (!node_at(n)->isLeaf()) continue;
        if (!hm) { hm = node_at(n); continue; }
        std::unordered_set<spidir::Node*> up;
        for (auto *x = hm; x; x = x->parent) up.insert(x);
        auto *x = node_at(n);
        while (x && !up.count(x)) x = x->parent;
        if (x) hm = x;
    }
    if (o.present_day_contaminant) { C.cont_ok = present; C.cont_restriction = "present_day"; }
    if (o.sample_species == "modern") { C.endo_ok = present; C.endo_restriction = "modern"; }
    else if (o.sample_species == "archaic") { C.endo_ok = C.archaic; C.endo_restriction = "archaic"; }
    string split;
    for (size_t n = 0; n < nn; ++n) if (split_anc[n]) split += (split.empty() ? "" : ",") + node_label_of(C, (int) n);
    ostringstream ss;
    ss << "candidate restriction: endogenous genome " << (C.endo_restriction == "modern" ? "present-day human nodes only (--sample-species modern, " + to_string(n_present) + " nodes)"
                                                     : C.endo_restriction == "archaic" ? "archaic clade only (--sample-species archaic, " + to_string(n_arch) + " nodes)" : string("any node"))
       << "; contaminant " << (o.present_day_contaminant ? "present-day human nodes only (" + to_string(n_present) + " nodes)" : string("any node"))
       << "; archaic clade " << node_label_of(C, C.archaic_root) << " (" << how << "; " << n_arch_tips << " tips, " << n_arch << " nodes); ancestors of the human/archaic split, in neither set: "
       << (split.empty() ? string("none") : split) << "; MRCA of the present-day tips " << (hm ? node_label_of(C, hm->name) : string("NA"));
    logmsg(ss.str());
}

static const double MIN_DETECTION_GAIN = 25.0;          // log-likelihood gain of the two-genome model over a single genome needed to call contamination
static const size_t MIN_MINOR_READS = 6;                // at least this many reads assigned to the minor genome, ...
static const size_t MIN_MINOR_COLUMNS = 8;              // the minor genome's reads must show its allele at this many distinct differing columns ...
static const size_t MIN_MINOR_WINDOWS = 3;              // ... spread over this many 1-kb windows of the molecule
static const size_t MIN_DIAG_COLUMNS = 30;              // a contaminant candidate must differ from the endogenous genome at this many columns
static const double MIN_SOURCE_DISTANCE = 0.002;       // below this (about 30 differences) two placed sources are not separable by the read data

// Choose the two starting sources (signature nodes) and their RPVG proportions. Mirrors Trailmix::run_mcmc's selection, except that
// RPVG's best combination may be ONE haplotype twice (an almost clean sample: the contaminant is below what RPVG resolves) or two
// near-identical haplotypes; the second source is then found later by discover_contaminant.
static void choose_sources(Context &C) {
    auto &d = *C.dta;
    C.source_paths.clear(); C.source_nodes.clear();

    struct Combo { double post = -1; vector<spidir::Node*> nodes; bool distinct = true; };
    vector<Combo> combos;
    for (auto &combo : d.hap_combos) {
        if (combo.size() < 4) continue;
        Combo c; bool bad = false;
        for (size_t i = 0; i + 2 < combo.size(); ++i) {
            AJV_CALL(C.tm, modifyPathNameInPlace, C.dta, combo[i], false);
            auto it = d.path_node_map.find(combo[i]);
            if (it == d.path_node_map.end()) { bad = true; break; }
            c.nodes.emplace_back(d.tree->nodes[it->second]);
        }
        if (bad || c.nodes.size() != 2) continue;
        c.distinct = c.nodes[0] != c.nodes[1];
        try { c.post = stod(combo.back()); } catch (...) { continue; }
        combos.push_back(c);
    }
    // candidate restrictions: a pair is usable if one of its two role assignments is allowed; a single haplotype if it is allowed in one role
    // (the second genome is then searched under the restriction by discover_contaminant)
    // If no combination is usable, the haplotype of the most probable combination that is allowed in a role (as the endogenous genome if
    // possible) is used alone, and the second genome is searched under the restriction.
    size_t n_excluded = 0;
    string restriction_reason;
    if (restricted(C)) {
        vector<Combo> keep;
        const Combo *top = nullptr;
        for (const Combo &c : combos) {
            if (!top || c.post > top->post) top = &c;
            const int a = c.nodes[0]->name, b = c.nodes[1]->name;
            const bool ok = c.distinct ? (roles_allowed(C, a, b) || roles_allowed(C, b, a)) : (endo_allowed(C, a) || cont_allowed(C, a));
            if (ok) keep.push_back(c); else ++n_excluded;
        }
        if (n_excluded) logmsg("candidate restriction: " + to_string(n_excluded) + " of " + to_string(combos.size()) + " RPVG haplotype combinations excluded (no allowed role assignment)");
        if (keep.empty() && top) {
            spidir::Node *h = nullptr;
            for (int pass = 0; pass < 2 && !h; ++pass)
                for (spidir::Node *x : top->nodes) if (!h && (pass == 0 ? endo_allowed(C, x->name) : cont_allowed(C, x->name))) h = x;
            if (h) {
                Combo c; c.post = top->post; c.nodes = {h, h}; c.distinct = false;
                keep.push_back(c);
                restriction_reason = "RPVG's most probable combination (" + d.originalPathNames[top->nodes[0]->longname] + " + " + d.originalPathNames[top->nodes[1]->longname]
                                     + ") has no role assignment allowed by the candidate restriction; " + d.originalPathNames[h->longname] + " is used alone";
            }
        }
        combos.swap(keep);
    }
    int ibest = -1, idist = -1;
    for (size_t i = 0; i < combos.size(); ++i) {
        if (ibest < 0 || combos[i].post > combos[ibest].post) ibest = (int) i;
        if (combos[i].distinct && (idist < 0 || combos[i].post > combos[idist].post)) idist = (int) i;
    }
    if (ibest < 0 && n_excluded) throw runtime_error("[ajvar] no haplotype of RPVG's combinations is allowed by the candidate restriction (--present-day-contaminant / --sample-species); inspect " + C.opt.out + "_rpvg_haplotypes.txt");
    if (ibest < 0) throw runtime_error("[ajvar] RPVG returned no haplotype combination (too few reads?); inspect " + C.opt.out + "_rpvg_haplotypes.txt");

    vector<spidir::Node*> pick;
    string reason;
    if (!combos[ibest].distinct) {
        // RPVG's most probable explanation is a single haplotype
        spidir::Node *H = combos[ibest].nodes[0];
        spidir::Node *O2 = H;
        if (idist >= 0) O2 = combos[idist].nodes[0] == H ? combos[idist].nodes[1] : combos[idist].nodes[0];
        pick = {H, O2};
        C.rpvg_posterior = combos[ibest].post;
        reason = "RPVG explains the reads with a single haplotype (posterior " + to_string(combos[ibest].post).substr(0, 5) + ")";
        if (!restriction_reason.empty()) reason = restriction_reason;
    } else {
        pick = combos[ibest].nodes;
        C.rpvg_posterior = combos[ibest].post;
        const double dist = tree_distance(pick[0], pick[1]);
        C.scan_tree_distance = dist;
        if (dist < MIN_SOURCE_DISTANCE) reason = "the two RPVG sources are nearly identical (tree distance " + to_string(dist).substr(0, 7) + ")";
    }
    for (auto *n : pick) { C.source_paths.emplace_back(n->longname); C.source_nodes.emplace_back(n->name); }
    C.scan_needed = !reason.empty();
    C.scan_reason = reason;

    vector<string> topass;
    for (auto *n : pick) topass.emplace_back(n->longname);
    if (pick[0] != pick[1]) {
        AJV_CALL(C.tm, get_seed_source_estimates, C.dta, topass);
        C.rpvg_props = d.seed;
        double sum = 0; for (double v : C.rpvg_props) sum += v;
        if (!(sum > 0) || C.rpvg_props.size() != 2) C.rpvg_props = {0.5, 0.5};
        else for (auto &v : C.rpvg_props) v /= sum;
    } else C.rpvg_props = {0.5, 0.5};

    // restrict the MCMC search space to the neighborhood (tree depth) of every RPVG-supported haplotype, like TrailMix
    MCMC mcmc;
    std::unordered_map<string, double> tpm;
    for (auto &p : d.tpms) tpm[p.first] = p.second;
    for (const auto &nm : d.path_names) {
        auto it = tpm.find(nm);
        if (it != tpm.end() && !std::isnan(it->second) && it->second > 1.0)
            mcmc.add_nodes_at_depth(d.tree->nodes[d.path_node_map[nm]], d.depth, C.dta);
    }
    ostringstream ss;
    ss << "initial sources: " << d.originalPathNames[C.source_paths[0]] << " (" << fixed << setprecision(3) << C.rpvg_props[0]
       << ") and " << d.originalPathNames[C.source_paths[1]] << " (" << C.rpvg_props[1] << "); combination posterior " << C.rpvg_posterior
       << "; MCMC search space " << d.in_pruned_set.size() << " tree nodes";
    if (!std::isnan(C.scan_tree_distance)) ss << "; tree distance between the sources " << setprecision(4) << C.scan_tree_distance;
    logmsg(ss.str());
    if (C.scan_needed) logmsg("contaminant search needed: " + C.scan_reason);
}

// ------------------------------------------------------------------------------------------------ damage
// Overall deamination profile measured on all mapped reads (endogenous + contaminant together).
static void estimate_overall_damage(Context &C) {
    auto T0 = Clock::now();
    auto &d = *C.dta;
    logmsg("estimating post-mortem damage from the alignments ...");
    EndCounts counts = count_end_substitutions(d.rpvg_gamfilename, d.graph, 40, 20, C.opt.min_len);
    C.damage = estimate_damage(counts, C.opt.library, 200, C.rng, C.opt.threads);
    write_damage_table(C.damage, C.opt.out + "_damage.tsv");
    write_prof_files(overall_profile(C.damage), C.opt.out + "_damage_overall_5p.prof", C.opt.out + "_damage_overall_3p.prof", 41);

    const auto &dm = C.damage;
    ostringstream ss;
    ss << fixed << setprecision(3) << "damage (all reads): library=" << dm.library << (dm.library_auto ? " (auto)" : "")
       << "  5' C>T excess at the terminal base " << dm.ct5.A << " [" << dm.ct5.A_lo << "," << dm.ct5.A_hi << "] decay " << setprecision(1) << dm.ct5.tau
       << " bp;  3' " << (dm.library == "single" ? "C>T " : "G>A ") << setprecision(3) << dm.three().A << " [" << dm.three().A_lo << "," << dm.three().A_hi << "]"
       << "  (" << counts.n_reads << " reads, " << setprecision(1) << secs(T0) << " s)";
    logmsg(ss.str());
    if (!dm.detected)
        logmsg("WARNING: no significant terminal deamination detected. Without damage the endogenous and contaminant sources can only be told "
               "apart by sequence differences and fragment length; the model choice and the endogenous consensus will be weakly supported.");
}

// ------------------------------------------------------------------------------------------------ MCMC models A / B
struct ChainTrace {
    vector<double> ll, pi_endo;          // post-burn-in, one entry per iteration
    vector<int> node_endo, node_cont;    // tree node of each source
    vector<float> bp_endo, bp_cont;      // position on the branch
    bool ok = false;
};

struct ModelRun {
    char label = 'A';
    int endo_source = 0;                 // index (0/1) of the source that is endogenous in this model
    double pi_start = 0.5;               // RPVG proportion of the endogenous source (used to scale the damage)
    Profile endo_profile;
    double implied_A5 = 0, implied_A3 = 0;
    vector<ChainTrace> chains;
    unsigned chains_ok = 0;
    double mean_ll = 0, var_ll = 0, dic = 0, rhat_ll = 0, rhat_pi = 0;
    double pi_mean = 0, pi_median = 0, pi_lo = 0, pi_hi = 0;
    double precompute_s = 0, mcmc_s = 0;
    size_t n_paths_precompute = 0;
    vector<double> pi_draws;             // posterior draws of the endogenous fraction (sorted): length-aware mixture posterior (see fit_mixture)
    vector<double> len_lp_e, len_lp_c;   // non-parametric fragment-length log densities of the two sources (see MixFit), empty = log-normal
    int mode_node_endo = -1, mode_node_cont = -1;   // most visited tree node of each source (kept chains)
    double bp_mode_endo = 0.5, bp_mode_cont = 0.5;  // mean branch position at those nodes
    // chain screening: a chain stuck in a worse mode (much lower logL than the best chain) must not contaminate the posterior
    vector<char> chain_kept;
    unsigned chains_kept = 0;
    double pi_mcmc_median = 0, pi_mcmc_lo = 0, pi_mcmc_hi = 0;      // the sampler's own endogenous fraction (no fragment-length term)
    // read-level mixture at the posterior placements
    vector<double> ll_endo, ll_cont;     // per read: log P(read | endogenous source), log P(read | contaminant source) (sampler's formulas)
    vector<int> read_len;
    double mix_loglik = -1e300;
    bool mix_len_used = false;
    double mu_e = 0, sd_e = 0, mu_c = 0, sd_c = 0;
    double mean_len_endo = 0, mean_len_cont = 0;
    double recon_logL = 0;               // sampler logL recomputed from the per-read terms (consistency check)
};

// k = 1 / k = 2 likelihood report (<out>_k_models.tsv, <out>_k1_placement.tsv and the k1_* / logL_k2_* summary keys): the single-genome hypothesis,
// the two-genome hypotheses built around the k = 1 genome (both roles) and ajvar's own pair (both roles), scored on the same reads and observations so
// that their log-likelihoods are comparable. Reporting only: nothing in it changes ajvar's estimates or decisions.
struct KHyp {
    string method, hyp;                    // pile | sampler;  see write_k_models for the hypotheses
    int k = 1;
    string endo, cont = "NA";
    double second_frac = 0, loglik = NAN;  // fraction_second_class: ML weight of the modern / contaminant class (NOT a contamination estimate); 0 for k = 1
    string boundary = "NA";                // pi_at_boundary: yes / no (the maximizing ancient fraction is the lowest / highest value searched); NA for k = 1
    int n_params = 3;
    size_t n_reads = 0;
    double n_obs = NAN;
    bool matches = false;                  // the hypothesis that corresponds to ajvar's final verdict (per method)
    // length-conditional rescoring (see lencond_fit): logL with the class weight a logistic function of the standardized log length, and its b = 0 value
    double lc_ll = NAN, lf_ll = NAN, lc_frac = NAN, lc_b = NAN;
    string lc_partner = "NA";              // k2_k1genome_* rows: the partner under the length-conditional model (none = g1 itself)
};
struct KReport {
    bool pile_ok = false;
    vector<KHyp> rows;
    int k1_node = -1;                      // best tree node of the k = 1 pile placement
    vector<pair<int, double>> k1_top;      // k = 1 placement: best tree nodes and their logL difference to the best
    size_t mask_cols = 0, ncols = 0, unstable_cols = 0, n_seq = 0;
    string k1_genome = "NA", pair_genomes = "NA", partner_cont = "NA", partner_anc = "NA";   // partner "none": g1 itself (the row equals k2_same_genome)
    double ll_k1 = NAN, ll_same = NAN, ll_a = NAN, ll_b = NAN, frac_a = NAN, frac_b = NAN;    // frac_*: fraction_second_class
    double ll_pair1 = NAN, ll_pair2 = NAN, frac_pair1 = NAN, frac_pair2 = NAN;
    vector<string> notes;                  // per-sample notes ('#' lines of <out>_k_models.tsv, also logged as WARNING)
    bool sampler_mode = false;             // MCMC mode: the sampler rows are written (the summary keys are NA when model K is absent)
    double s_k1 = NAN, s_A = NAN, s_B = NAN;
    string s_genomes_K = "NA", s_genomes_A = "NA", s_genomes_B = "NA";
    double s_K_seconds = NAN, s_A_seconds = NAN, s_B_seconds = NAN;
    // length-conditional values (lencond) of the pile rows, the slope of k2_same_genome, and the sampler k1 row
    double lc_k1 = NAN, lc_same = NAN, lc_a = NAN, lc_b = NAN, lc_pair1 = NAN, lc_pair2 = NAN, b_same = NAN, s_lc_k1 = NAN;
};

struct Outcome {
    ModelRun best, other;
    double delta_dic = 0, delta_loglik = 0, weight = 1.0;
    double source_distance = NAN;          // tree distance between the placed endogenous and contaminant sources
    bool scan_posterior = false;           // contamination taken from the contaminant search instead of the MCMC placements (see run_models)
    bool pile = false;                     // roles and fraction come from the pile-based mixture (see pile_role_test)
    bool detected = true;                  // contamination detectable: the two-genome model beats the best single genome by >= MIN_DETECTION_GAIN nats
    bool flat_pile = false;                // the pile has no usable column (no sampler to fall back on): the fraction posterior is the flat prior
    bool sampler_only = false;             // the pile has no usable column and the sampler's placements and fraction are reported instead (default mode)
    double pile_ll1 = NAN, pile_ll2 = NAN, pile_gain = NAN;
    size_t pile_reads = 0, pile_cols = 0, minor_reads = 0, minor_cols = 0, minor_windows = 0;
    string pile_g1, pile_g2;               // the two genomes compared (names), genome 1 = RPVG / model-A source 1
    vector<pair<int, double>> post_anc, post_mod;   // pile-based placement posteriors (tree node, mass), best first: endogenous / contaminant genome
    KReport kr;                            // k = 1 / k = 2 likelihood report (reporting only)
    // role check (role_damage_check): the roles are uncertain when the reported endogenous genome is the minority of the reads and the check does not
    // confirm it; the estimate is then reported as weak_evidence, with the estimate under the other role next to it
    string role_check = "not_tested";
    size_t rc_reads_anc = 0, rc_reads_mod = 0;
    long rc_ev_anc = 0, rc_hit_anc = 0, rc_ev_mod = 0, rc_hit_mod = 0;
    double rc_prob = NAN, rc_prob_ratio = NAN;
    bool role_uncertain = false;
    vector<double> other_draws;            // other role: posterior draws (sorted) of the ancient (= the reported contaminant) genome's fraction of the reads
    double other_len_e = 0, other_len_c = 0;
};

static void reset_damage(Damage &dm) {
    vector<probSubstition>().swap(dm.sub5p);
    vector<probSubstition>().swap(dm.sub3p);
    vector<diNucleotideProb>().swap(dm.sub5pDiNuc);
    vector<diNucleotideProb>().swap(dm.sub3pDiNuc);
    vector<vector<probSubstition>>().swap(dm.subDeam);
    vector<vector<diNucleotideProb>>().swap(dm.subDeamDiNuc);
}

// (Re)initialize the two Damage objects from the profile files <stem>_{endogenous,modern}_{5p,3p}.prof and run the read-level precompute.
// precompute_GAM walks EVERY graph path for every mapping of every read and builds three std::regex objects per path before it skips the paths
// outside the pruned search space: O(reads x paths) regex work (12852 paths here, >10 min). It only keeps paths that are in the pruned set or
// whose parent is, so hand it exactly those (plus one sentinel at index 0: the unordered_map lookup of an unknown path name yields index 0,
// which must never be a kept path).
static vector<AlignmentInfo*> *precompute_with_profiles(Context &C, const string &stem, const vector<bool> &ancient, size_t &n_paths) {
    auto &d = *C.dta;
    CerrToFile quiet(C.opt.out + "_engine.log");
    reset_damage(d.dmg); reset_damage(d.dmg_none);
    d.dmg.initDeamProbabilities(stem + "_endogenous_5p.prof", stem + "_endogenous_3p.prof");
    d.dmg_none.initDeamProbabilities(stem + "_modern_5p.prof", stem + "_modern_3p.prof");
    d.deam5pfreqE = stem + "_endogenous_5p.prof";
    d.deam3pfreqE = stem + "_endogenous_3p.prof";
    d.is_ancient_vec = ancient;

    vector<string> full_paths = d.path_names;
    // the full path list is restored on every exit, also when the precompute throws
    struct RestorePaths { vector<string> &ref; const vector<string> &full; ~RestorePaths() { ref = full; } } restore_paths{d.path_names, full_paths};
    {
        MCMC mc;
        std::unordered_set<string> kept;
        vector<string> reduced;
        for (const auto &nm : full_paths) {
            auto it = d.path_node_map.find(nm);
            if (it == d.path_node_map.end()) continue;
            auto *p = d.tree->nodes[it->second];
            const bool in_pruned = mc.is_in_pruned_set(p, C.dta);
            const bool in_pruned_parent = p->parent ? mc.is_in_pruned_set(p->parent, C.dta) : true;
            if (in_pruned || in_pruned_parent) { reduced.push_back(nm); kept.insert(nm); }
        }
        string sentinel;
        for (const auto &nm : full_paths) if (!kept.count(nm) && d.path_node_map.count(nm)) { sentinel = nm; break; }
        if (!sentinel.empty()) reduced.insert(reduced.begin(), sentinel);
        d.path_names = reduced;
        n_paths = reduced.size();
    }
    vector<AlignmentInfo*> *gam = precompute_GAM_trailmix(C.dta);
    return gam;
}

// The sampler only uses the RPVG seed proportions when they sum to exactly 1.0 in floating point.
static vector<double> exact_unit_pair(double p) {
    p = std::min(0.999, std::max(0.001, p));
    double q = 1.0 - p;
    for (int i = 0; i < 8 && p + q != 1.0; ++i) q = std::nextafter(q, p + q < 1.0 ? 2.0 : -1.0);
    return {p, q};
}

static double quantile_sorted(const vector<double> &v, double f) {
    if (v.empty()) return NAN;
    const double pos = f * (v.size() - 1);
    const size_t lo = (size_t) std::floor(pos), hi = (size_t) std::ceil(pos);
    return v[lo] + (v[hi] - v[lo]) * (pos - lo);
}

static void mean_var(const vector<double> &v, double &m, double &var) {
    m = 0; var = 0;
    if (v.empty()) return;
    for (double x : v) m += x;
    m /= v.size();
    for (double x : v) var += (x - m) * (x - m);
    var = v.size() > 1 ? var / (v.size() - 1) : 0.0;
}

// Gelman-Rubin potential scale reduction factor over chains
static double rhat(const vector<const vector<double>*> &chains) {
    const size_t m = chains.size();
    if (m < 2) return NAN;
    size_t n = SIZE_MAX;
    for (auto *c : chains) n = std::min(n, c->size());
    if (n < 4) return NAN;
    vector<double> mu(m), s2(m);
    for (size_t j = 0; j < m; ++j) {
        vector<double> t(chains[j]->end() - n, chains[j]->end());
        mean_var(t, mu[j], s2[j]);
    }
    double gm = 0, W = 0;
    for (size_t j = 0; j < m; ++j) { gm += mu[j]; W += s2[j]; }
    gm /= m; W /= m;
    double B = 0;
    for (size_t j = 0; j < m; ++j) B += (mu[j] - gm) * (mu[j] - gm);
    B = B * n / (m - 1);
    if (W <= 0) return B > 0 ? INFINITY : 1.0;
    return std::sqrt(((n - 1.0) / n * W + B / n) / W);
}

// nsrc = number of sources of the run (2 for models A / B, 1 for the one-source model K: then only the endogenous columns exist, node_cont = -1)
static bool read_trace(const string &path, ChainTrace &t, int endo_source, int nsrc = 2) {
    igzstream f;
    f.open(path.c_str(), std::ios::in);
    if (!f.good()) return false;
    string line;
    getline(f, line);                                         // header
    while (getline(f, line)) {
        vector<string> tok;
        { size_t s = 0; for (;;) { size_t e = line.find('\t', s); tok.push_back(line.substr(s, e == string::npos ? string::npos : e - s)); if (e == string::npos) break; s = e + 1; } }
        if (tok.size() < (size_t) (5 * nsrc)) continue;
        try {
            const double ll = stod(tok[2]);
            if (!(ll > -1e100)) continue;                     // proposals outside the pruned search space
            const int ce = endo_source, cc = 1 - endo_source;
            t.ll.push_back(ll);
            t.pi_endo.push_back(stod(tok[5 * ce + 3]));
            t.node_endo.push_back(stoi(tok[5 * ce + 1]));
            t.node_cont.push_back(nsrc >= 2 ? stoi(tok[5 * cc + 1]) : -1);
            t.bp_endo.push_back((float) stod(tok[5 * ce + 4]));
            t.bp_cont.push_back(nsrc >= 2 ? (float) stod(tok[5 * cc + 4]) : 0.0f);
        } catch (...) { continue; }
    }
    return !t.ll.empty();
}

static double lse2(double a, double b) {
    const double m = std::max(a, b);
    if (!std::isfinite(m)) return m;
    return m + std::log(std::exp(a - m) + std::exp(b - m));
}

// log P(read | one source) at a tree placement (node + position along the branch above it), evaluated with EXACTLY the formulas of
// MCMC::run_tree_proportion's two-source branch (child/parent branch mixture, per-read clamping), but without mixture weights.
// This makes it possible to (1) check that the sampler's logL is reproduced, and (2) combine the read likelihoods with a
// fragment-length term the sampler lacks, and (3) score any tree node as a candidate source. NaN: the read has no entry for the path.
static void source_loglik(Context &C, const vector<AlignmentInfo*> &gam, RunTreeProportionParams &params, int node_id, double bp, bool ancient, vector<double> &out) {
    auto &d = *C.dta;
    auto *nd = d.tree->nodes[node_id];
    const string nm = nd->longname;
    const string pnm = nd->parent ? nd->parent->longname : nd->longname;
    double t = nd->dist; if (t == 0.0) t = 1e-8;
    double b = bp; if (b >= 1.0) b = 0.999999;
    if (b <= 0.0) b = 1e-6;
    const double t1 = b * t, t2 = t - t1;
    const size_t n = gam.size();
    out.assign(n, NAN);
    const double lo = std::log(0.0000000001), hi = std::log(0.9999999999);
    // compact precompute (TMPrecompute.h): the two paths' slots and memberships, then per read the same sums as the sampler
    const tmpc::Model *TM = gam.empty() ? nullptr : gam[0]->tm.get();
    const int cs = TM ? TM->slot(nm) : -1, ps = TM ? TM->slot(pnm) : -1;
    const uint64_t *cb = (cs >= 0 && TM->keep[cs]) ? TM->membership(cs) : nullptr;
    const uint64_t *pb = (ps >= 0 && TM->keep[ps]) ? TM->membership(ps) : nullptr;
    #pragma omp parallel num_threads(d.n_threads)
    {
        MCMC mc;
        #pragma omp for schedule(dynamic, 8)
        for (long j = 0; j < (long) n; ++j) {
            const AlignmentInfo *read = gam[j];
            if (!MCMC::tmPresent(read, cs, nm) || !MCMC::tmPresent(read, ps, pnm)) continue;
            const tmpc::Read &R = TM->store->reads[read->tmRead];
            double rl = 0, rlp = 0;
            mc.tmPathAdd(rl, params, *TM, R, cb, t2, ancient);
            mc.tmPathAdd(rlp, params, *TM, R, pb, t1, ancient);
            rl = std::min(hi, std::max(lo, rl)); rlp = std::min(hi, std::max(lo, rlp));
            out[j] = lse2(std::log(b) + rl, std::log(1.0 - b) + rlp);
        }
    }
}

// per-read log-likelihoods of the two sources of a model at their posterior-modal placements
static void per_read_loglik(Context &C, const vector<AlignmentInfo*> &gam, RunTreeProportionParams &params, ModelRun &M) {
    source_loglik(C, gam, params, M.mode_node_endo, M.bp_mode_endo, true, M.ll_endo);
    source_loglik(C, gam, params, M.mode_node_cont, M.bp_mode_cont, false, M.ll_cont);
    M.read_len.assign(gam.size(), 0);
    for (size_t j = 0; j < gam.size(); ++j) M.read_len[j] = (int) gam[j]->seq.size();
}

#ifdef AJVAR_DEBUG_HOOKS
// Verification harness (AJVAR_DEBUG_SCORE_STATES, see debug_score.h): after a model's precompute, scores every state with the
// sampler's own likelihood and, per source, source_loglik with both damage flags. Output <AJVAR_DEBUG_SCORE_OUT or out>_model<L>.scores
static void debug_score_model(Context &C, const vector<AlignmentInfo*> &gam, RunTreeProportionParams &params, char label) {
    const char *po = std::getenv("AJVAR_DEBUG_SCORE_OUT");
    const string prefix = string(po ? po : C.opt.out.c_str()) + "_model" + string(1, label);
    vector<double> sl;
    dbg_score_states(C.dta, params, prefix, [&](size_t i, const DbgState &s, FILE *out) {
        for (size_t y = 0; y < s.node.size(); ++y)
            for (int anc = 1; anc >= 0; --anc) {
                source_loglik(C, gam, params, s.node[y], s.bp[y], anc == 1, sl);
                std::fprintf(out, "L %zu %zu %d", i, y, anc);
                for (double v : sl) std::fprintf(out, " %a", v);
                std::fprintf(out, "\n");
            }
    });
}
#endif // AJVAR_DEBUG_HOOKS

static double lognorm_lp(double x, double mu, double sd) {
    x = std::max(1.0, x);
    const double z = (std::log(x) - mu) / sd;
    return -0.5 * z * z - std::log(x * sd * 2.5066282746310002);
}

struct MixFit {
    double pi = 0.5, mu_e = 0, sd_e = 0.4, mu_c = 0, sd_c = 0.3, loglik = -1e300;
    bool length_used = false;            // the length term is part of the likelihood
    bool separated = false;              // ... and the two fragment-length distributions are distinguishable
    vector<double> resp;                 // posterior probability that each read is endogenous
    double mean_len_e = 0, mean_len_c = 0;
    // Non-parametric refinement of the two fragment-length densities (log density per length 0..LEN_TABLE-1; empty = log-normal): real
    // fragment-length distributions are skewed and truncated (the simulated contaminant's lower tail reaches 100 bp while a log-normal puts 1 % there),
    // and a read that sequence cannot place is assigned by its length alone.
    vector<double> lp_e, lp_c;
};
static const int LEN_TABLE = 3000;
static double flp(const MixFit &f, bool endo, int len) {
    if (!f.lp_e.empty()) return endo ? f.lp_e[std::min(LEN_TABLE - 1, std::max(0, len))] : f.lp_c[std::min(LEN_TABLE - 1, std::max(0, len))];
    return endo ? lognorm_lp(len, f.mu_e, f.sd_e) : lognorm_lp(len, f.mu_c, f.sd_c);
}

// Mixture of an endogenous and a contaminant source over reads:
//     P(read) = pi * exp(ll_e) * f_e(length) + (1 - pi) * exp(ll_c) * f_c(length),   f = log-normal fragment length
// ll_e / ll_c are the sampler's sequence + damage likelihoods. The sampler itself has no length term, so reads that are
// sequence-ambiguous between the two sources carry no information about pi there, while the (long) contaminant reads are mostly
// diagnostic: its proportion is biased towards the contaminant. Here the fragment lengths make those reads informative.
// The endogenous fragments must not be longer than the contaminant ones (ancient DNA is short); if the data do not separate
// the two length distributions the length term is dropped.
// lse2 with one exp: exp(max - max) = exp(0) = 1 exactly, so m + log(1 + exp(other - m)) is bit-identical to lse2 (same NaN / infinity results)
static inline double lse2x(double a, double b) {
    const double m = std::max(a, b);
    if (!std::isfinite(m)) return m;
    const double dlt = (m == a) ? b - m : a - m;
    return m + std::log(1.0 + std::exp(dlt));
}
// distinct read lengths among the reads idx (ascending) and one past the largest length
static void distinct_lengths(const vector<int> &len, const vector<size_t> &idx, vector<int> &dl, size_t &lmax) {
    lmax = 1;
    for (size_t j : idx) lmax = std::max(lmax, (size_t) std::max(0, len[j]) + 1);
    vector<char> seen(lmax, 0);
    for (size_t j : idx) seen[std::max(0, len[j])] = 1;
    dl.clear();
    for (size_t L = 0; L < lmax; ++L) if (seen[L]) dl.push_back((int) L);
}
static MixFit fit_mixture(const vector<double> &le, const vector<double> &lc, const vector<int> &len, bool use_length, int threads = 1) {
    vector<size_t> idx;
    for (size_t j = 0; j < le.size(); ++j) if (std::isfinite(le[j]) && std::isfinite(lc[j])) idx.push_back(j);
    MixFit best;
    best.resp.assign(le.size(), 0.5);
    if (idx.size() < 10) return best;
    const bool ul = use_length && idx.size() >= 30;
    // Per-length values (the same for every read of a length): log(max(1, len)), the log-normal densities of the current iteration, and the
    // whole term of a read without sequence evidence (le = lc = 0 exactly: log(pi) + 0 = log(pi)). Reads keep their order in every sum.
    vector<int> dl; size_t lmax = 0;
    distinct_lengths(len, idx, dl, lmax);
    vector<double> lxt(lmax, 0.0);
    for (int L : dl) lxt[L] = std::log(std::max(1, L));
    vector<char> zero(le.size(), 0);
    for (size_t j : idx) zero[j] = le[j] == 0.0 && lc[j] == 0.0;
    const double starts[3] = {0.2, 0.5, 0.8};
    MixFit fits[3];
    #pragma omp parallel for schedule(static, 1) num_threads(std::max(1, std::min(3, threads)))
    for (int si = 0; si < 3; ++si) {
        MixFit &f = fits[si];
        f.pi = starts[si]; f.length_used = ul;
        f.mu_e = std::log(55.0); f.sd_e = 0.35; f.mu_c = std::log(140.0); f.sd_c = 0.35;
        f.resp.assign(le.size(), 0.5);
        vector<double> lne(lmax, 0.0), lnc(lmax, 0.0), zm(lmax, 0.0), zr(lmax, 0.0);
        vector<int> zst(lmax, -1);
        double prev = -1e300;
        for (int it = 0; it < 300; ++it) {
            double ll = 0, sr = 0, sc = 0, me = 0, mc = 0;
            const double lpi = std::log(f.pi), lqi = std::log(1 - f.pi);
            if (ul) for (int L : dl) { lne[L] = lognorm_lp(L, f.mu_e, f.sd_e); lnc[L] = lognorm_lp(L, f.mu_c, f.sd_c); }
            for (size_t j : idx) {
                const int L = std::max(0, len[j]);
                double m, r;
                if (zero[j] && zst[L] == it) { m = zm[L]; r = zr[L]; }
                else {
                    double a = lpi + le[j], b = lqi + lc[j];
                    if (ul) { a += lne[L]; b += lnc[L]; }
                    m = lse2x(a, b);
                    r = std::exp(a - m);
                    if (zero[j]) { zm[L] = m; zr[L] = r; zst[L] = it; }
                }
                ll += m;
                f.resp[j] = r;
                sr += r; sc += 1 - r;
                const double lx = lxt[L];
                me += r * lx; mc += (1 - r) * lx;
            }
            f.loglik = ll;
            f.pi = std::min(0.9995, std::max(0.0005, sr / idx.size()));
            if (ul && sr > 5 && sc > 5) {
                me /= sr; mc /= sc;
                double ve = 0, vc = 0;
                for (size_t j : idx) { const double lx = lxt[std::max(0, len[j])]; ve += f.resp[j] * (lx - me) * (lx - me); vc += (1 - f.resp[j]) * (lx - mc) * (lx - mc); }
                f.mu_e = me; f.sd_e = std::max(0.1, std::sqrt(ve / sr));
                f.mu_c = mc; f.sd_c = std::max(0.1, std::sqrt(vc / sc));
                if (f.mu_c < f.mu_e) {                         // ancient fragments are not allowed to be the longer ones: pool the two
                    const double pm = (sr * me + sc * mc) / (sr + sc);
                    const double pv = (ve + vc) / (sr + sc);
                    f.mu_e = f.mu_c = pm; f.sd_e = f.sd_c = std::max(0.1, std::sqrt(pv));
                }
            }
            if (std::fabs(ll - prev) < 1e-7) break;
            prev = ll;
        }
    }
    for (int si = 0; si < 3; ++si) if (fits[si].loglik > best.loglik) best = std::move(fits[si]);
    // does the data tell the two fragment-length distributions apart? (otherwise the length term is only a nuisance)
    best.separated = ul && (best.mu_c - best.mu_e > 0.12);
    if (best.separated) {
        // histogram EM (3-bp bins, smoothed, with the log-normal fit as a pseudo-count prior); the log-likelihood used to compare the two role
        // assignments stays the parametric one, which carries the "ancient fragments are the shorter ones" constraint
        const int W = 3, NB = 140;
        auto binof = [&](int L) { return std::min(NB - 1, std::max(0, L / W)); };
        vector<double> ge(NB), gc(NB);
        double zg = 0, zc = 0;
        for (int b = 0; b < NB; ++b) {
            const double ctr = std::max(1.0, b * W + 1.0);
            ge[b] = std::exp(lognorm_lp(ctr, best.mu_e, best.sd_e)) + 1e-9; zg += ge[b];
            gc[b] = std::exp(lognorm_lp(ctr, best.mu_c, best.sd_c)) + 1e-9; zc += gc[b];
        }
        for (int b = 0; b < NB; ++b) { ge[b] /= zg; gc[b] /= zc; }
        const double alpha = 20.0;
        vector<double> resp = best.resp, fe(NB), fc(NB), fe2(NB), fc2(NB);
        double pi = best.pi, prev = -1e300;
        for (int it = 0; it < 200; ++it) {
            vector<double> ne(NB, 0.0), nc(NB, 0.0); double Ne = 0, Nc = 0;
            for (size_t j : idx) { const int b = binof(len[j]); ne[b] += resp[j]; nc[b] += 1 - resp[j]; Ne += resp[j]; Nc += 1 - resp[j]; }
            for (int b = 0; b < NB; ++b) { fe[b] = (ne[b] + alpha * ge[b]) / (Ne + alpha); fc[b] = (nc[b] + alpha * gc[b]) / (Nc + alpha); }
            for (int b = 0; b < NB; ++b) {
                const int l = std::max(0, b - 1), r = std::min(NB - 1, b + 1);
                fe2[b] = 0.25 * fe[l] + 0.5 * fe[b] + 0.25 * fe[r] + 1e-12; fc2[b] = 0.25 * fc[l] + 0.5 * fc[b] + 0.25 * fc[r] + 1e-12;
            }
            double ll = 0, sr = 0;
            const double lpi = std::log(pi), lqi = std::log(1 - pi);
            double lfe[NB], lfc[NB], zm[NB], zr[NB];
            char zs[NB];
            for (int b = 0; b < NB; ++b) { lfe[b] = std::log(fe2[b]); lfc[b] = std::log(fc2[b]); zs[b] = 0; }
            for (size_t j : idx) {
                const int b = binof(len[j]);
                double m, r;
                if (zero[j] && zs[b]) { m = zm[b]; r = zr[b]; }               // le = lc = 0: the same terms for every read of the bin
                else {
                    const double a = lpi + le[j] + lfe[b], c = lqi + lc[j] + lfc[b];
                    m = lse2x(a, c);
                    r = std::exp(a - m);
                    if (zero[j]) { zm[b] = m; zr[b] = r; zs[b] = 1; }
                }
                ll += m; resp[j] = r; sr += resp[j];
            }
            pi = std::min(0.9995, std::max(0.0005, sr / idx.size()));
            if (std::fabs(ll - prev) < 1e-6) break;
            prev = ll;
        }
        double me = 0, mc = 0, ce = 0, cc = 0;
        for (size_t j : idx) { me += resp[j] * len[j]; ce += resp[j]; mc += (1 - resp[j]) * len[j]; cc += 1 - resp[j]; }
        if (ce > 0 && cc > 0 && me / ce < mc / cc) {            // sanity: the endogenous fragments stay the shorter ones
            best.pi = pi; best.resp = resp;
            best.lp_e.assign(LEN_TABLE, 0.0); best.lp_c.assign(LEN_TABLE, 0.0);
            for (int L = 0; L < LEN_TABLE; ++L) { best.lp_e[L] = std::log(fe2[binof(L)] / W); best.lp_c[L] = std::log(fc2[binof(L)] / W); }
        }
    }
    double sw = 0, se = 0, sc2 = 0, ce = 0;
    for (size_t j : idx) { se += best.resp[j] * len[j]; ce += best.resp[j]; sc2 += (1 - best.resp[j]) * len[j]; sw += 1 - best.resp[j]; }
    best.mean_len_e = ce > 0 ? se / ce : 0; best.mean_len_c = sw > 0 ? sc2 / sw : 0;
    return best;
}

// Posterior of the endogenous fraction on a grid (flat prior) with the length distributions fixed at their fitted values.
static vector<double> mixture_posterior_draws(const vector<double> &le, const vector<double> &lc, const vector<int> &len, const MixFit &f, size_t ndraw, int threads = 1) {
    const int G = 2000;
    vector<double> lp(G, 0.0);
    // per read: a, b (sequence + length terms); reads without sequence evidence (le = lc = 0) have a, b that depend only on the length (or on nothing)
    vector<size_t> use;
    vector<double> A, B;
    vector<int> key;                                                   // >= 0: read without sequence evidence, its length class; -1: informative
    for (size_t j = 0; j < le.size(); ++j) {
        if (!std::isfinite(le[j]) || !std::isfinite(lc[j])) continue;
        double a = le[j], b = lc[j];
        if (f.length_used) { a += flp(f, true, len[j]); b += flp(f, false, len[j]); }
        use.push_back(j); A.push_back(a); B.push_back(b);
        key.push_back(le[j] == 0.0 && lc[j] == 0.0 ? (f.length_used ? std::max(0, len[j]) : 0) : -1);
    }
    int nkey = 1;
    for (int k : key) nkey = std::max(nkey, k + 1);
    // one grid point per iteration, the reads in their order (the same per-grid-point summation order as read-outer / grid-inner)
    #pragma omp parallel num_threads(std::max(1, threads))
    {
        vector<double> zv(nkey);
        vector<int> zs(nkey, -1);
        #pragma omp for schedule(dynamic, 16)
        for (int g = 0; g < G; ++g) {
            const double p = (g + 0.5) / G;
            const double l1 = std::log(p), l2 = std::log(1 - p);
            double acc = 0.0;
            for (size_t i = 0; i < use.size(); ++i) {
                const int k = key[i];
                double t;
                if (k >= 0 && zs[k] == g) t = zv[k];
                else { t = lse2x(l1 + A[i], l2 + B[i]); if (k >= 0) { zv[k] = t; zs[k] = g; } }
                acc += t;
            }
            lp[g] = acc;
        }
    }
    const double mx = *std::max_element(lp.begin(), lp.end());
    vector<double> cdf(G);
    double s = 0;
    for (int g = 0; g < G; ++g) { s += std::exp(lp[g] - mx); cdf[g] = s; }
    vector<double> draws(ndraw);
    for (size_t k = 0; k < ndraw; ++k) {
        const double u = (k + 0.5) / ndraw * s;
        const int g = (int) (std::lower_bound(cdf.begin(), cdf.end(), u) - cdf.begin());
        draws[k] = (std::min(G - 1, g) + 0.5) / G;
    }
    return draws;
}

// ------------------------------------------------------------------------------------------------ pileup
static Pileup &ensure_pileup(Context &C) {
    if (C.pileup) return *C.pileup;
    using namespace std;
    auto &d = *C.dta;
    auto T0 = Clock::now();
    vector<size_t> pc(d.nodepaths.size());
    for (size_t i = 0; i < pc.size(); ++i) pc[i] = d.nodepaths[i].size();
    ColumnFrame frame = build_column_frame(d.graph, "H2a2a1", pc, d.path_names.size());
    size_t gappy = 0; for (auto g : frame.col_gappy) gappy += g;
    {
        ostringstream ss;
        ss << "alignment frame from path " << frame.reference_name << ": " << frame.ncols << " columns (" << gappy << " alignment-only)";
        ss << "; " << frame.n_alt_nodes << " alternative-allele nodes projected through bubbles";
        if (frame.n_unplaced) ss << "; WARNING " << frame.n_unplaced << " nodes lie on no path (reads on them are skipped)";
        logmsg(ss.str());
    }
    C.pileup.reset(new Pileup(build_pileup(d.rpvg_gamfilename, d.graph, frame, C.opt.min_len, 0)));
    const Pileup &pu = *C.pileup;
#ifdef AJVAR_DEBUG_HOOKS
    if (getenv("AJVAR_DEBUG_TYPES")) cerr << "[ajvar-debug] " << pu.tkey.size() << " observation types for " << pu.n_obs << " observations\n";   // development aid
#endif
    {
        uint64_t covcols = 0; for (auto &c : pu.cols) if (!c.empty()) ++covcols;
        ostringstream ss;
        ss << "pileup: " << pu.n_reads_used << " reads, " << pu.n_obs << " aligned bases, " << covcols << "/" << frame.ncols << " columns covered, mean depth "
           << fixed << setprecision(1) << (double) pu.n_obs / max<int>(1, frame.ncols) << " (" << secs(T0) << " s)";
        logmsg(ss.str());
    }
    return *C.pileup;
}

// ------------------------------------------------------------------------------------------------ contaminant discovery
// profile log-likelihood of the fraction pi of source 1 for per-read terms (le, lc), over the reads that have both
static double mix_ll_at(const vector<double> &le, const vector<double> &lc, double pi) {
    const double a = std::log(pi), b = std::log(1.0 - pi);
    const double c0 = lse2x(a, b);                                     // a read with le = lc = 0: lse2(a + 0, b + 0)
    double s = 0;
    for (size_t j = 0; j < le.size(); ++j) if (std::isfinite(le[j]) && std::isfinite(lc[j])) s += (le[j] == 0.0 && lc[j] == 0.0) ? c0 : lse2x(a + le[j], b + lc[j]);
    return s;
}

// maximize over pi (the log-likelihood is concave in pi: golden section)
static double best_pi(const vector<double> &le, const vector<double> &lc, double &ll) {
    double lo = 1e-4, hi = 1.0 - 1e-4;
    const double g = 0.6180339887498949;
    double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo);
    double f1 = mix_ll_at(le, lc, x1), f2 = mix_ll_at(le, lc, x2);
    for (int it = 0; it < 45; ++it) {
        if (f1 < f2) { lo = x1; x1 = x2; f1 = f2; x2 = lo + g * (hi - lo); f2 = mix_ll_at(le, lc, x2); }
        else { hi = x2; x2 = x1; f2 = f1; x1 = hi - g * (hi - lo); f1 = mix_ll_at(le, lc, x1); }
    }
    const double pi = 0.5 * (lo + hi);
    ll = mix_ll_at(le, lc, pi);
    return pi;
}

static void ensure_node_sequences(Context &C) {
    if (!C.node_seq.empty()) return;
    Pileup &pu = ensure_pileup(C);
    auto &d = *C.dta;
    auto T0 = Clock::now();
    const size_t nn = C.tree->nodes.size();
    C.node_seq.assign(nn, string());
    C.node_has_seq.assign(nn, 0);
    C.node_gapcols.assign(nn, {});
    #pragma omp parallel for schedule(dynamic, 16) num_threads(C.opt.threads)
    for (long i = 0; i < (long) nn; ++i) {
        const string nm = node_label_of(C, (int) i);
        if (!d.graph.has_path(nm)) continue;
        // one traversal: '-' marks the columns the path skips (graph sequences never contain '-'); they are N in node_seq
        string s = path_column_sequence(d.graph, pu.frame, nm, '-');
        for (int x = 0; x < (int) s.size(); ++x) if (s[x] == '-') { C.node_gapcols[i].push_back(x); s[x] = 'N'; }
        C.node_seq[i] = std::move(s);
        C.node_has_seq[i] = 1;
    }
    size_t have = 0; for (char c : C.node_has_seq) have += c;
    logmsg("column sequences of " + to_string(have) + " tree nodes (" + to_string((int) secs(T0)) + " s)");
}

// RPVG's best two-haplotype combination was one haplotype twice or two near-identical ones, i.e. the contaminant is below what its
// haplotype search resolves. Find it explicitly, Schmutzi-style, at the columns where two haplotypes differ: the endogenous genome e is the
// pile's own majority sequence (RPVG's haplotype where the pile is unclear); every clade representative c of the tree (and RPVG's second
// haplotype) is scored as the contaminant by the read-level likelihood of the observations at the columns where c differs from e, with explicit
// deamination (damage + interior baseline) and base-error models, maximized over the mixture fraction, for both role assignments. The winner
// becomes source 2 of the two MCMC models. If even the best candidate does not improve the single-genome explanation clearly, the sample is
// reported as having no detectable contamination (see run_models). This does not use the sampler's likelihood, whose tolerance for mismatches
// grows with the branch length of the node a source sits on (a tip with a tiny branch is punished for every deaminated base) and which
// therefore lets a long-branch node soak up heavily damaged reads as a "contaminant".
static void discover_contaminant(Context &C) {
    auto &d = *C.dta;
    const Options &o = C.opt;
    auto T0 = Clock::now();
    Pileup &pu = ensure_pileup(C);
    const ColumnFrame &frame = pu.frame;
    const int hs = (C.rpvg_props.size() == 2 && C.rpvg_props[1] > C.rpvg_props[0]) ? 1 : 0;
    const bool spread = o.candidate_search != "exhaustive";
    if (spread && o.rpvg_k1) run_rpvg_k1(C);
    int Hnode = (spread && C.k1_node >= 0) ? C.k1_node : C.source_nodes[hs];           // spread: the RPVG k=1 haplotype is the anchor
    if (!endo_allowed(C, Hnode) && !cont_allowed(C, Hnode)) {                            // candidate restriction: an anchor allowed in neither role
        const int alt = (endo_allowed(C, C.source_nodes[hs]) || cont_allowed(C, C.source_nodes[hs])) ? C.source_nodes[hs] : C.source_nodes[1 - hs];
        logmsg("candidate restriction: the anchor " + node_label_of(C, Hnode) + " is allowed in neither role; RPVG's haplotype " + node_label_of(C, alt) + " is the anchor instead");
        Hnode = alt;
    }
    ensure_node_sequences(C);
    vector<int> cand;                                               // every tree node (haplotype or reconstructed ancestor) with a path
    for (size_t n = 0; n < C.node_seq.size(); ++n) if (C.node_has_seq[n] && (int) n != Hnode) cand.push_back((int) n);
    C.scan_panel_size = cand.size();
    logmsg("searching for the contaminant among " + to_string(cand.size()) + " tree nodes (" + C.scan_reason + ") ...");

    const string hseq = C.node_seq[Hnode];
    const string eseq = majority_sequence(pu, hseq, 3, 0.7);
    size_t ediff = 0; for (int x = 0; x < frame.ncols; ++x) if (eseq[x] != hseq[x] && eseq[x] != 'N' && hseq[x] != 'N') ++ediff;
    const bool single_hap = C.scan_reason.rfind("RPVG explains", 0) == 0 || C.source_nodes[0] == C.source_nodes[1];   // (the second: one haplotype kept by the candidate restriction)
    const double pi_e0 = spread ? 0.9 : (single_hap ? 0.95 : std::min(0.95, std::max(0.5, C.rpvg_props[hs])));   // spread: the anchor holds 90 % of the reads (contamination 10 % / 90 %)
    ReplicateModel M;
    M.pileup = &pu; M.damage = &C.damage; M.kappa = o.modern_damage;
    vector<int> len(pu.reads.size());
    for (size_t j = 0; j < len.size(); ++j) len[j] = pu.reads[j].length;

    struct Hit { int node = -1; int role = 1; double pi = 1, delta = -1e300; size_t n_diag_reads = 0, n_diag_cols = 0; };
    vector<Hit> hits(spread ? 0 : 2 * cand.size());
    if (!spread) {
    #pragma omp parallel for schedule(dynamic, 16) num_threads(o.threads)
    for (long ci = 0; ci < (long) cand.size(); ++ci) {
        const int c = cand[ci];
        if (!roles_allowed(C, Hnode, c) && !roles_allowed(C, c, Hnode)) continue;   // candidate restriction: c is allowed in neither role
        const string &cseq = C.node_seq[c];
        size_t ncols_diag = 0;
        for (char dflag : diagnostic_columns(eseq, cseq)) ncols_diag += dflag;
        if (ncols_diag < MIN_DIAG_COLUMNS) continue;           // closer than that, the difference is indistinguishable from private variation of the endogenous genome
        vector<double> le1, lc1, le2, lc2;
        diagnostic_read_loglik_both(M, pi_e0, -1, eseq, cseq, le1, lc1, le2, lc2);   // role 1: e endogenous (ancient), c modern; role 2: e modern, c endogenous (ancient)
        double null1 = 0, null2 = 0; size_t n_inf = 0;
        for (size_t j = 0; j < le1.size(); ++j) { null1 += le1[j]; null2 += le2[j]; if (le1[j] != 0.0 || lc1[j] != 0.0) ++n_inf; }
        const double null_ll = std::max(null1, null2);                           // best single-genome explanation
        for (int role = 1; role <= 2; ++role) {
            if (role == 1 ? !roles_allowed(C, Hnode, c) : !roles_allowed(C, c, Hnode)) continue;   // candidate restriction (the hit stays empty)
            const vector<double> &le = role == 1 ? le1 : le2, &lc = role == 1 ? lc1 : lc2;
            double ll; const double pi = best_pi(le, lc, ll);
            Hit &h = hits[2 * ci + role - 1];
            h.node = c; h.role = role; h.pi = pi; h.delta = ll - null_ll; h.n_diag_reads = n_inf; h.n_diag_cols = ncols_diag;
        }
    }
    }
    if (spread) {
        // Candidate leaves. Role 1: the pile's genome e (anchor) is endogenous and the contaminant is one of N evenly spaced NON-ARCHAIC leaves; role 2: e is the
        // contaminant and the endogenous genome is one of N evenly spaced leaves (archaic ones allowed). A candidate must differ from e at >= MIN_DIAG_COLUMNS columns
        // (not the same haplogroup). "Evenly spaced": farthest-point sampling on the tree distance from a random start in a random pool of 400 leaves.
        // Archaic leaves = everything below the common ancestor of the archaic genomes of the graph (Chagyrskaya 8, the Denisova genomes ...); none if the graph has none of them.
        // (the archaic clade of setup_restrictions: the MRCA of the archaic anchor genomes, or --archaic-clade)
        vector<char> archaic(C.node_seq.size(), 0);
        size_t n_arch = 0;
        for (size_t n = 0; n < C.archaic.size() && n < archaic.size(); ++n) if (C.archaic[n]) { archaic[n] = 1; ++n_arch; }
        vector<int> leaves1, leaves2;
        {
            vector<char> okc(cand.size(), 0);
            #pragma omp parallel for schedule(dynamic, 64) num_threads(o.threads)
            for (long ci = 0; ci < (long) cand.size(); ++ci) {
                if (!d.tree->nodes[cand[ci]]->isLeaf()) continue;
                size_t nc = 0;
                for (char f : diagnostic_columns(eseq, C.node_seq[cand[ci]])) nc += f;
                okc[ci] = nc >= MIN_DIAG_COLUMNS;
            }
            for (size_t ci = 0; ci < cand.size(); ++ci) if (okc[ci]) {
                if (roles_allowed(C, cand[ci], Hnode)) leaves2.push_back(cand[ci]);                          // candidate restriction (no-op without one)
                if (!archaic[cand[ci]] && roles_allowed(C, Hnode, cand[ci])) leaves1.push_back(cand[ci]);
            }
        }
        auto fps = [&](vector<int> pool) {
            std::shuffle(pool.begin(), pool.end(), C.rng);
            if (pool.size() > 400) pool.resize(400);
            vector<int> pick;
            if (pool.empty()) return pick;
            pick.push_back(pool[0]);
            vector<double> dmin(pool.size(), 1e300);
            while (pick.size() < o.spread_leaves && pick.size() < pool.size()) {
                size_t jb = 0; double vb = -1;
                for (size_t i = 0; i < pool.size(); ++i) {
                    const double dd = tree_distance(d.tree->nodes[pool[i]], d.tree->nodes[pick.back()]);
                    if (std::isfinite(dd) && dd < dmin[i]) dmin[i] = dd;
                    if (dmin[i] < 1e299 && dmin[i] > vb) { vb = dmin[i]; jb = i; }
                }
                if (vb <= 0) break;
                pick.push_back(pool[jb]);
            }
            return pick;
        };
        const vector<int> sel1 = fps(leaves1), sel2 = fps(leaves2);
        std::set<int> s1(sel1.begin(), sel1.end()), s2(sel2.begin(), sel2.end());
        std::set<int> uni(s1); uni.insert(s2.begin(), s2.end());
        const vector<int> uv(uni.begin(), uni.end());
        logmsg("spread search: " + to_string(sel1.size()) + " evenly spaced non-archaic leaves (contaminant role, pool " + to_string(leaves1.size()) + ") and " + to_string(sel2.size()) +
               " leaves (endogenous role, pool " + to_string(leaves2.size()) + "; " + to_string(n_arch) + " archaic nodes excluded from the contaminant role), anchor " + node_label_of(C, Hnode) +
               (C.k1_node >= 0 && Hnode == C.k1_node ? " (RPVG k=1)" : " (RPVG k=2 pair)"));
        const double lp = std::log(pi_e0), lq = std::log(1.0 - pi_e0);
        vector<Hit> tmp(2 * uv.size());
        #pragma omp parallel for schedule(dynamic, 2) num_threads(o.threads)
        for (long ui = 0; ui < (long) uv.size(); ++ui) {
            const int c = uv[ui];
            const string &cseq = C.node_seq[c];
            size_t ncols_diag = 0;
            for (char dflag : diagnostic_columns(eseq, cseq)) ncols_diag += dflag;
            vector<double> le1, lc1, le2, lc2;
            diagnostic_read_loglik_both(M, pi_e0, -1, eseq, cseq, le1, lc1, le2, lc2);
            double null1 = 0, null2 = 0; size_t n_inf = 0;
            for (size_t j = 0; j < le1.size(); ++j) { null1 += le1[j]; null2 += le2[j]; if (le1[j] != 0.0 || lc1[j] != 0.0) ++n_inf; }
            const double null_ll = std::max(null1, null2);
            for (int role = 1; role <= 2; ++role) {
                if (role == 1 ? !s1.count(c) : !s2.count(c)) continue;
                const vector<double> &le = role == 1 ? le1 : le2, &lc = role == 1 ? lc1 : lc2;
                double ll_fixed = 0;                                             // likelihood at the initial fraction (the anchor holds pi_e0 of the reads), as specified
                for (size_t j = 0; j < le.size(); ++j) ll_fixed += lse2x(lp + le[j], lq + lc[j]);
                double llb; const double pi = best_pi(le, lc, llb);              // only for the reported fraction
                Hit &h = tmp[2 * ui + role - 1];
                h.node = c; h.role = role; h.pi = pi; h.delta = ll_fixed - null_ll; h.n_diag_reads = n_inf; h.n_diag_cols = ncols_diag;
            }
        }
        hits = tmp;
    }
    hits.erase(std::remove_if(hits.begin(), hits.end(), [](const Hit &h) { return h.node < 0; }), hits.end());
    Hit best;
    for (const Hit &h : hits) if (h.delta > best.delta) best = h;
    vector<double> best_le, best_lc;
    if (best.node >= 0) {                                                       // the per-read terms of the winner
        vector<double> le1, lc1, le2, lc2;
        if (best.role == 1) diagnostic_read_loglik(M, pi_e0, -1, eseq, C.node_seq[best.node], true, best_le, best_lc);
        else diagnostic_read_loglik(M, pi_e0, -1, eseq, C.node_seq[best.node], false, best_le, best_lc);
    }
    if (best.node < 0) throw runtime_error(string("[ajvar] contaminant search: no candidate differs from the endogenous genome at covered columns")
                                           + (restricted(C) ? " among the nodes allowed by the candidate restriction" : ""));

    std::sort(hits.begin(), hits.end(), [](const Hit &x, const Hit &y) { return x.delta > y.delta; });
    {
        ofstream f(o.out + "_scan.tsv");
        f << "# endogenous genome: majority sequence of the pile (" << ediff << " columns differ from RPVG's haplotype " << node_label_of(C, Hnode) << "), read-level likelihood at the columns where the candidate differs\n";
        f << "rank\tcandidate\ttree_distance_to_RPVG_haplotype\tdifferent_columns\treads_at_those_columns\trole_of_endogenous_genome\tfraction_of_endogenous_genome\tdelta_logL_vs_single_genome\n";
        for (size_t i = 0; i < std::min<size_t>(25, hits.size()); ++i)
            f << i + 1 << '\t' << node_label_of(C, hits[i].node) << '\t' << tree_distance(d.tree->nodes[Hnode], d.tree->nodes[hits[i].node]) << '\t' << hits[i].n_diag_cols << '\t'
              << hits[i].n_diag_reads << '\t' << (hits[i].role == 1 ? "endogenous" : "contaminant") << '\t' << hits[i].pi << '\t' << hits[i].delta << '\n';
    }

    if (const char *dbg = getenv("AJVAR_DEBUG_SCAN_ALL")) {      // development aid (output only): every scored candidate + the tree (once), for offline experiments
        std::filesystem::create_directories(dbg);
        const string tp = string(dbg) + "/tree_nodes.tsv";
        if (!std::filesystem::exists(tp)) {
            const string tmp = tp + "." + to_string(getpid());
            ofstream tf(tmp);
            tf << "node\tparent\tbranch_length\tis_leaf\tlabel\n";
            for (size_t n = 0; n < C.node_seq.size(); ++n) {
                spidir::Node *nd = d.tree->nodes[n];
                tf << n << '\t' << (nd->parent ? nd->parent->name : -1) << '\t' << nd->dist << '\t' << (nd->isLeaf() ? 1 : 0) << '\t' << node_label_of(C, (int) n) << '\n';
            }
            tf.close();
            std::filesystem::rename(tmp, tp);
        }
        ofstream af(o.out + "_scan_all.tsv");
        af << "# e_node " << Hnode << " pi_e0 " << pi_e0 << " (fraction_of_e = fraction of the pile's own genome e; role 1: e endogenous, role 2: e contaminant)\n";
        af << "node\trole\tfraction_of_e\tdelta_logL\tdiff_columns\treads_at_columns\n";
        for (const Hit &h : hits) af << h.node << '\t' << h.role << '\t' << h.pi << '\t' << h.delta << '\t' << h.n_diag_cols << '\t' << h.n_diag_reads << '\n';
    }

    C.scan_delta_ll = best.delta;
    C.scan_detected = best.delta >= MIN_DETECTION_GAIN;
    C.scan_candidate = node_label_of(C, best.node);
    C.scan_pi_first = best.pi;
    MixFit nolen;                                                  // no length term in the scan
    C.scan_pi_first_draws = mixture_posterior_draws(best_le, best_lc, len, nolen, 4000, o.threads);
    // source 1 = RPVG's haplotype, source 2 = the winner; the fractions are those of the preferred role
    C.source_nodes = {Hnode, best.node};
    C.source_paths = {d.tree->nodes[Hnode]->longname, d.tree->nodes[best.node]->longname};
    if (spread) C.rpvg_props = {pi_e0, 1.0 - pi_e0};                           // spread: the anchor (source 1) starts with 90 % of the reads in both roles
    else if (C.scan_detected) { const double p = std::min(0.98, std::max(0.02, best.pi)); C.rpvg_props = {p, 1.0 - p}; }
    else C.rpvg_props = {0.98, 0.02};
    if (spread) {                                                               // the scenarios scored by the selection: best leaf of each role
        const Hit *bh[3] = {nullptr, nullptr, nullptr};
        for (const Hit &h : hits) if (!bh[h.role] || h.delta > bh[h.role]->delta) bh[h.role] = &h;
        const double margin = (bh[1] && bh[2]) ? std::fabs(bh[1]->delta - bh[2]->delta) : NAN;
        for (int role = 1; role <= 2; ++role) if (bh[role]) {
            Context::Scenario sc;
            sc.stage = "spread selection (fixed initial fraction)";
            sc.scenario = role == 1 ? "anchor endogenous, leaf contaminant" : "anchor contaminant, leaf endogenous";
            const string anchor = node_label_of(C, Hnode), leaf = node_label_of(C, bh[role]->node);
            sc.endo = role == 1 ? anchor : leaf; sc.cont = role == 1 ? leaf : anchor;
            sc.start_contamination = role == 1 ? 1.0 - pi_e0 : pi_e0;
            sc.contamination = role == 1 ? 1.0 - bh[role]->pi : bh[role]->pi;
            sc.loglik = bh[role]->delta; sc.margin = margin; sc.chosen = bh[role]->node == best.node && role == best.role;
            C.scenarios.push_back(sc);
        }
    }

    d.in_pruned_set.clear();
    {
        MCMC mc;
        mc.add_nodes_at_depth(d.tree->nodes[Hnode], d.depth, C.dta);
        // the contaminant is only searched in a tight neighborhood of the winning clade representative: a ball of tree depth 10 in the
        // diverse modern part of the tree holds hundreds of nodes, and the precompute cost grows with the number of paths
        mc.add_nodes_at_depth(d.tree->nodes[best.node], std::min(d.depth, 5), C.dta);
    }
    C.scan_done = true;
    ostringstream ss;
    ss << fixed << setprecision(1) << "contaminant search done in " << secs(T0) << " s: best second genome " << C.scan_candidate << " (tree distance "
       << setprecision(4) << tree_distance(d.tree->nodes[Hnode], d.tree->nodes[best.node]) << ", " << best.n_diag_cols << " columns, " << best.n_diag_reads << " reads there) with the pile's genome as "
       << (best.role == 1 ? "endogenous" : "contaminant") << ", its fraction " << setprecision(3) << best.pi << ", logL gain " << setprecision(1) << best.delta
       << (C.scan_detected ? "  -> contaminant detected" : "  -> NO detectable contamination") << "; search space now " << d.in_pruned_set.size() << " tree nodes";
    logmsg(ss.str());
}

// single_node >= 0: the one-source model K (k = 1, label 'K'): that tree node is the only (ancient) source, pi_start_by_source = {1.0}; the
// caller sets the pruned search space around the node. It is only reported (<out>_k_models.tsv), nothing downstream uses it. A proposal outside
// the precomputed paths is rejected by the sampler's one-source branch like in its multi-source branch (MCMC::run_tree_proportion).
static ModelRun run_model(Context &C, char label, const vector<double> &pi_start_by_source, int single_node = -1) {
    auto &d = *C.dta;
    const Options &o = C.opt;
    const bool single = single_node >= 0;
    ModelRun M;
    M.label = label;
    M.endo_source = (label == 'A' || single) ? 0 : 1;
    M.pi_start = pi_start_by_source[M.endo_source];
    const string stem = o.out + "_model" + string(1, label);

    // 1. endogenous damage = overall / (pi_e + (1 - pi_e) kappa); the modern source gets kappa x that (low-grade damage)
    M.endo_profile = endogenous_profile(C.damage, M.pi_start, o.modern_damage);
    const Profile modern = scaled_profile(M.endo_profile, o.modern_damage);
    write_prof_files(M.endo_profile, stem + "_endogenous_5p.prof", stem + "_endogenous_3p.prof", 41);
    write_prof_files(modern, stem + "_modern_5p.prof", stem + "_modern_3p.prof", 41);
    M.implied_A5 = M.endo_profile.five[0];
    M.implied_A3 = M.endo_profile.three[0];

    // 2. (re)initialize the two Damage objects and precompute the read-level likelihoods under them
    auto Tpc = Clock::now();
    vector<AlignmentInfo*> *gam = precompute_with_profiles(C, stem, single ? vector<bool>{true} : (label == 'A' ? vector<bool>{true, false} : vector<bool>{false, true}), M.n_paths_precompute);
    M.precompute_s = secs(Tpc);
    // the precompute is freed on every path out of this function (also when no chain completes or a later step throws)
    struct GamGuard {
        vector<AlignmentInfo*> *g;
        void reset() { if (g) { for (auto *a : *g) delete a; delete g; g = nullptr; } }
        ~GamGuard() { reset(); }
    } gam_guard{gam};
    ostringstream ss;
    ss << "model " << label << ": " << (single ? "one source (k = 1) " : "source " + to_string(M.endo_source + 1) + " ")
       << "(" << (single ? node_label_of(C, single_node) : d.originalPathNames[C.source_paths[M.endo_source]])
       << ") endogenous, start fraction " << fixed << setprecision(3) << M.pi_start << "; implied terminal endogenous damage 5' "
       << M.implied_A5 << " 3' " << M.implied_A3 << "; precompute " << setprecision(1) << M.precompute_s << " s (" << gam->size() << " reads x " << M.n_paths_precompute << " paths)";
    logmsg(ss.str());

    // 3. chains: one single-threaded child per chain (a child must not open multi-thread OpenMP teams after the parent did)
    auto Tm = Clock::now();
    d.seed = single ? vector<double>{1.0} : exact_unit_pair(C.rpvg_props[0]);   // seed order is source 1, source 2 (model K: one source, proportion 1)
    RunTreeProportionParams params(d.tree);
    AJV_CALL(C.tm, initializeParams, params, C.dta);
    params.sources = single ? vector<int>{single_node} : C.source_nodes;
    params.align = gam;
    params.maxIter = o.iter; params.burn = o.burnin; params.chains = o.chains;
#ifdef AJVAR_DEBUG_HOOKS
    if (std::getenv("AJVAR_DEBUG_SCORE_STATES")) { CerrToFile quiet(o.out + "_engine.log"); debug_score_model(C, *gam, params, label); }
#endif
    // A state counts only if every source and its parent are in the search space; otherwise its logL is -max and the trace reader
    // drops it. If no tree node is in the search space together with its parent (or is the root), no state can ever count, so
    // every chain would run all iterations (each with the 100,000-step prune loop: 2-3 h) and then fail with the error below.
    // Fail now with the same error. (No reads: the sampler's logL is 0, not -max, so the chains are run as before.)
    if (d.depth != -1 && !gam->empty()) {
        auto in_space = [&](spidir::Node *p) { return d.in_pruned_set.find(p->longname) != d.in_pruned_set.end(); };
        bool possible = false;
        for (int i = 0; i < d.tree->nnodes && !possible; ++i) {
            spidir::Node *nd = d.tree->nodes[i];
            if (nd && in_space(nd) && (nd->parent == nullptr || in_space(nd->parent))) possible = true;
        }
        if (!possible)
            throw runtime_error("[ajvar] no MCMC chain completed for model " + string(1, label) + ": the MCMC search space (" + to_string(d.in_pruned_set.size())
                                + " tree nodes) has no node whose parent is also in it, so every state lies outside it (chains not run)");
    }
    vector<pid_t> pids;
    for (unsigned c = 0; c < o.chains; ++c) {
        pid_t pid = fork();
        if (pid < 0) throw runtime_error("[ajvar] fork failed for an MCMC chain");
        if (pid == 0) {
            freopen((o.out + "_engine.log").c_str(), "a", stderr);
            d.n_threads = 1;
            if (o.seed != 0) mcmc_chain_seed_override() = o.seed;   // --seed: deterministic chains (stream seed * 1000003 + chain index)
            MCMC mcmc;
            vector<MCMCiteration> hist;
            RunTreeProportionParams p2 = params;
            mcmc.run_tree_proportion(p2, hist, d.graph, d.nodepaths, stem + "_c" + to_string(c) + "_", C.dta, true, c);
            _exit(0);
        }
        pids.push_back(pid);
    }
    for (pid_t pid : pids) { int st = 0; waitpid(pid, &st, 0); }
    M.mcmc_s = secs(Tm);

    // 4. read the per-iteration traces
    M.chains.resize(o.chains);
    for (unsigned c = 0; c < o.chains; ++c) {
        const int nsrc = single ? 1 : 2;
        M.chains[c].ok = read_trace(stem + "_c" + to_string(c) + "_Result" + to_string(nsrc) + "_chain" + to_string(c) + ".mcmc.gz", M.chains[c], M.endo_source, nsrc);
        if (M.chains[c].ok) ++M.chains_ok;
    }
    if (M.chains_ok < 1) throw runtime_error("[ajvar] no MCMC chain completed for model " + string(1, label) + " (see " + o.out + "_engine.log)");

    // 5. chain screening. The sampler can leave a chain stuck in a worse mode (far lower logL for the whole run); pooling it would wreck
    // the posterior and the DIC. Keep the chains whose mean logL is within a few units of the best one.
    vector<double> chain_mean(o.chains, -1e300);
    double best_mean = -1e300;
    for (unsigned c = 0; c < o.chains; ++c) if (M.chains[c].ok) {
        double m, v; mean_var(M.chains[c].ll, m, v);
        chain_mean[c] = m; best_mean = std::max(best_mean, m);
    }
    M.chain_kept.assign(o.chains, 0);
    for (unsigned c = 0; c < o.chains; ++c) if (M.chains[c].ok && chain_mean[c] > best_mean - 25.0) { M.chain_kept[c] = 1; ++M.chains_kept; }
    for (unsigned c = 0; c < o.chains; ++c) if (M.chains[c].ok && !M.chain_kept[c])
        logmsg("  model " + string(1, label) + ": chain " + to_string(c + 1) + " is stuck in a worse mode (mean logL " + to_string((long) chain_mean[c]) + " vs best "
               + to_string((long) best_mean) + ") and is excluded");

    vector<double> all_ll, all_pi;
    vector<const vector<double>*> ll_ptr, pi_ptr;
    for (unsigned c = 0; c < o.chains; ++c) if (M.chain_kept[c]) {
        auto &t = M.chains[c];
        all_ll.insert(all_ll.end(), t.ll.begin(), t.ll.end());
        all_pi.insert(all_pi.end(), t.pi_endo.begin(), t.pi_endo.end());
        ll_ptr.push_back(&t.ll); pi_ptr.push_back(&t.pi_endo);
    }
    mean_var(all_ll, M.mean_ll, M.var_ll);
    // DIC with the variance-based effective number of parameters: D = -2 logL, pD = var(D)/2, DIC = mean(D) + pD
    M.dic = -2.0 * M.mean_ll + 0.5 * 4.0 * M.var_ll;
    M.rhat_ll = rhat(ll_ptr);
    M.rhat_pi = rhat(pi_ptr);
    sort(all_pi.begin(), all_pi.end());
    double v; mean_var(all_pi, M.pi_mean, v);
    M.pi_mcmc_median = quantile_sorted(all_pi, 0.5);
    M.pi_mcmc_lo = quantile_sorted(all_pi, 0.025);
    M.pi_mcmc_hi = quantile_sorted(all_pi, 0.975);
    {
        std::map<int, int> ce, cc;
        for (unsigned c = 0; c < o.chains; ++c) if (M.chain_kept[c]) { for (int n : M.chains[c].node_endo) ++ce[n]; for (int n : M.chains[c].node_cont) ++cc[n]; }
        int be = 0, bc = 0;
        for (auto &kv : ce) if (kv.second > be) { be = kv.second; M.mode_node_endo = kv.first; }
        for (auto &kv : cc) if (kv.second > bc) { bc = kv.second; M.mode_node_cont = kv.first; }
        double se = 0, sc = 0; size_t ne = 0, nc = 0;
        for (unsigned c = 0; c < o.chains; ++c) if (M.chain_kept[c]) {
            const auto &t = M.chains[c];
            for (size_t i = 0; i < t.ll.size(); ++i) {
                if (t.node_endo[i] == M.mode_node_endo) { se += t.bp_endo[i]; ++ne; }
                if (t.node_cont[i] == M.mode_node_cont) { sc += t.bp_cont[i]; ++nc; }
            }
        }
        M.bp_mode_endo = ne ? se / ne : 0.5; M.bp_mode_cont = nc ? sc / nc : 0.5;
    }

    // 6. read-level likelihoods at the posterior placements, then the length-aware mixture for the endogenous fraction
    if (single) {                                             // model K: the per-read terms of the one source only (no mixture to fit)
        {
            CerrToFile quiet(o.out + "_engine.log");
            source_loglik(C, *gam, params, M.mode_node_endo, M.bp_mode_endo, true, M.ll_endo);
        }
        M.read_len.assign(gam->size(), 0);
        for (size_t j = 0; j < gam->size(); ++j) M.read_len[j] = (int) (*gam)[j]->seq.size();
        double rec = 0;
        for (double v : M.ll_endo) if (std::isfinite(v)) rec += v;
        M.recon_logL = rec;
        gam_guard.reset();
        M.mix_loglik = NAN; M.pi_median = M.pi_lo = M.pi_hi = NAN;
        ostringstream s2;
        s2 << "model " << label << " done in " << fixed << setprecision(1) << M.mcmc_s << " s: chains kept " << M.chains_kept << "/" << M.chains_ok
           << "  sampler logL " << setprecision(1) << M.mean_ll << " (rebuilt " << M.recon_logL << ")  DIC " << M.dic << "  placement " << node_label_of(C, M.mode_node_endo)
           << "  Rhat(logL) " << setprecision(3) << M.rhat_ll;
        logmsg(s2.str());
        return M;
    }
    {
        CerrToFile quiet(o.out + "_engine.log");
        per_read_loglik(C, *gam, params, M);
    }
    {   // consistency check: the sampler's logL, rebuilt from the per-read terms at its own posterior state
        const double th_endo = M.pi_mcmc_median;
        double rec = 0;
        for (size_t j = 0; j < M.ll_endo.size(); ++j)
            if (std::isfinite(M.ll_endo[j]) && std::isfinite(M.ll_cont[j])) rec += lse2(std::log(th_endo) + M.ll_endo[j], std::log(1 - th_endo) + M.ll_cont[j]);
        M.recon_logL = rec;
    }
    gam_guard.reset();
    MixFit mf = fit_mixture(M.ll_endo, M.ll_cont, M.read_len, o.length_term);     // --no-length-term: sequence + damage only
    M.mix_loglik = mf.loglik;
    M.mix_len_used = mf.separated;
    M.mu_e = mf.mu_e; M.sd_e = mf.sd_e; M.mu_c = mf.mu_c; M.sd_c = mf.sd_c;
    M.mean_len_endo = mf.mean_len_e; M.mean_len_cont = mf.mean_len_c;
    M.pi_draws = mixture_posterior_draws(M.ll_endo, M.ll_cont, M.read_len, mf, 4000);
    M.pi_median = quantile_sorted(M.pi_draws, 0.5);
    M.pi_lo = quantile_sorted(M.pi_draws, 0.025);
    M.pi_hi = quantile_sorted(M.pi_draws, 0.975);

    ostringstream s2;
    s2 << "model " << label << " done in " << fixed << setprecision(1) << M.mcmc_s << " s: chains kept " << M.chains_kept << "/" << M.chains_ok
       << "  sampler logL " << setprecision(1) << M.mean_ll << " (rebuilt " << M.recon_logL << ")  DIC " << M.dic << "\n"
       << "[ajvar]   sampler endogenous fraction " << setprecision(3) << M.pi_mcmc_median << " [" << M.pi_mcmc_lo << "," << M.pi_mcmc_hi << "]; with fragment lengths "
       << M.pi_median << " [" << M.pi_lo << "," << M.pi_hi << "] (" << (M.mix_len_used ? "lengths " + to_string((int) std::exp(M.mu_e)) + " vs " + to_string((int) std::exp(M.mu_c)) + " bp" : "lengths not separable")
       << "); mixture logL " << setprecision(1) << M.mix_loglik << "  Rhat(logL) " << setprecision(3) << M.rhat_ll << " Rhat(fraction) " << M.rhat_pi;
    logmsg(s2.str());
    return M;
}

// ------------------------------------------------------------------------------------------------ pile-based placement on the whole tree
// Placement of one genome of a two-genome mixture on the whole tree, given the other genome's sequence and the ancient genome's fraction pi.
// Every tree node n is scored as the unknown genome by the read-level log-likelihood ratio of the mixture
//     sum_j log[ pi P(read_j | ancient) + (1 - pi) P(read_j | modern) ]   against   "the known genome alone"
// over the columns where n and the known genome differ (all other columns cancel). Flat prior over nodes. unknown_is_ancient: n is the
// ancient genome (the known one is modern) or the other way round. Returns the posterior mass of the nodes, best first.
static vector<pair<int, double>> placement_posterior(Context &C, const string &known_seq, double pi, bool unknown_is_ancient, size_t keep) {
    ensure_node_sequences(C);
    Pileup &pu = ensure_pileup(C);
    ReplicateModel M;
    M.pileup = &pu; M.damage = &C.damage; M.kappa = C.opt.modern_damage;
    const size_t nn = C.node_seq.size();
    vector<double> score(nn, -1e300);
    const double lp = std::log(pi), lq = std::log(1.0 - pi);
    // the log emissions of every observation type at pi, shared by all nodes (the same values as the per-observation computation)
    const DiagLogTable DT = diagnostic_log_table(M, pi, -1, C.opt.threads);
    const double c0 = lse2x(lp, lq);                                   // a read without an observation at the differing columns (le = lc = 0): lse2(lp + 0, lq + 0) - 0
    #pragma omp parallel num_threads(C.opt.threads)
    {
        // per-read term cache of this thread: the term is a function of (le_j, lc_j); for neighboring tree nodes most reads keep them (bit-identical reuse)
        const size_t nr = pu.reads.size();
        vector<uint64_t> ce(nr, 0), cc(nr, 0);
        vector<double> ct(nr, 0.0);
        vector<char> cv(nr, 0);
        vector<double> le(nr, 0.0), lc(nr, 0.0);                       // kept at 0 between nodes (only the touched reads are reset)
        vector<char> mark(nr, 0);
        vector<uint32_t> touched;
        #pragma omp for schedule(dynamic, 32)
        for (long i = 0; i < (long) nn; ++i) {
            if (!C.node_has_seq[i]) continue;
            if (unknown_is_ancient ? !endo_allowed(C, (int) i) : !cont_allowed(C, (int) i)) continue;    // candidate restriction: no mass (no-op without one)
            touched.clear();
            // role "ancient first": the first sequence is the ancient one
            if (unknown_is_ancient) diagnostic_read_loglik_add(M, DT, C.node_seq[i], known_seq, true, le, lc, mark, touched);   // le: node (ancient), lc: known (modern)
            else diagnostic_read_loglik_add(M, DT, known_seq, C.node_seq[i], true, le, lc, mark, touched);                      // le: known (ancient), lc: node (modern)
            double sc = 0;
            for (size_t j = 0; j < nr; ++j) {
                if (!mark[j]) { sc += c0; continue; }                     // le = lc = 0: the read has no observation at the differing columns
                if (!std::isfinite(le[j])) continue;
                if (le[j] == 0.0 && lc[j] == 0.0) { sc += c0; continue; }
                uint64_t be, bc; std::memcpy(&be, &le[j], sizeof be); std::memcpy(&bc, &lc[j], sizeof bc);
                if (!(cv[j] && ce[j] == be && cc[j] == bc)) { ct[j] = lse2x(lp + le[j], lq + lc[j]) - (unknown_is_ancient ? lc[j] : le[j]); ce[j] = be; cc[j] = bc; cv[j] = 1; }
                sc += ct[j];
            }
            for (uint32_t j : touched) { le[j] = 0.0; lc[j] = 0.0; mark[j] = 0; }
            score[i] = sc;
        }
    }
    double mx = -1e300; for (double v : score) mx = std::max(mx, v);
    vector<pair<double, int>> order;
    double z = 0;
    for (size_t i = 0; i < nn; ++i) if (score[i] > -1e299) { const double w = std::exp(score[i] - mx); z += w; if (w > 1e-12) order.push_back({w, (int) i}); }
    // identical sequences score identically (a haplotype and the internal node above it): real haplotypes (leaves) first, then by node id
    sort(order.begin(), order.end(), [&](const pair<double, int> &x, const pair<double, int> &y) {
        if (std::fabs(x.first - y.first) > 1e-9 * std::max(x.first, y.first)) return x.first > y.first;
        const bool lx = C.tree->nodes[x.second]->isLeaf(), ly = C.tree->nodes[y.second]->isLeaf();
        if (lx != ly) return lx;
        return x.second < y.second;
    });
    vector<pair<int, double>> out;
    for (size_t k = 0; k < order.size() && k < keep; ++k) out.push_back({order[k].second, order[k].first / z});
    return out;
}

// ------------------------------------------------------------------------------------------------ pile-based roles and fraction
// Which of two placed genomes is the ancient (endogenous) one, and what fraction of the reads it contributes, from the pile itself: the
// read-level mixture of the two genomes at the columns where they differ (Schmutzi's contamination model), with deamination (incl. the
// interior baseline) and base-error models and the fragment-length distributions (the endogenous fragments are the shorter ones), for
// both role assignments. Unlike the sampler's likelihood it has no branch-length tolerance and it counts only the columns that carry
// information about the mixture.
struct PileFit {
    bool ok = false;
    int role = 1;                          // 1: genome 1 is the ancient (endogenous) one, 2: genome 2
    double ll1 = -1e300, ll2 = -1e300;     // maximized read-level mixture log-likelihood for each role (incl. fragment lengths)
    double pi1 = NAN, pi2 = NAN;           // fraction of the ancient genome under role 1 / role 2
    double gain = -1e300;                  // sequence + damage log-likelihood gain of the two-genome model over the best single genome (no length term)
    MixFit fit;                            // chosen role, first source = ancient genome
    vector<double> draws;                  // posterior draws (sorted) of the ancient genome's fraction of the reads
    size_t n_reads = 0, n_cols = 0;
    vector<double> le, lc;                 // chosen role: per-read log-likelihood under the ancient / the modern genome (0: uninformative)
    vector<int> len;
    // How the minor genome's reads are supported: artifacts (misaligned stretches, private variants) concentrate on a few columns or one region,
    // a real second genome shows its alleles at many columns spread over the molecule.
    size_t minor_reads = 0, minor_cols = 0, minor_windows = 0;
    std::string seq1, seq2;                // the per-column sequences of genome 1 / genome 2 used by the final fit (after the majority correction round)
    MixFit fit_other;                      // the other role (the other genome ancient): its sequence + length fit and per-read terms, for the
    vector<double> le_other, lc_other;     //   alternative estimate reported when the roles are uncertain (see role_damage_check)
    bool excluded = false;                 // candidate restriction: neither role assignment of the pair is allowed (not tested)
    bool roles_forced = false;             // candidate restriction: only one role assignment is allowed, so the role is that one
};

// threads < 0: C.opt.threads. logbuf: the log line of the role test is appended there instead of written (several role tests in parallel keep their log order).
static PileFit pile_role_test(Context &C, int node1, int node2, int threads = -1, string *logbuf = nullptr) {
    PileFit R;
    const int T = std::max(1, threads < 0 ? (int) C.opt.threads : threads);
    auto &d = *C.dta;
    Pileup &pu = ensure_pileup(C);
    const string n1 = node_label_of(C, node1), n2 = node_label_of(C, node2);
    // candidate restriction (--present-day-contaminant / --sample-species): the allowed role assignments of the pair; both without one
    const bool ok1 = roles_allowed(C, node1, node2), ok2 = roles_allowed(C, node2, node1);
    if (!ok1 && !ok2) { R.excluded = true; return R; }
    R.roles_forced = !(ok1 && ok2);
    string s1 = path_column_sequence(d.graph, pu.frame, n1);
    string s2 = path_column_sequence(d.graph, pu.frame, n2);
    ReplicateModel M;
    M.pileup = &pu; M.damage = &C.damage; M.kappa = C.opt.modern_damage;
    vector<int> len(pu.reads.size());
    for (size_t j = 0; j < len.size(); ++j) len[j] = pu.reads[j].length;
    vector<double> le1, lc1, le2, lc2;
    MixFit f1, f2;
    // Two rounds. Round 0 uses the haplotype sequences as they are. The genome that makes up more than half of the reads then has its private
    // variants (relative to the nearest haplotype of the tree) corrected from the pile's majority sequence, and round 1 repeats the fit. The
    // correction must only be applied to the majority genome: in a pile dominated by the other genome the majority sequence is that genome's.
    for (int round = 0; round < 2; ++round) {
        R.n_cols = 0;
        for (char dflag : diagnostic_columns(s1, s2)) R.n_cols += dflag;
        if (R.n_cols == 0) return R;
        double p1 = 0.5, p2 = 0.5;                                // ancient fraction used to scale the endogenous damage profile
        for (int pass = 0; pass < 2; ++pass) {
            diagnostic_read_loglik(M, p1, -1, s1, s2, true, le1, lc1);        // role 1: genome 1 ancient
            diagnostic_read_loglik(M, p2, -1, s1, s2, false, le2, lc2);       // role 2: genome 2 ancient
            f1 = fit_mixture(le1, lc1, len, C.opt.length_term, T);     // --no-length-term: no fragment-length term (ablation)
            f2 = fit_mixture(lc2, le2, len, C.opt.length_term, T);
            p1 = std::min(0.95, std::max(0.05, f1.pi)); p2 = std::min(0.95, std::max(0.05, f2.pi));
        }
        if (round == 0) {
            const bool role1 = R.roles_forced ? ok1 : f1.loglik >= f2.loglik;
            const double frac1 = role1 ? f1.pi : 1.0 - f2.pi;                // fraction of reads of genome 1
            if (frac1 >= 0.5) s1 = majority_sequence(pu, s1, 3, 0.7); else s2 = majority_sequence(pu, s2, 3, 0.7);
        }
    }
    R.seq1 = s1; R.seq2 = s2;                                     // reported by the k = 1 / k = 2 likelihood table (run_models)
    double a1 = 0, a2 = 0, b1 = 0, b2 = 0;                        // single-genome log-likelihoods: g1 ancient, g1 modern, g2 ancient, g2 modern
    for (size_t j = 0; j < le1.size(); ++j) { if (le1[j] != 0.0 || lc1[j] != 0.0) ++R.n_reads; a1 += le1[j]; a2 += le2[j]; b1 += lc2[j]; b2 += lc1[j]; }
    if (R.n_reads < 20) return R;
    R.ll1 = f1.loglik; R.ll2 = f2.loglik;
    // Damage-aware role comparison (default; --no-role-damage restores the sequence + fragment-length comparison of v8). The endogenous damage rate is overall damage / (ancient fraction + (1 - ancient fraction) kappa), so every ancient fraction pi
    // has its own damage profile, and the likelihood of a role is a profile over pi (it has several local optima: a plain EM iteration can get stuck at an infeasible small fraction).
    // For every pi of a grid: each read's sequence log-likelihood at the differing columns (as before) + the likelihood of its terminal deamination events under the profile for
    // that pi + its fragment-length density (the length distributions of the fit are kept); summed over the reads. The role with the larger maximum is the ancient one. A fraction so
    // small that the observed overall damage would need more than 100 % damage on the ancient reads is penalized by the per-read damage terms (the physical constraint). Only the
    // role is decided here: the fraction, its posterior and the detection rule stay those of the sequence + length fit of the chosen role.
    struct DamageGrid { vector<double> L; double ll = -1e300, pi = 0.5; };
    static const vector<double> PGRID = {0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.15, 0.18, 0.22, 0.26, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70,
                                         0.75, 0.80, 0.85, 0.90, 0.93, 0.95, 0.97, 0.98, 0.99, 0.995};
    auto damage_grid = [&](const vector<double> &anc, const vector<double> &mod, const MixFit &f) -> DamageGrid {
        DamageGrid r;
        const size_t n = anc.size();
        r.L.assign(PGRID.size(), -1e300);
        vector<double> la(n, 0.0), lm(n, 0.0);
        if (f.length_used) for (size_t j = 0; j < n; ++j) { la[j] = flp(f, true, len[j]); lm[j] = flp(f, false, len[j]); }
        // the grid points are independent: in parallel, each summed over the reads in order; the maximum is then taken in grid order
        #pragma omp parallel num_threads(T)
        {
            vector<double> da, dm;
            #pragma omp for schedule(dynamic, 1)
            for (long g = 0; g < (long) PGRID.size(); ++g) {
                const double pi = PGRID[g], lp = std::log(pi), lq = std::log(1.0 - pi);
                damage_read_loglik(M, pi, -1, da, dm);
                double sum = 0;
                for (size_t j = 0; j < n; ++j) {
                    if (!std::isfinite(anc[j]) || !std::isfinite(mod[j])) continue;
                    sum += lse2x(lp + anc[j] + da[j] + la[j], lq + mod[j] + dm[j] + lm[j]);
                }
                r.L[g] = sum;
            }
        }
        for (size_t g = 0; g < PGRID.size(); ++g) if (r.L[g] > r.ll) { r.ll = r.L[g]; r.pi = PGRID[g]; }
        return r;
    };
    DamageGrid dg1, dg2;
    if (C.opt.role_damage) {
        dg1 = damage_grid(le1, lc1, f1);
        dg2 = damage_grid(lc2, le2, f2);
        ostringstream os;
        os << fixed << setprecision(1) << "role test with terminal damage (" << n1 << " + " << n2 << "): genome 1 ancient logL " << dg1.ll << " (ancient fraction " << setprecision(3) << dg1.pi << setprecision(1)
           << "), genome 2 ancient " << dg2.ll << " (" << setprecision(3) << dg2.pi << setprecision(1) << "); fits without the damage evidence: " << f1.loglik << " (" << setprecision(3) << f1.pi << setprecision(1) << ") vs "
           << f2.loglik << " (" << setprecision(3) << f2.pi << setprecision(1) << ")" << (((dg1.ll >= dg2.ll) != (f1.loglik >= f2.loglik)) ? " - the damage evidence reverses the roles" : "")
           << (R.roles_forced ? string(" - role fixed by the candidate restriction: genome ") + (ok1 ? "1" : "2") + " is ancient" : string());
        if (logbuf) *logbuf += os.str() + "\n"; else logmsg(os.str());
        R.ll1 = dg1.ll; R.ll2 = dg2.ll;
    }
    R.pi1 = f1.pi; R.pi2 = f2.pi;
    R.role = R.roles_forced ? (ok1 ? 1 : 2) : (R.ll1 >= R.ll2 ? 1 : 2);
    R.fit = R.role == 1 ? f1 : f2;
    const vector<double> &fe = R.role == 1 ? le1 : lc2, &fc = R.role == 1 ? lc1 : le2;
    double ll; best_pi(fe, fc, ll);
    R.gain = ll - std::max(std::max(a1, a2), std::max(b1, b2));
    R.le = fe; R.lc = fc; R.len = len;
    {
        // reads assigned to the minor genome (posterior > 0.5) and the differing columns at which they show that genome's allele (>= 2 reads per column)
        const bool minor_is_first = R.fit.pi < 0.5;
        // role 1: first = ancient = genome 1; role 2: first = ancient = genome 2. fit.pi is the ancient fraction.
        const string &gmin = minor_is_first ? (R.role == 1 ? s1 : s2) : (R.role == 1 ? s2 : s1);
        const string &gmaj = minor_is_first ? (R.role == 1 ? s2 : s1) : (R.role == 1 ? s1 : s2);
        const vector<char> diag = diagnostic_columns(s1, s2);
        vector<char> is_minor(pu.reads.size(), 0);
        for (size_t j = 0; j < is_minor.size() && j < R.fit.resp.size(); ++j) {
            const double pm = minor_is_first ? R.fit.resp[j] : 1.0 - R.fit.resp[j];
            if (pm > 0.5 && (fe[j] != 0.0 || fc[j] != 0.0)) { is_minor[j] = 1; ++R.minor_reads; }
        }
        std::set<int> windows;
        for (int x = 0; x < pu.frame.ncols; ++x) {
            if (!diag[x]) continue;
            int support = 0;
            for (const Obs &ob : pu.cols[x]) {
                if (ob.base == 4 || !is_minor[ob.read]) continue;
                const char b = "ACGT"[ob.rev ? 3 - ob.base : ob.base];
                if (b == gmin[x] && b != gmaj[x]) ++support;
            }
            if (support >= 1) { ++R.minor_cols; windows.insert(x / 1000); }
        }
        R.minor_windows = windows.size();
    }
    R.draws = mixture_posterior_draws(fe, fc, len, R.fit, 4000, T);
    std::sort(R.draws.begin(), R.draws.end());
    R.fit_other = R.role == 1 ? f2 : f1;
    R.le_other = R.role == 1 ? lc2 : le1; R.lc_other = R.role == 1 ? le2 : lc1;
    R.ok = true;
    return R;
}

// Role check (2026-12-12). When the second genome is small, "X ancient + Y modern" and "Y ancient + X modern" carry almost the same sequence information,
// and the role is decided by the damage term of pile_role_test, which gives each source ONE damage rate. Real libraries have overdispersed per-molecule
// damage, so splitting off a small, heavily damaged group and calling it "ancient" can fit better than the truth (36 of 195 Emp_mt_genomes samples
// reported >= 90 % contamination with an implausible endogenous genome; bench/results/v18_report/REPORT.md, addendum). This check uses only reads whose
// genome is known from their sequence: reads that carry alleles of only the ancient genome vs reads that carry alleles of only the modern genome at the
// columns where the two differ (an allele that damage could have produced from the other genome's base, T vs C or A vs G, is not counted), and compares
// their terminal deamination (5' C->T and 3' C->T (single-stranded) or G->A (double-stranded), first 3 positions of each end, template = the graph base).
// prob = P(deamination rate of the ancient genome's reads > that of the modern genome's reads), Beta(1, 1) priors. Alleles within 3 bases of a read end
// are not used to classify the read (they would overlap the deamination events counted). A verdict needs >= ROLE_CHECK_MIN_EVENTS events in each group
// and detected deamination in the library; otherwise the state is insufficient_data.
// Thresholds (2026-12-13, bench/results/v22_report): of the 36 Emp role swaps, 35 are not confirmed at prob >= 0.999 with >= 10 events (31 at the
// first rule, 0.95 with >= 30 events); the swaps DA162 / DA28 reach 0.995-0.997 because both groups are deaminated. prob alone is a significance test
// and approaches 1 with depth whenever the ancient group is even slightly more deaminated, so "confirmed" also needs an effect size:
// prob_ratio = P(rate_mod < ROLE_CHECK_RATIO * rate_anc) >= ROLE_CHECK_RATIO_PROB (real modern contamination in the ladder samples: ratio 0.02-0.12;
// the tested swaps: >= 0.21 except Loschbour 0.11). Same flags on the v22 data; DA162-like swaps stay unconfirmed at any depth.
static const long ROLE_CHECK_MIN_EVENTS = 10;
static const double ROLE_CHECK_PROB = 0.999, ROLE_CHECK_RATIO = 0.25, ROLE_CHECK_RATIO_PROB = 0.95;
struct RoleCheck {
    string state = "not_tested";            // confirmed (prob >= ROLE_CHECK_PROB) | contradicted (prob <= 1 - ROLE_CHECK_PROB) | inconclusive | insufficient_data | not_tested
    size_t reads_anc = 0, reads_mod = 0;    // reads with alleles of only the ancient / only the modern genome
    long ev_anc = 0, hit_anc = 0, ev_mod = 0, hit_mod = 0;
    double prob = NAN, prob_ratio = NAN;   // P(rate_anc > rate_mod), P(rate_mod < ROLE_CHECK_RATIO * rate_anc)
};
static RoleCheck role_damage_check(Context &C, const PileFit &pf) {
    RoleCheck K;
    if (!pf.ok) return K;
    Pileup &pu = ensure_pileup(C);
    const string &sa = pf.role == 1 ? pf.seq1 : pf.seq2, &sm = pf.role == 1 ? pf.seq2 : pf.seq1;
    const vector<char> diag = diagnostic_columns(pf.seq1, pf.seq2);
    vector<int> na(pu.reads.size(), 0), nm(pu.reads.size(), 0);
    auto confusable = [](char b, char other) { return (b == 'T' && other == 'C') || (b == 'A' && other == 'G'); };
    for (int x = 0; x < pu.frame.ncols && x < (int) diag.size(); ++x) {
        if (!diag[x]) continue;
        for (const Obs &ob : pu.cols[x]) {
            if (ob.base == 4 || ob.d5 < 3 || ob.d3 < 3) continue;             // terminal bases: counted as deamination events below
            const char b = "ACGT"[ob.rev ? 3 - ob.base : ob.base];            // column-forward base
            if (b == sa[x] && !confusable(b, sm[x])) ++na[ob.read];
            else if (b == sm[x] && !confusable(b, sa[x])) ++nm[ob.read];
        }
    }
    const bool single = C.damage.library == "single";
    const int DMAX = 3;
    for (size_t j = 0; j < pu.reads.size(); ++j) {
        const bool a = na[j] > 0 && nm[j] == 0, m = nm[j] > 0 && na[j] == 0;
        if (!a && !m) continue;
        const ReadInfo &r = pu.reads[j];
        long ev = 0, hit = 0;
        for (const auto &e : r.ev5c) if (e[0] < DMAX) { ++ev; hit += e[1] ? 1 : 0; }
        for (const auto &e : (single ? r.ev3c : r.ev3g)) if (e[0] < DMAX) { ++ev; hit += e[1] ? 1 : 0; }
        if (a) { ++K.reads_anc; K.ev_anc += ev; K.hit_anc += hit; } else { ++K.reads_mod; K.ev_mod += ev; K.hit_mod += hit; }
    }
    // P(rate_anc > rate_mod) with Beta(1 + hits, 1 + misses) posteriors, on a grid
    const int G = 4000;
    auto logpdf = [](double x, long k, long n) { return std::lgamma(n + 2.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0) + k * std::log(x) + (n - k) * std::log1p(-x); };
    double cdf_m = 0, p = 0, za = 0, zm = 0;
    vector<double> fa(G), fm(G);
    double ma = -1e300, mm = -1e300;
    for (int g = 0; g < G; ++g) { const double x = (g + 0.5) / G; fa[g] = logpdf(x, K.hit_anc, K.ev_anc); fm[g] = logpdf(x, K.hit_mod, K.ev_mod); ma = std::max(ma, fa[g]); mm = std::max(mm, fm[g]); }
    for (int g = 0; g < G; ++g) { fa[g] = std::exp(fa[g] - ma); fm[g] = std::exp(fm[g] - mm); za += fa[g]; zm += fm[g]; }
    vector<double> cum(G + 1, 0.0);                                         // cum[g] = P(rate_mod < g / G)
    for (int g = 0; g < G; ++g) { const double fmg = fm[g] / zm; p += fa[g] / za * (cdf_m + 0.5 * fmg); cdf_m += fmg; cum[g + 1] = cdf_m; }
    K.prob = p;
    double pr = 0;                                                          // P(rate_mod < ROLE_CHECK_RATIO * rate_anc)
    for (int g = 0; g < G; ++g) {
        const double y = ROLE_CHECK_RATIO * (g + 0.5);                      // in grid units
        const int k = std::min(G - 1, (int) y);
        pr += fa[g] / za * (cum[k] + (y - k) * (cum[k + 1] - cum[k]));
    }
    K.prob_ratio = pr;
    if (!C.damage.detected || K.ev_anc < ROLE_CHECK_MIN_EVENTS || K.ev_mod < ROLE_CHECK_MIN_EVENTS) K.state = "insufficient_data";
    else K.state = (p >= ROLE_CHECK_PROB && pr >= ROLE_CHECK_RATIO_PROB) ? "confirmed" : (p <= 1 - ROLE_CHECK_PROB ? "contradicted" : "inconclusive");
    return K;
}

// ------------------------------------------------------------------------------------------------ k = 1 / k = 2 likelihood report
// The user asked that ajvar evaluate k = 1 (one genome) and k = 2 (two genomes, both role assignments: ancient + contaminant and the other way
// round) and report the likelihood of every hypothesis. The pile role test cannot be used for that: it scores only the columns where the two genomes
// differ. Here every hypothesis is scored on the SAME reads and the SAME observations (full_mask), with the pile's emission model, so the
// log-likelihoods are directly comparable. The main k = 2 hypotheses are built around the k = 1 genome g1 (g1 ancient + the best contaminant partner,
// g1 contaminant + the best ancient partner, g1 in both roles), so k = 1 is nested in them. Reporting only.

// Two-source read mixture with the ancient fraction pi FIXED (it is also the fraction that scales the damage profiles of la / lm) and log-normal
// fragment lengths fitted by EM, the analog of fit_mixture with pi fixed (same constraint: the ancient fragments are not the longer ones, else the
// two length distributions are pooled):
//     logL(pi) = sum_j log[ pi exp(la_j + f_e(len_j)) + (1 - pi) exp(lm_j + f_c(len_j)) ]
// Two starts (fit_mixture's default lengths; both components at the single-source fit mu0 / sd0). Returns the largest log-likelihood evaluated.
struct FixedPiFit { double ll = -1e300, mu_e = 0, sd_e = 0.35, mu_c = 0, sd_c = 0.35; };
static FixedPiFit fit_fixed_pi(const vector<double> &la, const vector<double> &lm, const vector<int> &len, const vector<size_t> &idx, double pi, double mu0, double sd0, int threads = 1) {
    const double lp = std::log(pi), lq = std::log(1.0 - pi);
    const size_t n = idx.size();
    vector<double> lx(n);
    for (size_t i = 0; i < n; ++i) lx[i] = std::log(std::max(1, len[idx[i]]));
    const double starts[2][4] = {{std::log(55.0), 0.35, std::log(140.0), 0.35}, {mu0, sd0, mu0, sd0}};
    // The two starts are independent EM runs, each keeps its own first maximum; the overall best is the first maximum over start 1 followed by
    // start 2 (strict improvement), as in the serial order. Within an iteration the per-read terms are computed in parallel (map) and summed serially
    // in read order (the same sums).
    FixedPiFit sb[2];
    const int TT = n >= 4096 ? std::max(1, threads) : 1;
    vector<double> r(n), mv(n);
    for (int si = 0; si < 2; ++si) {
        const auto &st = starts[si];
        FixedPiFit &best = sb[si];
        double mue = st[0], sde = st[1], muc = st[2], sdc = st[3], prev = -1e300;
        for (int it = 0; it < 500; ++it) {
            double ll = 0, sr = 0, sc = 0, me = 0, mc = 0;
            // lognorm_lp(len, mu, sd) = -0.5 z^2 - log(len) - log(sd sqrt(2 pi)), z = (log(len) - mu) / sd, with log(len) precomputed
            const double ne = std::log(sde * 2.5066282746310002), nc = std::log(sdc * 2.5066282746310002), ie = 1.0 / sde, ic = 1.0 / sdc;
            #pragma omp parallel for schedule(static, 2048) num_threads(TT)
            for (long i = 0; i < (long) n; ++i) {
                const size_t j = idx[i];
                const double ze = (lx[i] - mue) * ie, zc = (lx[i] - muc) * ic;
                const double a = lp + la[j] - 0.5 * ze * ze - lx[i] - ne, b = lq + lm[j] - 0.5 * zc * zc - lx[i] - nc;
                // m = log(e^a + e^b) and r = e^(a - m) with one exp and one log1p
                const double hi = std::max(a, b);
                double m;
                if (!std::isfinite(hi)) { m = lse2(a, b); r[i] = std::exp(a - m); }
                else { const double t = std::exp(std::min(a, b) - hi); m = hi + std::log1p(t); r[i] = a >= b ? 1.0 / (1.0 + t) : t / (1.0 + t); }
                mv[i] = m;
            }
            for (size_t i = 0; i < n; ++i) {
                ll += mv[i];
                sr += r[i]; sc += 1 - r[i];
                me += r[i] * lx[i]; mc += (1 - r[i]) * lx[i];
            }
            if (ll > best.ll) { best.ll = ll; best.mu_e = mue; best.sd_e = sde; best.mu_c = muc; best.sd_c = sdc; }
            if (std::fabs(ll - prev) < 1e-7) break;
            prev = ll;
            // M step (a component with no weight keeps its parameters)
            me = sr > 1e-9 ? me / sr : mue; mc = sc > 1e-9 ? mc / sc : muc;
            double ve = 0, vc = 0;
            for (size_t i = 0; i < n; ++i) { ve += r[i] * (lx[i] - me) * (lx[i] - me); vc += (1 - r[i]) * (lx[i] - mc) * (lx[i] - mc); }
            const double nsde = sr > 1e-9 ? std::max(0.1, std::sqrt(ve / sr)) : sde, nsdc = sc > 1e-9 ? std::max(0.1, std::sqrt(vc / sc)) : sdc;
            mue = me; sde = nsde; muc = mc; sdc = nsdc;
            if (muc < mue) {                                       // ancient fragments are not allowed to be the longer ones: pool the two
                // variance of the pooled sample about the pooled mean = within-component sums + the between-component term
                const double pm = (sr * me + sc * mc) / (sr + sc);
                const double pv = (ve + vc + sr * (me - pm) * (me - pm) + sc * (mc - pm) * (mc - pm)) / (sr + sc);
                mue = muc = pm; sde = sdc = std::max(0.1, std::sqrt(pv));
            }
        }
    }
    FixedPiFit best = sb[0];
    if (sb[1].ll > best.ll) best = sb[1];
    return best;
}

// Maximization of a fixed-pi log-likelihood over the ancient fraction pi: the grid of pile_role_test plus 0.999, then Brent's method (parabolic
// interpolation with golden-section fallback, relative tolerance 1e-7 in pi) between the neighbors of the best grid point (K2_PI_LO / K2_PI_HI beyond
// the grid ends), started at the best grid point. The best value evaluated is returned. boundary: the maximum is at the lowest or highest value
// searched (the likelihood still increases towards pi -> 0 or pi -> 1 there).
struct K2Fit { double ll = -1e300, pi = NAN; bool boundary = false; FixedPiFit f; };
static const double K2_PI_LO = 0.001, K2_PI_HI = 0.9999;
static const vector<double> K2_GRID = {0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.15, 0.18, 0.22, 0.26, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65,
                                       0.70, 0.75, 0.80, 0.85, 0.90, 0.93, 0.95, 0.97, 0.98, 0.99, 0.995, 0.999};
template <class Eval> static K2Fit maximize_over_pi(Eval eval) {
    const vector<double> &GRID = K2_GRID;
    K2Fit R;
    auto ev = [&](double pi) {
        const FixedPiFit f = eval(pi);
        if (f.ll > R.ll) { R.ll = f.ll; R.pi = pi; R.f = f; }
        return f.ll;
    };
    size_t gb = 0; double vb = -1e300;
    for (size_t g = 0; g < GRID.size(); ++g) { const double v = ev(GRID[g]); if (v > vb) { vb = v; gb = g; } }
    // Brent's minimization of -logL on [a, b] (Numerical Recipes "brent"); x = best point so far, w = second best, v = previous w
    const double CG = 0.3819660112501051;
    double a = gb > 0 ? GRID[gb - 1] : K2_PI_LO, b = gb + 1 < GRID.size() ? GRID[gb + 1] : K2_PI_HI;
    double x = GRID[gb], w = x, v = x, fx = -vb, fw = fx, fv = fx, d = 0, e = 0;
    for (int it = 0; it < 100; ++it) {
        const double xm = 0.5 * (a + b), tol1 = 1e-7 * std::fabs(x) + 1e-10, tol2 = 2.0 * tol1;
        if (std::fabs(x - xm) <= tol2 - 0.5 * (b - a)) break;
        bool golden = true;
        if (std::fabs(e) > tol1) {                                   // try a parabolic step through x, w, v
            double r = (x - w) * (fx - fv), q = (x - v) * (fx - fw), p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0) p = -p;
            q = std::fabs(q);
            const double etemp = e;
            if (!(std::fabs(p) >= std::fabs(0.5 * q * etemp) || p <= q * (a - x) || p >= q * (b - x))) {
                e = d; d = p / q; golden = false;
                const double u = x + d;
                if (u - a < tol2 || b - u < tol2) d = xm - x >= 0 ? tol1 : -tol1;
            }
        }
        if (golden) { e = x >= xm ? a - x : b - x; d = CG * e; }
        const double u = std::fabs(d) >= tol1 ? x + d : x + (d >= 0 ? tol1 : -tol1);
        const double fu = -ev(u);
        if (fu <= fx) {
            if (u >= x) a = x; else b = x;
            v = w; fv = fw; w = x; fw = fx; x = u; fx = fu;
        } else {
            if (u < x) a = u; else b = u;
            if (fu <= fw || w == x) { v = w; fv = fw; w = u; fw = fu; }
            else if (fu <= fv || v == x || v == w) { v = u; fv = fu; }
        }
    }
    R.boundary = std::isfinite(R.pi) && (R.pi - K2_PI_LO < 1e-6 || K2_PI_HI - R.pi < 1e-6);
    return R;
}

// Per-read terms of the k = 2 fits. g1's per-read terms in both roles (full_read_loglik, ancient and modern profile at pi) are computed once per grid
// value of maximize_over_pi and shared by every fit of the report; any other genome s is scored as g1's terms + the change at the masked-in columns
// where s differs from g1 (only the observations there are re-evaluated). That is the same sum as full_read_loglik(s), up to floating-point
// summation order; a genome equal to g1 at every masked-in column gets g1's terms exactly.
struct KTermCache {
    const ReplicateModel *M = nullptr;
    const vector<char> *mask = nullptr;
    string g1;
    int threads = 1;
    std::map<double, std::pair<vector<double>, vector<double>>> grid;
    KAlleleCache kc;                                     // reduced emission keys of g1's observations (built on the first pass)
    double pass_s = 0, delta_s = 0, em_s = 0;            // time in g1 passes / in the per-genome changes / in the length EM (logged)
    size_t n_pass = 0, n_fits = 0;
    const std::pair<vector<double>, vector<double>> &g1_terms(double pi, std::pair<vector<double>, vector<double>> &scratch) {
        const bool on_grid = std::binary_search(K2_GRID.begin(), K2_GRID.end(), pi);
        if (on_grid) { auto it = grid.find(pi); if (it != grid.end()) return it->second; }
        const auto t0 = Clock::now();
        std::pair<vector<double>, vector<double>> &dst = on_grid ? grid[pi] : scratch;
        full_read_loglik_both(*M, pi, -1, g1, *mask, dst.first, dst.second, threads, &kc);     // = full_read_loglik(ancient) and (modern), one pass
        pass_s += secs(t0); ++n_pass;
        return dst;
    }
};
// masked-in columns where s differs from g1 (alleles as full_allele)
struct KDiff { vector<int32_t> cols; vector<uint8_t> as, ag; vector<char> rmask; };
static KDiff kdiff(const KTermCache &TC, const string &s) {
    KDiff D;
    const int ncols = (int) TC.mask->size();
    D.rmask.assign(ncols, 0);
    for (int x = 0; x < ncols; ++x) {
        if (!(*TC.mask)[x]) continue;
        const int a = full_allele(s[x]), g = full_allele(TC.g1[x]);
        if (a != g) { D.cols.push_back(x); D.as.push_back((uint8_t) a); D.ag.push_back((uint8_t) g); D.rmask[x] = 1; }
    }
    return D;
}
static void add_kdiff(const KTermCache &TC, const KDiff &D, double pi, bool ancient, vector<double> &l) {
    if (D.cols.empty()) return;
    const ObsAlleleTable T = observation_allele_loglik(*TC.M, pi, -1, ancient, D.rmask, TC.threads);
    const Pileup &PU = *TC.M->pileup;
    for (size_t c = 0; c < D.cols.size(); ++c) {
        size_t k = T.off[D.cols[c]];
        for (const Obs &o : PU.cols[D.cols[c]]) { l[o.read] += T.v[k * K_ALLELES + D.as[c]] - T.v[k * K_ALLELES + D.ag[c]]; ++k; }
    }
}

// k = 2 with g_anc ancient and g_mod modern: logL(pi) of fit_fixed_pi, the per-read terms recomputed for every pi (damage profiles rescaled for pi
// exactly as in damage_read_loglik: endogenous = overall / (pi + (1 - pi) kappa), modern = kappa x that), maximized over pi.
static K2Fit fit_k2(KTermCache &TC, const string &g_anc, const string &g_mod, const vector<int> &len, const vector<size_t> &idx, double mu0, double sd0) {
    const KDiff da = kdiff(TC, g_anc), dm = kdiff(TC, g_mod);
    std::pair<vector<double>, vector<double>> scratch;
    vector<double> la, lm;
    ++TC.n_fits;
    return maximize_over_pi([&](double pi) {
        const auto &G = TC.g1_terms(pi, scratch);
        const auto t0 = Clock::now();
        la = G.first; lm = G.second;
        add_kdiff(TC, da, pi, true, la);
        add_kdiff(TC, dm, pi, false, lm);
        const auto t1 = Clock::now();
        TC.delta_s += std::chrono::duration<double>(t1 - t0).count();
        const FixedPiFit f = fit_fixed_pi(la, lm, len, idx, pi, mu0, sd0, TC.threads);
        TC.em_s += secs(t1);
        return f;
    });
}

// best first; identical scores (identical sequences, e.g. a haplotype and the internal node above it): leaves first, then the lower node id
static vector<int> rank_nodes(Context &C, const vector<double> &score) {
    vector<int> order;
    for (size_t i = 0; i < score.size(); ++i) if (std::isfinite(score[i])) order.push_back((int) i);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (score[a] != score[b]) return score[a] > score[b];
        const bool la = C.tree->nodes[a]->isLeaf(), lb = C.tree->nodes[b]->isLeaf();
        if (la != lb) return la;
        return a < b;
    });
    return order;
}

// Inputs shared by the partner searches of the pile part of the report.
struct KPileData {
    const ReplicateModel *M = nullptr;
    vector<char> mask;
    string g1;                                         // the k = 1 genome (gap-aware, majority-corrected)
    vector<vector<pair<int32_t, uint8_t>>> diffs;      // per tree node: (masked-in column, node allele) where its allele differs from g1's
    vector<size_t> idx;                                // scored reads
    vector<int> len;
    double mu0 = 0, sd0 = 0.35;                        // k = 1 log-normal length fit
    int threads = 1;
    vector<char> excluded;                             // per tree node: not a partner candidate (g1's raw tree node and nodes with its masked-in sequence)
    KTermCache *TC = nullptr;
    const Pileup *PU = nullptr;
};

// Fast score of every tree node n as g1's partner at a working ancient fraction w with fixed fragment-length densities lf:
//     logL(n) = baseline_total + sum over the reads with an observation at a column where n differs from g1 of [read term with n - read term with g1]
// (baseline = the partner equal to g1), read term = log[ w exp(L_anc + f_e) + (1 - w) exp(L_mod + f_c) ]; the per-observation log emissions of every
// allele are precomputed once for each source at w. partner_is_modern: n is the contaminant (g1 ancient), else n is the ancient genome (g1 modern).
// fit_lengths: lf is first fitted (fit_fixed_pi at w) to the baseline mixture g1 + g1. Deterministic for any number of threads.
static vector<double> score_partners(Context &C, const KPileData &D, bool partner_is_modern, double w, FixedPiFit &lf, bool fit_lengths) {
    const ReplicateModel &M = *D.M;
    const Pileup &PU = *M.pileup;
    const int ncols = PU.frame.ncols, T = D.threads;
    const ObsAlleleTable TA = observation_allele_loglik(M, w, -1, true, D.mask, T), TM = observation_allele_loglik(M, w, -1, false, D.mask, T);
    const size_t nr = PU.reads.size();
    vector<int> ga(ncols, 4);
    for (int x = 0; x < ncols; ++x) ga[x] = full_allele(D.g1[x]);
    vector<double> LA(nr, NAN), LM(nr, NAN);
    for (size_t j : D.idx) { LA[j] = 0.0; LM[j] = 0.0; }
    for (int x = 0; x < ncols; ++x) {
        if (!D.mask[x]) continue;
        size_t k = TA.off[x];
        for (const Obs &o : PU.cols[x]) { LA[o.read] += TA.v[k * K_ALLELES + ga[x]]; LM[o.read] += TM.v[k * K_ALLELES + ga[x]]; ++k; }
    }
    if (fit_lengths) lf = fit_fixed_pi(LA, LM, D.len, D.idx, w, D.mu0, D.sd0, T);
    const double lw = std::log(w), lq = std::log(1.0 - w);
    vector<double> fa(nr, NAN), fb(nr, NAN), mix(nr, 0.0);
    double base = 0;
    for (size_t j : D.idx) {
        fa[j] = lw + LA[j] + lognorm_lp(D.len[j], lf.mu_e, lf.sd_e);
        fb[j] = lq + LM[j] + lognorm_lp(D.len[j], lf.mu_c, lf.sd_c);
        mix[j] = lse2x(fa[j], fb[j]);
        base += mix[j];
    }
    const ObsAlleleTable &TP = partner_is_modern ? TM : TA;
    const size_t nn = D.diffs.size();
    vector<double> score(nn, -INFINITY);
    #pragma omp parallel num_threads(std::max(1, T))
    {
        vector<double> delta(nr, 0.0);
        vector<char> mark(nr, 0);
        vector<uint32_t> touched;
        // Per-read term cache of this thread: a read's term is a function of its delta alone (fa, fb fixed here), and neighboring tree nodes
        // share most differing columns, so most reads have the delta they had for the previous node: reuse the term (bit-identical value).
        vector<uint64_t> cbits(nr, 0);
        vector<double> cterm(nr, 0.0);
        vector<char> cval(nr, 0);
        #pragma omp for schedule(dynamic, 64)
        for (long n = 0; n < (long) nn; ++n) {
            if (D.diffs[n].empty() || D.excluded[n]) continue; // no tree sequence, identical to g1 at every masked-in column, or g1's raw node
            touched.clear();
            for (const auto &cd : D.diffs[n]) {
                const int x = cd.first, an = cd.second, ag = ga[x];
                size_t k = TP.off[x];
                for (const Obs &o : PU.cols[x]) {
                    const uint32_t j = o.read;
                    if (!mark[j]) { mark[j] = 1; touched.push_back(j); }
                    delta[j] += TP.v[k * K_ALLELES + an] - TP.v[k * K_ALLELES + ag];
                    ++k;
                }
            }
            double s = base;
            for (uint32_t j : touched) {
                const double dj = delta[j];
                uint64_t bits; std::memcpy(&bits, &dj, sizeof bits);
                double t;
                if (cval[j] && cbits[j] == bits) t = cterm[j];
                else {
                    t = partner_is_modern ? lse2x(fa[j], fb[j] + dj) : lse2x(fa[j] + dj, fb[j]);
                    cval[j] = 1; cbits[j] = bits; cterm[j] = t;
                }
                s += t - mix[j];
                delta[j] = 0.0; mark[j] = 0;
            }
            score[n] = s;
        }
    }
    return score;
}

// Best partner of g1 over the whole tree. Candidates: g1 itself (its fit is the same-genome control `same`) and every tree node whose masked-in
// sequence differs from g1, except g1's raw tree node and the nodes sequence-identical to it. Two rounds of [score every node at the working fraction
// w, fit the best K_TOP distinct sequences fully (fit_k2; one node per tie class of identical masked-in sequences, the first in rank_nodes order)];
// round 1 w = w1 with the lengths of the baseline mixture g1 + g1 at w1, round 2 w = the fitted fraction of round 1's best candidate with its fitted
// lengths. The best fit of both rounds is kept; if the partner then holds >= 50 % of the reads it gets the k-model majority correction and is refitted
// (the rule used for ajvar's pair). If g1 wins, or the partner's logL is within 1e-4 of `same`, the result is "none" (fit = same), so the returned
// logL is >= that of the same-genome control by construction.
static const size_t K_TOP = 3;
static const double K_NONE_TOL = 1e-4;
struct PartnerFit { int node = -1; bool none = true, corrected = false; K2Fit fit; double ll_raw = NAN; double w1 = NAN, w2 = NAN; size_t n_candidates = 0, n_fitted = 0; string seq; };
template <class KSeq>
static PartnerFit best_partner(Context &C, const KPileData &D, bool partner_is_modern, double w1, KSeq kseq, const K2Fit &same) {
    PartnerFit P;
    P.fit = same;
    std::map<int, K2Fit> fitted;
    for (size_t n = 0; n < D.diffs.size(); ++n) if (!D.diffs[n].empty() && !D.excluded[n]) ++P.n_candidates;
    auto fit_of = [&](const string &s) { return partner_is_modern ? fit_k2(*D.TC, D.g1, s, D.len, D.idx, D.mu0, D.sd0) : fit_k2(*D.TC, s, D.g1, D.len, D.idx, D.mu0, D.sd0); };
    if (P.n_candidates > 0) {
        double w = w1;
        FixedPiFit lf;
        for (int round = 0; round < 2; ++round) {
            const vector<double> score = score_partners(C, D, partner_is_modern, w, lf, round == 0);
            const vector<int> order = rank_nodes(C, score);
            vector<int> chosen;                                     // one node per distinct masked-in sequence
            for (size_t r = 0; r < order.size() && chosen.size() < K_TOP; ++r) {
                const int n = order[r];
                bool dup = false;
                for (int c : chosen) if (D.diffs[c] == D.diffs[n]) { dup = true; break; }
                if (!dup) chosen.push_back(n);
            }
            for (int n : chosen) {
                if (fitted.count(n)) continue;
                const K2Fit f = fit_of(kseq(n));
                fitted[n] = f;
                if (f.ll > P.fit.ll) { P.node = n; P.fit = f; P.seq = kseq(n); }
            }
            if (round == 0) {
                P.w1 = w;
                if (!std::isfinite(P.fit.pi)) break;
                w = P.fit.pi; lf = P.fit.f; P.w2 = w;
            }
        }
    }
    P.n_fitted = fitted.size();
    if (P.node >= 0) {
        P.ll_raw = P.fit.ll;
        const double share = partner_is_modern ? 1.0 - P.fit.pi : P.fit.pi;   // fraction of the reads in the partner's class
        if (share >= 0.5) {
            const string raw = kseq(P.node), cor = kmodel_majority_sequence(*D.PU, raw, 3, 0.7);
            if (cor != raw) { P.fit = fit_of(cor); P.corrected = true; ++P.n_fitted; P.seq = cor; }
        }
        P.none = !(P.fit.ll >= same.ll + K_NONE_TOL);
    }
    if (P.none) P.fit = same;
    return P;
}

// ---- length-conditional rescoring of the k-model hypotheses ("lencond")
// The k2 rows above give each class its own log-normal length density, so a second class can gain from the SHAPE of the length distribution alone
// (real length distributions are not log-normal). Here length enters every hypothesis the same way: the empirical length pmf g of the scored reads
// (constant sum_j log g(len_j), the same in every row, so it cancels in every difference), and the class weight depends on length:
//     logL_lencond(pi, b) = sum_j log[ w_j exp(L_anc_j(pi)) + (1 - w_j) exp(L_mod_j(pi)) ] + sum_j log g(len_j),
//     w_j = sigmoid(a + b z_j), z_j = standardized log length (mean 0, sd 1 over the scored reads), mean_j w_j = pi (a is the unique root),
// maximized over b in [-LC_B_MAX, LC_B_MAX] (grid, then Brent) for every pi, and over pi with maximize_over_pi. b = 0 gives w_j = pi ("lenfree").
// The per-read terms L_anc / L_mod are exactly those of the rows above at the same pi.
struct LenModel {
    vector<int> cls;                  // per scored read (position in idx): its length class
    vector<double> z, n;              // per length class: standardized log length, number of reads
    double N = 0, G = 0, zmax = 0;    // number of reads, sum_j log g(len_j), max |z|
};
static LenModel make_len_model(const vector<int> &len, const vector<size_t> &idx) {
    LenModel L;
    std::map<int, int> id;
    for (size_t j : idx) id.emplace(len[j], 0);
    int c = 0;
    for (auto &kv : id) kv.second = c++;
    L.z.assign(c, 0.0); L.n.assign(c, 0.0);
    L.cls.resize(idx.size());
    double mu = 0, sd = 0;
    for (size_t i = 0; i < idx.size(); ++i) { L.cls[i] = id[len[idx[i]]]; L.n[L.cls[i]] += 1; mu += std::log(std::max(1, len[idx[i]])); }
    L.N = (double) idx.size();
    mu /= std::max(1.0, L.N);
    for (size_t j : idx) { const double d = std::log(std::max(1, len[j])) - mu; sd += d * d; }
    sd = std::sqrt(sd / std::max(1.0, L.N));
    for (auto &kv : id) {
        const double zz = sd > 1e-12 ? (std::log(std::max(1, kv.first)) - mu) / sd : 0.0;
        L.z[kv.second] = zz;
        L.zmax = std::max(L.zmax, std::fabs(zz));
    }
    for (int k = 0; k < c; ++k) L.G += L.n[k] * std::log(L.n[k] / L.N);
    return L;
}
// a such that mean_j sigmoid(a + b z_j) = pi (monotone in a; safeguarded Newton inside a bracket where the sign change is guaranteed)
static double lc_solve_a(const LenModel &L, double pi, double b) {
    const double l0 = std::log(pi) - std::log1p(-pi);
    if (b == 0.0 || L.zmax == 0.0) return l0;
    double lo = l0 - std::fabs(b) * L.zmax - 1e-9, hi = l0 + std::fabs(b) * L.zmax + 1e-9, a = l0;
    const double ftol = 1e-13 * std::min(pi, 1.0 - pi);
    for (int it = 0; it < 200; ++it) {
        double f = 0, d = 0;
        for (size_t k = 0; k < L.z.size(); ++k) {
            const double x = a + b * L.z[k];
            const double s = x >= 0 ? 1.0 / (1.0 + std::exp(-x)) : std::exp(x) / (1.0 + std::exp(x));
            f += L.n[k] * s; d += L.n[k] * s * (1.0 - s);
        }
        f = f / L.N - pi; d /= L.N;
        if (std::fabs(f) <= ftol) break;
        if (f > 0) hi = a; else lo = a;
        if (hi - lo <= 1e-14 * std::max(1.0, std::fabs(a))) break;
        double an = d > 1e-300 ? a - f / d : 0.5 * (lo + hi);
        if (!(an > lo && an < hi)) an = 0.5 * (lo + hi);
        a = an;
    }
    return a;
}
// per-pi preparation of the per-read terms: hi_j = max(L_anc, L_mod), t_j = exp(-|L_anc - L_mod|), s_j = L_anc >= L_mod
struct LcWork { vector<double> t, w, q, lg, hv; vector<uint8_t> s; double sumhi = 0; bool finite = true; int threads = 1; };
static void lc_prepare(const vector<double> &la, const vector<double> &lm, const vector<size_t> &idx, LcWork &W) {
    const size_t n = idx.size();
    W.t.resize(n); W.s.resize(n); W.hv.resize(n);
    W.sumhi = 0; W.finite = true;
    // per read in parallel (map), then the sum over the reads serially in read order (the same additions)
    #pragma omp parallel for schedule(static, 2048) num_threads(n >= 4096 ? std::max(1, W.threads) : 1)
    for (long i = 0; i < (long) n; ++i) {
        const double a = la[idx[i]], m = lm[idx[i]], hi = std::max(a, m);
        W.hv[i] = hi;
        if (!std::isfinite(hi)) { W.t[i] = 0; W.s[i] = 1; continue; }
        W.s[i] = a >= m;
        W.t[i] = std::exp(std::min(a, m) - hi);
    }
    for (size_t i = 0; i < n; ++i) {
        if (!std::isfinite(W.hv[i])) { W.finite = false; continue; }
        W.sumhi += W.hv[i];
    }
}
// logL_lencond(pi, b) including the constant sum_j log g(len_j)
static double lc_eval(const LenModel &L, LcWork &W, double pi, double b) {
    if (!W.finite) return -INFINITY;
    const size_t nc = L.z.size();
    W.w.resize(nc); W.q.resize(nc);
    if (b == 0.0) { for (size_t k = 0; k < nc; ++k) { W.w[k] = pi; W.q[k] = 1.0 - pi; } }
    else {
        const double a = lc_solve_a(L, pi, b);
        for (size_t k = 0; k < nc; ++k) {
            const double x = a + b * L.z[k];
            W.w[k] = 1.0 / (1.0 + std::exp(-x)); W.q[k] = 1.0 / (1.0 + std::exp(x));     // sigmoid(x), sigmoid(-x), each without cancellation
        }
    }
    const size_t n = W.t.size();
    W.lg.resize(n);
    #pragma omp parallel for schedule(static, 2048) num_threads(n >= 4096 ? std::max(1, W.threads) : 1)
    for (long i = 0; i < (long) n; ++i) {
        const int k = L.cls[i];
        W.lg[i] = std::log(W.s[i] ? W.w[k] + W.q[k] * W.t[i] : W.q[k] + W.w[k] * W.t[i]);
    }
    double s = 0;
    for (size_t i = 0; i < n; ++i) s += W.lg[i];                  // serially in read order
    return W.sumhi + s + L.G;
}
// max over b at fixed pi: grid (b = 0 first; a grid point replaces the incumbent only if strictly better), then Brent's method between the neighbors of
// the best grid point; returns the best value evaluated and its b
static const double LC_B_MAX = 15.0;
static const vector<double> LC_B_GRID = {-15, -10, -7, -5, -3.5, -2.5, -1.75, -1.25, -0.85, -0.5, -0.25, 0, 0.25, 0.5, 0.85, 1.25, 1.75, 2.5, 3.5, 5, 7, 10, 15};
static double lc_max_b(const LenModel &L, LcWork &W, double pi, double &b_out, size_t &n_eval) {
    double best = lc_eval(L, W, pi, 0.0), bb = 0.0;
    ++n_eval;
    b_out = 0.0;
    if (!std::isfinite(best) || L.zmax == 0.0) return best;
    size_t gb = 0;
    for (size_t g = 0; g < LC_B_GRID.size(); ++g) {
        if (LC_B_GRID[g] == 0.0) { if (bb == 0.0) gb = g; continue; }
        const double v = lc_eval(L, W, pi, LC_B_GRID[g]); ++n_eval;
        if (v > best) { best = v; bb = LC_B_GRID[g]; gb = g; }
    }
    auto ev = [&](double b) { const double v = lc_eval(L, W, pi, b); ++n_eval; if (v > best) { best = v; bb = b; } return -v; };
    // Brent's minimization of -logL on [a, c] (as in maximize_over_pi), tolerance 1e-6 relative + 1e-6 absolute in b
    const double CG = 0.3819660112501051;
    double a = gb > 0 ? LC_B_GRID[gb - 1] : LC_B_GRID[0], c = gb + 1 < LC_B_GRID.size() ? LC_B_GRID[gb + 1] : LC_B_GRID.back();
    double x = LC_B_GRID[gb], w = x, v = x, fx = -best, fw = fx, fv = fx, d = 0, e = 0;
    for (int it = 0; it < 100; ++it) {
        const double xm = 0.5 * (a + c), tol1 = 1e-6 * std::fabs(x) + 1e-6, tol2 = 2.0 * tol1;
        if (std::fabs(x - xm) <= tol2 - 0.5 * (c - a)) break;
        bool golden = true;
        if (std::fabs(e) > tol1) {
            double r = (x - w) * (fx - fv), qq = (x - v) * (fx - fw), p = (x - v) * qq - (x - w) * r;
            qq = 2.0 * (qq - r);
            if (qq > 0) p = -p;
            qq = std::fabs(qq);
            const double etemp = e;
            if (!(std::fabs(p) >= std::fabs(0.5 * qq * etemp) || p <= qq * (a - x) || p >= qq * (c - x))) {
                e = d; d = p / qq; golden = false;
                const double u = x + d;
                if (u - a < tol2 || c - u < tol2) d = xm - x >= 0 ? tol1 : -tol1;
            }
        }
        if (golden) { e = x >= xm ? a - x : c - x; d = CG * e; }
        const double u = std::fabs(d) >= tol1 ? x + d : x + (d >= 0 ? tol1 : -tol1);
        const double fu = ev(u);
        if (fu <= fx) {
            if (u >= x) a = x; else c = x;
            v = w; fv = fw; w = x; fw = fx; x = u; fx = fu;
        } else {
            if (u < x) a = u; else c = u;
            if (fu <= fw || w == x) { v = w; fv = fw; w = u; fw = fu; }
            else if (fu <= fv || v == x || v == w) { v = u; fv = fu; }
        }
    }
    b_out = bb;
    return best;
}
// One hypothesis (a fixed genome pair or fixed sampler terms): terms(pi) returns the per-read (L_anc, L_mod) at ancient fraction pi (vectors indexed by
// read, idx = scored reads). lenfree = max over pi at b = 0; lencond = max over pi and b, also evaluated at lenfree's pi, so lencond >= lenfree.
struct LcFit { double ll = NAN, pi = NAN, b = NAN, ll_free = NAN, pi_free = NAN; bool boundary = false; size_t n_eval = 0; };
template <class Terms> static LcFit lencond_fit(const LenModel &L, const vector<size_t> &idx, Terms terms, int threads = 1) {
    LcFit R;
    LcWork W;
    W.threads = threads;
    const K2Fit f0 = maximize_over_pi([&](double pi) {
        const auto &T = terms(pi);
        lc_prepare(T.first, T.second, idx, W);
        FixedPiFit f; f.ll = lc_eval(L, W, pi, 0.0); ++R.n_eval;
        if (!std::isfinite(f.ll)) f.ll = -1e300;
        return f;
    });
    std::map<double, double> bmap;
    auto ev = [&](double pi) {
        const auto &T = terms(pi);
        lc_prepare(T.first, T.second, idx, W);
        double b = 0;
        FixedPiFit f; f.ll = lc_max_b(L, W, pi, b, R.n_eval);
        if (!std::isfinite(f.ll)) f.ll = -1e300;
        bmap[pi] = b;
        return f;
    };
    K2Fit f1 = maximize_over_pi(ev);
    if (std::isfinite(f0.pi)) { const FixedPiFit f = ev(f0.pi); if (f.ll > f1.ll) { f1.ll = f.ll; f1.pi = f0.pi; } }
    if (f0.ll > -1e299) { R.ll_free = f0.ll; R.pi_free = f0.pi; }
    if (f1.ll > -1e299) { R.ll = f1.ll; R.pi = f1.pi; R.b = bmap[f1.pi]; R.boundary = f1.pi - K2_PI_LO < 1e-6 || K2_PI_HI - f1.pi < 1e-6; }
    return R;
}

static string signed_str(double v, int prec = 1) {
    ostringstream t;
    t << fixed << setprecision(prec) << (v >= 0 ? "+" : "") << v;
    return t.str();
}

// Pile part of the report. (g1_node, g2_node, g1_seq, g2_seq): ajvar's final pair (pair_valid: those of the final pile role test; otherwise RPVG's /
// the search's pair). called_role: 0 = ajvar's verdict is "one genome" (no contamination detected), 1 / 2 = contamination detected with genome 1 /
// genome 2 ancient.
static void k_models_pile(Context &C, KReport &K, bool pair_valid, int g1_node, int g2_node, const string &g1_seq, const string &g2_seq, int called_role) {
    auto &d = *C.dta;
    auto T0 = Clock::now();
    const int T = std::max(1, (int) C.opt.threads);
    Pileup &pu = ensure_pileup(C);
    ensure_node_sequences(C);
    const int ncols = pu.frame.ncols;
    ReplicateModel M;
    M.pileup = &pu; M.damage = &C.damage; M.kappa = C.opt.modern_damage;
    const size_t nn = C.node_seq.size();

    // gap-aware node sequences: C.node_seq has N both where a path skips a column and at its N nodes (ambiguous bases); the k-model scores the
    // first as the gap allele and the second as an unknown base. Only the skipped columns are stored here.
    const vector<vector<int32_t>> &gapcols = C.node_gapcols;            // computed with the column sequences (ensure_node_sequences)
    auto kseq = [&](int n) { string s = C.node_seq[n]; for (int32_t x : gapcols[n]) s[x] = '-'; return s; };

    // the fixed observation mask (depends only on the database): unstable columns = columns where >= 1 % of the tree's sequences are not A/C/G/T
    // (a gap, a column the path skips, or an N: PhyloTree tips code the length-polymorphic stretches such as the poly-C runs as N)
    vector<int> nonacgt_count(ncols, 0), gap_count(ncols, 0);
    size_t n_seq = 0;
    for (size_t i = 0; i < nn; ++i) if (C.node_has_seq[i]) {
        ++n_seq;
        const string &s = C.node_seq[i];                       // N at skipped columns and at N nodes
        for (int x = 0; x < ncols && x < (int) s.size(); ++x) if (full_allele(s[x]) > 3) ++nonacgt_count[x];
        for (int32_t x : gapcols[i]) ++gap_count[x];
    }
    KPileData D;
    D.M = &M; D.threads = T; D.PU = &pu;
    D.mask = full_mask(pu.frame, nonacgt_count, n_seq, 0.01);
    const vector<char> &mask = D.mask;
    size_t nmask = 0, nunst = 0, ngappy = 0, ngap1 = 0;
    for (char c : mask) nmask += c;
    for (int x = 0; x < ncols; ++x) {
        const double thr = 0.01 * (double) n_seq;
        if (nonacgt_count[x] >= thr) ++nunst;
        if (gap_count[x] >= thr) ++ngap1;
        if (pu.frame.col_gappy[x]) ++ngappy;
    }
    double nobs = 0; for (int x = 0; x < ncols; ++x) if (mask[x]) nobs += pu.cols[x].size();
    K.mask_cols = nmask; K.ncols = ncols; K.unstable_cols = nunst; K.n_seq = n_seq;
    {
        ostringstream ss;
        ss << "k-model report: observation mask keeps " << nmask << " of " << ncols << " columns (" << fixed << setprecision(1) << 100.0 * nmask / std::max(1, ncols) << " %; "
           << nunst << " columns where >= 1 % of " << n_seq << " tree sequences are not A/C/G/T (gap, skipped column or N; " << ngap1 << " of them by gaps / skipped columns alone) and "
           << ngappy << " alignment-only columns excluded with +-12 columns, "
           << "plus the first 40 / last 220), " << (long long) nobs << " of " << pu.n_obs << " aligned bases"
           << (nmask < 0.7 * ncols ? "  WARNING: the mask keeps less than 70 % of the columns" : "");
        logmsg(ss.str());
    }

    // k = 1 placement: one ancient genome, damage profile at ancient fraction 1 (= the overall profile), every tree node with a column sequence
    const vector<double> S = column_allele_loglik(M, 1.0, -1, true, mask, T);
    vector<double> score(nn, -INFINITY);
    #pragma omp parallel for schedule(dynamic, 32) num_threads(T)
    for (long i = 0; i < (long) nn; ++i) {
        if (!C.node_has_seq[i]) continue;
        if (!endo_allowed(C, (int) i)) continue;                         // candidate restriction: the k = 1 genome is the (ancient) endogenous genome
        const string g = kseq((int) i);
        double sc = 0;
        for (int x = 0; x < ncols; ++x) if (mask[x]) sc += S[(size_t) x * K_ALLELES + full_allele(g[x])];
        score[i] = sc;
    }
    const vector<int> order = rank_nodes(C, score);
    if (order.empty()) throw runtime_error("no tree node has a column sequence");
    const int best = order[0];
    K.k1_node = best;
    K.k1_genome = node_label_of(C, best);
    for (size_t r = 0; r < order.size() && r < 10; ++r) K.k1_top.push_back({order[r], score[order[r]] - score[best]});

    // k = 1 genome: the best node with the k-model majority correction
    const string g1raw = kseq(best);
    D.g1 = kmodel_majority_sequence(pu, g1raw, 3, 0.7);
    const string &g1 = D.g1;
    size_t ncorr = 0; for (int x = 0; x < ncols; ++x) ncorr += g1[x] != g1raw[x];
    vector<double> l1, l1raw;
    full_read_loglik(M, 1.0, -1, g1, true, mask, l1, T);
    full_read_loglik(M, 1.0, -1, g1raw, true, mask, l1raw, T);
    vector<size_t> &idx = D.idx;                                   // scored reads: at least one masked-in observation (the same for every genome)
    for (size_t j = 0; j < l1.size(); ++j) if (std::isfinite(l1[j])) idx.push_back(j);
    if (idx.size() < 2) throw runtime_error("fewer than 2 reads have an observation at the masked-in columns");
    double sraw = 0, s1 = 0;
    for (size_t j : idx) { sraw += l1raw[j]; s1 += l1[j]; }
    {   // consistency: the column sums (placement) and the per-read sums must agree (up to floating-point summation order)
        size_t nN = 0, nG = 0;
        for (int x = 0; x < ncols; ++x) if (mask[x]) { const int a = full_allele(g1raw[x]); nN += a == 5; nG += a == 4; }
        const double diff = std::fabs(sraw - score[best]);
        ostringstream ss;
        ss << "k-model report: check per-read vs per-column single-genome logL of " << K.k1_genome << " (" << nN << " unknown-base and " << nG << " gap columns in the mask): "
           << setprecision(12) << sraw << " vs " << score[best] << " (difference " << setprecision(3) << diff << ")"
           << (diff > 1e-6 * std::max(1.0, std::fabs(sraw)) ? "  WARNING: inconsistent" : "  ok") << "; majority correction changed " << ncorr << " columns";
        logmsg(ss.str());
    }
    vector<int> &len = D.len;
    len.assign(pu.reads.size(), 0);
    for (size_t j = 0; j < len.size(); ++j) len[j] = pu.reads[j].length;
    double mu0 = 0, sd0 = 0;
    for (size_t j : idx) mu0 += std::log(std::max(1, len[j]));
    mu0 /= idx.size();
    for (size_t j : idx) { const double z = std::log(std::max(1, len[j])) - mu0; sd0 += z * z; }
    sd0 = std::max(0.1, std::sqrt(sd0 / idx.size()));
    D.mu0 = mu0; D.sd0 = sd0;
    double lenterm = 0;
    for (size_t j : idx) lenterm += lognorm_lp(len[j], mu0, sd0);
    K.ll_k1 = s1 + lenterm;
    const double ll_raw = sraw + lenterm;
    const double nreads = (double) idx.size();

    // all k = 2 fits share g1's per-read terms over the pi grid
    KTermCache TC;
    TC.M = &M; TC.mask = &D.mask; TC.g1 = g1; TC.threads = T;
    D.TC = &TC;

    // c) control: g1 in both roles (only the damage class and the fragment-length class differ)
    const K2Fit fs = fit_k2(TC, g1, g1, len, idx, mu0, sd0);
    K.ll_same = fs.ll;

    // a) / b) g1 in one role + its best partner over the whole tree (g1 itself is a candidate: "none")
    {
        vector<int> ga(ncols);
        for (int x = 0; x < ncols; ++x) ga[x] = full_allele(g1[x]);
        D.diffs.assign(nn, {});
        #pragma omp parallel for schedule(dynamic, 32) num_threads(T)
        for (long i = 0; i < (long) nn; ++i) {
            if (!C.node_has_seq[i]) continue;
            const string g = kseq((int) i);
            for (int x = 0; x < ncols; ++x) {
                if (!mask[x]) continue;
                const int a = full_allele(g[x]);
                if (a != ga[x]) D.diffs[i].push_back({x, (uint8_t) a});
            }
        }
        // g1's raw tree node and the nodes with its masked-in sequence are not partners (they differ from g1 only at the majority-corrected columns)
        D.excluded.assign(nn, 0);
        for (size_t i = 0; i < nn; ++i) if ((int) i == best || (C.node_has_seq[i] && D.diffs[i] == D.diffs[best])) D.excluded[i] = 1;
    }
    auto Tp = Clock::now();
    // candidate restriction (no-op without one): contaminant partners must be allowed contaminants, ancient partners allowed endogenous genomes, and
    // hypothesis (b) needs g1 to be an allowed contaminant (otherwise its row is NA)
    const vector<char> excluded0 = D.excluded;
    if (!C.cont_ok.empty()) for (size_t i = 0; i < nn; ++i) if (!C.cont_ok[i]) D.excluded[i] = 1;
    const PartnerFit pa = best_partner(C, D, true, 0.9, kseq, fs);     // g1 ancient + contaminant partner
    D.excluded = excluded0;
    if (!C.endo_ok.empty()) for (size_t i = 0; i < nn; ++i) if (!C.endo_ok[i]) D.excluded[i] = 1;
    const bool b_allowed = cont_allowed(C, best);
    const PartnerFit pb = b_allowed ? best_partner(C, D, false, 0.1, kseq, fs) : PartnerFit();    // g1 contaminant + ancient partner
    D.excluded = excluded0;
    const double partner_s = secs(Tp);
    auto partner_label = [&](const PartnerFit &p) { return p.none ? string("none") : node_label_of(C, p.node); };
    K.ll_a = pa.fit.ll; K.frac_a = 1.0 - pa.fit.pi; K.partner_cont = partner_label(pa);
    K.ll_b = pb.fit.ll; K.frac_b = 1.0 - pb.fit.pi; K.partner_anc = partner_label(pb);
    if (!b_allowed) { K.ll_b = NAN; K.frac_b = NAN; K.partner_anc = "excluded_by_restriction"; }

    // d) ajvar's own final pair, both roles (chosen by ajvar's differing-column test, not re-optimized here). The genome that pile_role_test gave the
    // majority correction (its sequence differs from the tree node's) gets the k-model majority correction instead.
    auto Tq = Clock::now();
    int nA = g1_node, nB = g2_node;
    string sA, sB;
    if (pair_valid) {
        sA = kseq(nA); sB = kseq(nB);
        if (g1_seq != C.node_seq[nA]) sA = kmodel_majority_sequence(pu, sA, 3, 0.7);
        else if (g2_seq != C.node_seq[nB]) sB = kmodel_majority_sequence(pu, sB, 3, 0.7);
    } else {
        if (C.source_nodes.size() < 2) throw runtime_error("no genome pair");
        nA = C.source_nodes[0]; nB = C.source_nodes[1];
        sA = kseq(nA); sB = kseq(nB);
        // first fit on the tree sequences; the genome holding >= half of the reads under the better role gets the majority correction (pile_role_test, round 0)
        const K2Fit r1 = fit_k2(TC, sA, sB, len, idx, mu0, sd0), r2 = fit_k2(TC, sB, sA, len, idx, mu0, sd0);
        const double frac1 = r1.ll >= r2.ll ? r1.pi : 1.0 - r2.pi;
        if (frac1 >= 0.5) sA = kmodel_majority_sequence(pu, sA, 3, 0.7); else sB = kmodel_majority_sequence(pu, sB, 3, 0.7);
    }
    const K2Fit f1 = fit_k2(TC, sA, sB, len, idx, mu0, sd0);     // genome 1 ancient
    const K2Fit f2 = fit_k2(TC, sB, sA, len, idx, mu0, sd0);     // genome 2 ancient
    const double pair_s = secs(Tq);
    K.ll_pair1 = f1.ll; K.ll_pair2 = f2.ll;
    K.frac_pair1 = 1.0 - f1.pi; K.frac_pair2 = 1.0 - f2.pi;
    const string lA = node_label_of(C, nA), lB = node_label_of(C, nB);
    K.pair_genomes = lA + "," + lB;

    auto row = [&](const string &hyp, int k, const string &endo, const string &cont, double c, double ll, const string &bnd, int np, bool match) {
        KHyp h; h.method = "pile"; h.hyp = hyp; h.k = k; h.endo = endo; h.cont = cont; h.second_frac = c; h.loglik = ll; h.boundary = bnd; h.n_params = np;
        h.n_reads = idx.size(); h.n_obs = nobs; h.matches = match;
        K.rows.push_back(h);
    };
    auto yn = [](const K2Fit &f) { return std::isfinite(f.pi) ? string(f.boundary ? "yes" : "no") : string("NA"); };
    row("k1", 1, K.k1_genome, "NA", 0.0, K.ll_k1, "NA", 3, called_role == 0);
    row("k2_same_genome", 2, K.k1_genome, K.k1_genome, 1.0 - fs.pi, fs.ll, yn(fs), 6, false);
    row("k2_k1genome_ancient", 2, K.k1_genome, K.partner_cont, K.frac_a, K.ll_a, yn(pa.fit), pa.none ? 6 : 7, false);
    row("k2_k1genome_contaminant", 2, K.partner_anc, K.k1_genome, K.frac_b, K.ll_b, yn(pb.fit), pb.none ? 6 : 7, false);
    row("ajvar_pair_genome1_ancient", 2, lA, lB, K.frac_pair1, K.ll_pair1, yn(f1), 7, called_role == 1);
    row("ajvar_pair_genome2_ancient", 2, lB, lA, K.frac_pair2, K.ll_pair2, yn(f2), 7, called_role == 2);
    row("k1_tree_node_unrefined", 1, K.k1_genome, "NA", 0.0, ll_raw, "NA", 3, false);
    K.pile_ok = true;

    auto pdesc = [&](const PartnerFit &p) {
        ostringstream t;
        t << fixed << setprecision(1);
        if (p.none) t << "none (no partner beats g1 by >= 1e-4; the row equals k2_same_genome)";
        else t << node_label_of(C, p.node) << (p.corrected ? " (majority-corrected, raw logL " + signed_str(p.ll_raw - K.ll_same) + " vs same genome)" : "");
        return t.str();
    };
    ostringstream ss;
    ss << fixed << setprecision(1) << "k-model report (pile, " << idx.size() << " reads, " << (long long) nobs << " observations): k1 " << K.k1_genome << " logL " << K.ll_k1
       << " (tree node unrefined " << ll_raw << "); k2 same genome logL " << fs.ll << " (" << signed_str(fs.ll - K.ll_k1) << " vs k1, fraction_second_class " << setprecision(4) << 1.0 - fs.pi << setprecision(1) << ")"
       << "; k2 k1-genome ancient + " << pdesc(pa) << " logL " << K.ll_a << " (" << signed_str(K.ll_a - K.ll_k1) << " vs k1, " << signed_str(K.ll_a - K.ll_same) << " vs same genome, fraction_second_class "
       << setprecision(4) << K.frac_a << setprecision(1) << ")"
       << "; k2 " << pdesc(pb) << " ancient + k1-genome contaminant logL " << K.ll_b << " (" << signed_str(K.ll_b - K.ll_k1) << " vs k1, " << signed_str(K.ll_b - K.ll_same) << " vs same genome, fraction_second_class "
       << setprecision(4) << K.frac_b << setprecision(1) << ")"
       << "; ajvar pair genome 1 ancient (" << lA << " + " << lB << ") logL " << K.ll_pair1 << " (" << signed_str(K.ll_pair1 - K.ll_k1) << " vs k1, fraction_second_class " << setprecision(4) << K.frac_pair1
       << setprecision(1) << "), genome 2 ancient logL " << K.ll_pair2 << " (" << signed_str(K.ll_pair2 - K.ll_k1) << " vs k1, fraction_second_class " << setprecision(4) << K.frac_pair2 << setprecision(1) << ")";
    logmsg(ss.str());
    {
        ostringstream ts;
        ts << fixed << setprecision(1) << "k-model report: time: partner search " << partner_s << " s (" << pa.n_candidates << " candidate nodes; working fractions " << setprecision(3) << pa.w1 << "/" << pa.w2
           << " and " << pb.w1 << "/" << pb.w2 << ", " << pa.n_fitted << " + " << pb.n_fitted << " full fits of up to " << K_TOP << " distinct sequences per round), ajvar pair " << setprecision(1) << pair_s
           << " s; " << TC.n_fits << " k = 2 fits: g1 terms " << TC.pass_s << " s (" << TC.n_pass << " two-role passes, " << TC.grid.size() << " grid values cached), per-genome changes " << TC.delta_s
           << " s, length EM " << TC.em_s << " s; total " << secs(T0) << " s";
        logmsg(ts.str());
    }
    // nesting: k = 1 is the pi -> 1 limit of (a) and (c) (the ancient genome is g1); at pi = 0.999 (searched) their logL is >= logL_k1 + n_reads ln(0.999)
    // up to the 0.1 % rescaling of the damage profile. (a) and (b) contain (c) (g1 is a candidate partner), so they are >= k2_same_genome by construction.
    const double bound = K.ll_k1 + nreads * std::log(0.999) - 1e-6;
    for (int h = 0; h < 2; ++h) {
        const double v = h == 0 ? K.ll_a : K.ll_same;
        ostringstream ns;
        ns << fixed << setprecision(3) << "k-model report: nesting check " << (h == 0 ? "k2_k1genome_ancient" : "k2_same_genome") << ": logL " << v << " vs k1 + n_reads ln(0.999) = " << bound
           << ((std::isfinite(v) && v >= bound) ? "  ok" : "  WARNING: below its k = 1 limit");
        logmsg(ns.str());
    }
    for (int h = 0; h < 2; ++h) {
        if (h == 1 && !b_allowed) continue;                            // row (b) not computed (candidate restriction)
        const double v = h == 0 ? K.ll_a : K.ll_b;
        ostringstream ns;
        ns << fixed << setprecision(6) << "k-model report: nesting check " << (h == 0 ? "k2_k1genome_ancient" : "k2_k1genome_contaminant") << " >= k2_same_genome - 1e-6: "
           << signed_str(v - K.ll_same, 6) << ((std::isfinite(v) && v >= K.ll_same - 1e-6) ? "  ok" : "  WARNING: below the same-genome control");
        logmsg(ns.str());
    }

    // per-sample notes: the report and ajvar's detection rule disagree (descriptive; the detection rule remains the call)
    const double NOTE_NATS = 25.0;
    if (called_role != 0) {
        double best_gain = -INFINITY; string best_hyp = "NA";
        for (const KHyp &h : K.rows) if (h.method == "pile" && h.k == 2 && std::isfinite(h.loglik) && h.loglik - K.ll_k1 > best_gain) { best_gain = h.loglik - K.ll_k1; best_hyp = h.hyp; }
        if (!(best_gain >= NOTE_NATS))
            K.notes.push_back("ajvar's detection rule called contamination (contamination_detected = yes), but no k = 2 hypothesis of this report exceeds k1 by >= "
                              + to_string((int) NOTE_NATS) + " log-likelihood units (largest: " + best_hyp + " " + signed_str(best_gain) + "): the full-read likelihood report does not support the call");
    } else {
        const bool a_best = !(K.ll_b > K.ll_a);
        const double gain = (a_best ? K.ll_a : K.ll_b) - K.ll_same;
        if (gain >= NOTE_NATS)
            K.notes.push_back(string("ajvar's detection rule did not call contamination (contamination_detected = no), but ") + (a_best ? "k2_k1genome_ancient" : "k2_k1genome_contaminant")
                              + " exceeds k2_same_genome by " + signed_str(gain) + " log-likelihood units (>= " + to_string((int) NOTE_NATS)
                              + "): the report shows a second-genome signal that the detection rule did not accept");
    }
    for (const string &n : K.notes) logmsg("k-model report: WARNING: " + n);

    // length-conditional rescoring (lencond_fit) of every pile hypothesis above, with the same genomes, reads and per-read terms; written as extra columns
    // and summary keys. Computed after everything above, so it changes none of the values above. Never fails the report: on error the columns stay NA.
    try {
        const auto Tl = Clock::now();
        const LenModel LMd = make_len_model(len, idx);
        const size_t pass0 = TC.n_pass;
        size_t n_eval = 0;
        auto fit_pair = [&](const string &ga, const string &gm) {
            const KDiff da = kdiff(TC, ga), dm = kdiff(TC, gm);
            std::map<double, std::pair<vector<double>, vector<double>>> cache;       // per-read terms of this pair per pi (shared by lenfree and lencond)
            std::pair<vector<double>, vector<double>> scratch;
            auto terms = [&](double pi) -> const std::pair<vector<double>, vector<double>> & {
                auto it = cache.find(pi);
                if (it != cache.end()) return it->second;
                const auto &G = TC.g1_terms(pi, scratch);
                auto &dst = cache[pi];
                dst.first = G.first; dst.second = G.second;
                add_kdiff(TC, da, pi, true, dst.first);
                add_kdiff(TC, dm, pi, false, dst.second);
                return dst;
            };
            const LcFit r = lencond_fit(LMd, idx, terms, T);
            n_eval += r.n_eval;
            return r;
        };
        K.lc_k1 = s1 + LMd.G;
        const double lc_raw = sraw + LMd.G;
        const LcFit ls = fit_pair(g1, g1);
        // partner rows: the partner of the row above vs g1 itself (= k2_same_genome); 'none' if the partner is not better by >= K_NONE_TOL
        auto partner_lc = [&](const PartnerFit &p, bool partner_is_modern, string &label) {
            label = "none";
            if (p.none || p.seq.empty()) return ls;
            const LcFit r = partner_is_modern ? fit_pair(g1, p.seq) : fit_pair(p.seq, g1);
            if (!(r.ll >= ls.ll + K_NONE_TOL)) return ls;
            label = node_label_of(C, p.node);
            return r;
        };
        string lab_a, lab_b;
        const LcFit la_ = partner_lc(pa, true, lab_a), lb_ = partner_lc(pb, false, lab_b);
        const LcFit l1 = fit_pair(sA, sB), l2 = fit_pair(sB, sA);
        K.lc_same = ls.ll; K.lc_a = la_.ll; K.lc_b = b_allowed ? lb_.ll : NAN; K.lc_pair1 = l1.ll; K.lc_pair2 = l2.ll; K.b_same = ls.b;
        auto set_row = [&](const string &hyp, double ll, double lf, double frac, double b, const string &plab) {
            for (KHyp &h : K.rows) if (h.method == "pile" && h.hyp == hyp) { h.lc_ll = ll; h.lf_ll = lf; h.lc_frac = frac; h.lc_b = b; h.lc_partner = plab; }
        };
        auto set_fit = [&](const string &hyp, const LcFit &r, const string &plab) { set_row(hyp, r.ll, r.ll_free, 1.0 - r.pi, r.b, plab); };
        set_row("k1", K.lc_k1, K.lc_k1, 0.0, NAN, "NA");
        set_fit("k2_same_genome", ls, "NA");
        set_fit("k2_k1genome_ancient", la_, lab_a);
        if (b_allowed) set_fit("k2_k1genome_contaminant", lb_, lab_b);
        else set_row("k2_k1genome_contaminant", NAN, NAN, NAN, NAN, "excluded_by_restriction");
        set_fit("ajvar_pair_genome1_ancient", l1, "NA");
        set_fit("ajvar_pair_genome2_ancient", l2, "NA");
        set_row("k1_tree_node_unrefined", lc_raw, lc_raw, 0.0, NAN, "NA");
        auto desc = [&](const string &name, const LcFit &r) {
            ostringstream t;
            t << fixed << setprecision(1) << name << " " << r.ll << " (" << signed_str(r.ll - K.lc_k1) << " vs k1; lenfree " << r.ll_free << ", " << signed_str(r.ll_free - K.lc_k1)
              << " vs k1; b " << setprecision(3) << r.b << ", fraction_second_class " << setprecision(4) << 1.0 - r.pi << (r.boundary ? ", pi at boundary" : "") << ")";
            return t.str();
        };
        ostringstream ss;
        ss << fixed << setprecision(1) << "k-model report: length-conditional (lencond; " << LMd.z.size() << " distinct lengths, sum log g(len) " << LMd.G << "): k1 " << K.lc_k1
           << "; " << desc("k2_same_genome", ls) << "; " << desc("k2_k1genome_ancient (partner " + lab_a + ")", la_) << "; " << desc("k2_k1genome_contaminant (partner " + lab_b + ")", lb_)
           << "; " << desc("ajvar_pair_genome1_ancient", l1) << "; " << desc("ajvar_pair_genome2_ancient", l2);
        logmsg(ss.str());
        // nesting (lencond): k2_k1genome_* >= k2_same_genome (by construction) >= k1 + n_reads ln(0.999) (pi = 0.999, b = 0 is searched); every row >= its lenfree value
        const double lbound = K.lc_k1 + nreads * std::log(0.999) - 1e-6;
        bool ok1 = std::isfinite(ls.ll) && ls.ll >= lbound, ok2 = std::isfinite(la_.ll) && la_.ll >= ls.ll - 1e-6 && std::isfinite(lb_.ll) && lb_.ll >= ls.ll - 1e-6, ok3 = true;
        for (const LcFit *r : {&ls, &la_, &lb_, &l1, &l2}) if (!(r->ll >= r->ll_free - 1e-6)) ok3 = false;
        ostringstream ns;
        ns << fixed << setprecision(6) << "k-model report: lencond nesting check: k2_same_genome - (k1 + n_reads ln(0.999)) " << signed_str(ls.ll - lbound, 6) << (ok1 ? "  ok" : "  WARNING: below its k = 1 limit")
           << "; k2_k1genome_ancient / k2_k1genome_contaminant - k2_same_genome " << signed_str(la_.ll - ls.ll, 6) << " / " << signed_str(lb_.ll - ls.ll, 6)
           << (ok2 ? "  ok" : "  WARNING: below the same-genome control") << "; lencond >= lenfree in every k = 2 row" << (ok3 ? "  ok" : "  WARNING: not in every row");
        logmsg(ns.str());
        ostringstream ts;
        ts << fixed << setprecision(1) << "k-model report: time: length-conditional rescoring " << secs(Tl) << " s (" << n_eval << " evaluations, " << TC.n_pass - pass0 << " extra g1 passes)";
        logmsg(ts.str());
    } catch (const std::exception &e) {
        logmsg(string("k-model report: WARNING: length-conditional values not available: ") + e.what());
    }
}

// Sampler part of the report (MCMC mode): model K = the TrailMix sampler with ONE ancient source started at the k = 1 pile placement, in the search
// space models A / B used plus the depth ball of that node, and the log-likelihoods of K, A and B on the reads that are finite in all of them
// (per-read sampler terms at the posterior-modal placements; fragment lengths fitted the same way as for the pile rows). Without model K
// (--no-k1-model, no k = 1 placement, or K failed) the A / B rows are still computed, on the reads finite in A and B; only K's row is NA.
// Never fails the run: any error is logged and the values stay NA.
static void k_models_sampler(Context &C, KReport &K, const ModelRun &A, const ModelRun &B, char called_label, bool detected, const set<string> &ab_pruned) {
    auto &d = *C.dta;
    K.sampler_mode = true;
    K.s_genomes_A = node_label_of(C, A.mode_node_endo) + "," + node_label_of(C, A.mode_node_cont);
    K.s_genomes_B = node_label_of(C, B.mode_node_endo) + "," + node_label_of(C, B.mode_node_cont);
    K.s_A_seconds = A.mcmc_s; K.s_B_seconds = B.mcmc_s;
    ModelRun KM;
    bool have_K = false;
    if (!C.opt.k1_model) logmsg("k-model report: one-source sampler model K skipped (--no-k1-model); the model A / B rows are computed without it");
    else if (K.k1_node < 0) logmsg("k-model report: WARNING: no k = 1 placement, sampler model K not run");
    else {
        // everything model K changes in the shared TrailMix state is restored afterwards (the Damage objects are re-initialized from the profile files they
        // were last initialized from, i.e. model B's: the Damage class has no usable copy)
        const auto saved_pruned = d.in_pruned_set;
        const auto saved_seed = d.seed;
        const auto saved_anc = d.is_ancient_vec;
        const auto saved_e5 = d.deam5pfreqE, saved_e3 = d.deam3pfreqE;
        bool attempted = false;
        try {
            d.in_pruned_set = ab_pruned;
            const size_t n_ab = d.in_pruned_set.size();
            { MCMC mc; mc.add_nodes_at_depth(d.tree->nodes[K.k1_node], d.depth, C.dta); }
            logmsg("k-model report: model K search space = models A/B's " + to_string(n_ab) + " tree nodes + the depth-" + to_string(d.depth) + " ball of " + node_label_of(C, K.k1_node)
                   + " = " + to_string(d.in_pruned_set.size()) + " tree nodes");
            attempted = true;
            KM = run_model(C, 'K', {1.0}, K.k1_node);
            K.s_K_seconds = KM.mcmc_s;
            K.s_genomes_K = node_label_of(C, KM.mode_node_endo);
            // read index j must be the same read in the three precomputes (precompute_GAM keeps every aligned read in GAM order, whatever the paths)
            if (A.read_len != KM.read_len || KM.ll_endo.size() != KM.read_len.size()) throw runtime_error("the read sets of models K and A differ");
            have_K = true;
        } catch (const std::exception &e) {
            logmsg(string("k-model report: WARNING: sampler model K failed, its values are NA: ") + e.what());
        }
        d.in_pruned_set = saved_pruned;
        d.seed = saved_seed;
        d.is_ancient_vec = saved_anc;
        d.deam5pfreqE = saved_e5; d.deam3pfreqE = saved_e3;
        if (attempted) {
            const string suf = "_endogenous_5p.prof";
            if (saved_e5.size() > suf.size() && saved_e5.compare(saved_e5.size() - suf.size(), suf.size(), suf) == 0) {
                const string stem = saved_e5.substr(0, saved_e5.size() - suf.size());
                try {
                    CerrToFile quiet(C.opt.out + "_engine.log");
                    reset_damage(d.dmg); reset_damage(d.dmg_none);
                    d.dmg.initDeamProbabilities(stem + "_endogenous_5p.prof", stem + "_endogenous_3p.prof");
                    d.dmg_none.initDeamProbabilities(stem + "_modern_5p.prof", stem + "_modern_3p.prof");
                } catch (const std::exception &e) { logmsg(string("k-model report: WARNING: could not restore the damage objects after model K: ") + e.what()); }
            } else logmsg("k-model report: WARNING: the damage objects were not restored after model K (unknown profile files)");
        }
    }
    try {
        // read set: A and B (and K when present) index the same reads (checked: identical read-length vectors)
        const vector<int> &rl = A.read_len;
        const size_t n = rl.size();
        if (B.read_len != rl || A.ll_endo.size() != n || A.ll_cont.size() != n || B.ll_endo.size() != n || B.ll_cont.size() != n)
            throw runtime_error("the read sets of models A and B differ");
        vector<size_t> common;
        for (size_t j = 0; j < n; ++j)
            if ((!have_K || std::isfinite(KM.ll_endo[j])) && std::isfinite(A.ll_endo[j]) && std::isfinite(A.ll_cont[j]) && std::isfinite(B.ll_endo[j]) && std::isfinite(B.ll_cont[j]))
                common.push_back(j);
        if (common.size() < 10) throw runtime_error("fewer than 10 reads are scored by all sampler models");
        double mu = 0, sd = 0;
        for (size_t j : common) mu += std::log(std::max(1, rl[j]));
        mu /= common.size();
        for (size_t j : common) { const double z = std::log(std::max(1, rl[j])) - mu; sd += z * z; }
        sd = std::max(0.1, std::sqrt(sd / common.size()));
        if (have_K) {
            double sk = 0;
            for (size_t j : common) sk += KM.ll_endo[j] + lognorm_lp(rl[j], mu, sd);
            K.s_k1 = sk;
        }
        // A / B: per-read terms frozen (each model's own precompute), ancient fraction maximized with the fixed-pi length EM (as the pile rows)
        const K2Fit fa = maximize_over_pi([&](double pi) { return fit_fixed_pi(A.ll_endo, A.ll_cont, rl, common, pi, mu, sd); });
        const K2Fit fb = maximize_over_pi([&](double pi) { return fit_fixed_pi(B.ll_endo, B.ll_cont, rl, common, pi, mu, sd); });
        K.s_A = fa.ll > -1e299 ? fa.ll : NAN;
        K.s_B = fb.ll > -1e299 ? fb.ll : NAN;
        auto row = [&](const string &hyp, int k, const string &endo, const string &cont, double c, double ll, const string &bnd, int np, bool match) {
            KHyp h; h.method = "sampler"; h.hyp = hyp; h.k = k; h.endo = endo; h.cont = cont; h.second_frac = c; h.loglik = ll; h.boundary = bnd; h.n_params = np;
            h.n_reads = common.size(); h.n_obs = NAN; h.matches = match;
            K.rows.push_back(h);
        };
        auto yn = [](const K2Fit &f) { return std::isfinite(f.pi) ? string(f.boundary ? "yes" : "no") : string("NA"); };
        row("k1_modelK", 1, have_K ? node_label_of(C, KM.mode_node_endo) : string("NA"), "NA", have_K ? 0.0 : NAN, K.s_k1, "NA", 3, !detected);
        row("k2_modelA", 2, node_label_of(C, A.mode_node_endo), node_label_of(C, A.mode_node_cont), 1.0 - fa.pi, K.s_A, yn(fa), 7, detected && called_label == 'A');
        row("k2_modelB", 2, node_label_of(C, B.mode_node_endo), node_label_of(C, B.mode_node_cont), 1.0 - fb.pi, K.s_B, yn(fb), 7, detected && called_label == 'B');
        ostringstream ss;
        ss << fixed << setprecision(1) << "k-model report (sampler, " << common.size() << " reads" << (have_K ? "" : "; no model K") << "): k1 (model K, " << K.s_genomes_K << ") logL " << (have_K ? to_string(K.s_k1) : string("NA"))
           << "; k2 model A (" << K.s_genomes_A << ") logL " << K.s_A << " (" << (have_K ? signed_str(K.s_A - K.s_k1) : string("NA")) << " vs k1); k2 model B (" << K.s_genomes_B << ") logL " << K.s_B << " ("
           << (have_K ? signed_str(K.s_B - K.s_k1) : string("NA")) << " vs k1)";
        if (have_K) ss << "; sampler time K " << KM.mcmc_s << " s vs A " << A.mcmc_s << " s, B " << B.mcmc_s << " s (K / mean(A, B) = " << setprecision(2)
                       << KM.mcmc_s / std::max(1e-9, 0.5 * (A.mcmc_s + B.mcmc_s)) << ")";
        logmsg(ss.str());
        // length-conditional rescoring (lencond_fit) on the same reads and frozen per-read terms (no damage rescaling: the terms do not depend on pi)
        try {
            const LenModel LMs = make_len_model(rl, common);
            if (have_K) { double sk = 0; for (size_t j : common) sk += KM.ll_endo[j]; K.s_lc_k1 = sk + LMs.G; }
            const auto Tl = Clock::now();
            size_t n_eval = 0;
            auto fit_model = [&](const ModelRun &M) {
                const std::pair<vector<double>, vector<double>> PT(M.ll_endo, M.ll_cont);       // endogenous = ancient class, contaminant = modern class
                const LcFit r = lencond_fit(LMs, common, [&](double) -> const std::pair<vector<double>, vector<double>> & { return PT; });
                n_eval += r.n_eval;
                return r;
            };
            const LcFit lA = fit_model(A), lB = fit_model(B);
            auto set_row = [&](const string &hyp, double ll, double lf, double frac, double b) {
                for (KHyp &h : K.rows) if (h.method == "sampler" && h.hyp == hyp) { h.lc_ll = ll; h.lf_ll = lf; h.lc_frac = frac; h.lc_b = b; }
            };
            set_row("k1_modelK", K.s_lc_k1, K.s_lc_k1, have_K ? 0.0 : NAN, NAN);
            set_row("k2_modelA", lA.ll, lA.ll_free, 1.0 - lA.pi, lA.b);
            set_row("k2_modelB", lB.ll, lB.ll_free, 1.0 - lB.pi, lB.b);
            auto desc = [&](const LcFit &r) {
                ostringstream t;
                t << fixed << setprecision(1) << r.ll << " (" << (have_K ? signed_str(r.ll - K.s_lc_k1) : string("NA")) << " vs k1; lenfree " << r.ll_free << "; b " << setprecision(3) << r.b
                  << ", fraction_second_class " << setprecision(4) << 1.0 - r.pi << ")";
                return t.str();
            };
            ostringstream ls;
            ls << fixed << setprecision(1) << "k-model report: sampler length-conditional (lencond): k1 (model K) " << (have_K ? to_string(K.s_lc_k1) : string("NA")) << "; k2 model A " << desc(lA)
               << "; k2 model B " << desc(lB) << "; " << n_eval << " evaluations, " << secs(Tl) << " s"
               << ((lA.ll >= lA.ll_free - 1e-6 && lB.ll >= lB.ll_free - 1e-6) ? "" : "  WARNING: lencond below lenfree");
            logmsg(ls.str());
        } catch (const std::exception &e) {
            logmsg(string("k-model report: WARNING: sampler length-conditional values not available: ") + e.what());
        }
    } catch (const std::exception &e) {
        logmsg(string("k-model report: WARNING: sampler likelihoods not available, their values are NA: ") + e.what());
    }
}

// <out>_k_models.tsv: '#' comment lines + one table. Returns false if the file could not be written.
static bool write_k_models(Context &C, const KReport &K) {
    const string path = C.opt.out + "_k_models.tsv";
    ofstream f(path);
    if (!f) return false;
    auto nn = [](double v, int p) { ostringstream t; if (std::isfinite(v)) t << setprecision(p) << v; else t << "NA"; return t.str(); };
    f << "# ajvar k = 1 / k = 2 likelihood report. Reporting only: ajvar's estimates, roles, placements and its contamination call do not depend on this file.\n"
         "# The contamination call is ajvar's detection rule (contamination_detected in <out>_summary.tsv: a two-genome gain of >= 25 nats at the columns where the\n"
         "#   two genomes differ plus support of the minor genome at several columns and windows), NOT the BIC or the log-likelihood differences below.\n"
         "#   ajvar's contamination estimate is contamination_reads in <out>_summary.tsv.\n"
         "#\n"
         "# Hypotheses (method = pile):\n"
         "#   k1                          one ancient genome g1: the best tree node of the whole-tree k = 1 placement (<out>_k1_placement.tsv) with the k-model majority correction\n"
         "#   k2_same_genome              g1 as BOTH the ancient and the modern genome: only the damage class and the fragment-length class differ (control)\n"
         "#   k2_k1genome_ancient         g1 ancient (endogenous) + the best contaminant (modern) partner over the whole tree\n"
         "#   k2_k1genome_contaminant     g1 modern (contaminant) + the best ancient (endogenous) partner over the whole tree\n"
         "#                               In both, g1 itself is a candidate partner: when no other genome is better by >= 1e-4, the partner is 'none' and the row equals\n"
         "#                               k2_same_genome. g1's raw tree node (and nodes with its sequence at the masked-in columns) are not partners.\n"
         "#   ajvar_pair_genome1_ancient  ajvar's final genome pair, genome 1 ancient; ajvar_pair_genome2_ancient: the same pair, genome 2 ancient. This pair was chosen by\n"
         "#                               ajvar's differing-column test (pile_role_test) and is NOT re-optimized under this likelihood, so these rows can lie below k1.\n"
         "#   k1_tree_node_unrefined      k1 with the raw tree node sequence (no majority correction)\n"
         "# How to read the differences: they are descriptive comparisons of the maximized log-likelihoods of fixed hypotheses, NOT calibrated tests. The partner is\n"
         "#   maximized over ~" << K.n_seq << " tree nodes, so differences of several log-likelihood units arise without any contamination.\n"
         "#   k2_same_genome - k1                       = what a second fragment-length / damage class buys (no second genome)\n"
         "#   k2_k1genome_ancient - k2_same_genome      = what a different (contaminant) genome buys on top of that, with g1 as the endogenous genome\n"
         "#   k2_k1genome_contaminant - k2_same_genome  = the same with g1 as the contaminant\n"
         "#   The last two can be small or zero for real contamination: when the contaminant's reads are already absorbed by the second class, or when the\n"
         "#   contaminant differs from g1 at only a few covered columns. They are >= 0 by construction (g1 is a candidate partner).\n"
         "#   Nesting: k1 is the limit pi -> 1 of k2_same_genome and k2_k1genome_ancient (pi = 0.999 is searched), so both are >= logL_k1 + n_reads ln(0.999)\n"
         "#   up to the 0.1 % rescaling of the damage profile at pi = 0.999 (checked in the log).\n"
         "#\n"
         "# Pile likelihood: log-likelihood of EVERY observation (aligned read base or read gap; insertions are not scored) of the scored reads at a fixed observation\n"
         "#   mask, with the pile's base-quality, mismapping, interior-substitution and terminal-deamination emission model, plus a log-normal fragment-length density per\n"
         "#   source. Mask (depends only on the database): columns 40 <= x < ncols - 220 not within 12 columns of an unstable column (>= 1 % of the tree's " << K.n_seq << "\n"
         "#   sequences are not A/C/G/T there: gap, skipped column or N; " << K.unstable_cols << " columns) or of an alignment-only column: " << K.mask_cols << " of " << K.ncols << " columns kept.\n"
         "#   Scored reads = reads with at least one observation\n"
         "#   at a masked-in column (the same reads and observations for every pile hypothesis). Genome alleles: A/C/G/T; '-' = the genome lacks the column (gap allele);\n"
         "#   N = ambiguous base of the genome (unknown base: emission = mean of the four base emissions).\n"
         "#   k1: damage profile = the overall profile (ancient fraction 1); one log-normal length density (maximum likelihood). Parameters: placement + 2 length = 3.\n"
         "#   k2: sum_j log[pi exp(L_anc_j(pi) + f_e(len_j)) + (1 - pi) exp(L_mod_j(pi) + f_c(len_j))]; pi = ancient fraction of the reads = the fraction that scales the\n"
         "#     damage profiles (endogenous = overall / (pi + (1 - pi) kappa), modern = kappa x that); f_e / f_c log-normal, fitted by EM for every pi (ancient fragments not\n"
         "#     the longer ones, else pooled); pi maximized over a grid 0.005 .. 0.999 + Brent refinement between its neighbors (search range " << K2_PI_LO << " .. " << K2_PI_HI << ").\n"
         "#     Partner search: every tree node is scored as the partner at a working pi with fixed length densities (only the reads covering a column where it differs\n"
         "#     from g1 change), the best " << K_TOP << " distinct sequences (one node per set of identical masked-in sequences: leaf first, then the lower node id) are fitted\n"
         "#     fully; two rounds (working pi 0.9 for the contaminant partner / 0.1 for the ancient partner, then the fitted pi of round 1's best candidate); the best\n"
         "#     fit, g1 included, is reported. Partners are raw tree node sequences, except that a partner holding >= 50 % of the reads gets the k-model majority\n"
         "#     correction and is refitted (the rule used for ajvar's pair).\n"
         "#     Parameters: same genome (and partner 'none') 1 placement + pi + 4 length = 6; two genomes 2 placements + pi + 4 length = 7.\n"
         "# method = sampler (MCMC mode): TrailMix sampler per-read likelihoods (source_loglik) at the posterior-modal placements of model K (one ancient source started at\n"
         "#   the k = 1 pile placement, in models A/B's search space plus the depth ball of that node) and of models A (source 1 endogenous) / B (source 2 endogenous),\n"
         "#   on the reads finite in all of them (without model K, e.g. with --no-k1-model: in A and B; K's row is then NA). k1_modelK = sum [K + one log-normal length\n"
         "#   density (maximum likelihood)]; k2_modelA / k2_modelB = the same\n"
         "#   fixed-pi length EM and pi maximization as the pile rows, on the per-read terms of model A / B. The per-read terms come from each model's own precompute:\n"
         "#   damage of A / B frozen at their starting fraction, K at fraction 1 (so K is not the pi -> 1 limit of A or B); each per-read log-likelihood is floored at\n"
         "#   ln(1e-10) like TrailMix. A and B are DIFFERENT genome pairs (each model's own posterior-modal placements: endogenous_genome / contaminant_genome of the row),\n"
         "#   not one pair with swapped roles. Sampler and pile log-likelihoods are on different scales and must not be compared with each other.\n"
         "#\n"
         "# fraction_second_class = the maximum-likelihood mixture weight of the modern / contaminant class under that hypothesis (1 - fitted ancient fraction; 0 for\n"
         "#   k = 1). It is NOT a contamination estimate: on clean samples it is the weight of a second length / damage class (0.5 % to 87 % of the reads in the test samples).\n"
         "#   ajvar's contamination estimate is contamination_reads in <out>_summary.tsv.\n"
         "# pi_at_boundary = yes when the maximizing ancient fraction is the lowest or highest value searched\n"
         "#   (the likelihood still increases towards the end of the range; the fraction is then not an interior value).\n"
         "# BIC = -2 logL + n_params ln(n_reads), with caveats: a placement is a discrete choice among ~" << K.n_seq << " tree nodes (counted as 1 parameter), and the\n"
         "#   observations are treated as independent, so small systematic misfit gives large log-likelihood differences. It is not a detection call.\n"
         "# matches_ajvar_call: the hypothesis that corresponds to ajvar's final verdict, per method: contamination detected -> the ajvar_pair row of the chosen role\n"
         "#   (sampler: the preferred model's row), otherwise k1.\n"
         "# Length-conditional columns (appended): each row rescored with its own genomes and per-read sequence + damage terms L_anc_j(pi), L_mod_j(pi), but one length\n"
         "#   model for all rows: logL_lencond = max over pi, b of sum_j log[w_j exp(L_anc_j(pi)) + (1 - w_j) exp(L_mod_j(pi))] + sum_j log g(len_j), g = the empirical\n"
         "#   length distribution of the scored reads (the same constant in every row), w_j = 1 / (1 + exp(-(a + b z_j))), z_j = standardized log length, a such that\n"
         "#   mean_j w_j = pi, |b| <= " << LC_B_MAX << ". k1: sum_j L_anc_j(1) + sum_j log g(len_j). A second class can therefore not gain from the shape of the length distribution alone.\n"
         "#   logL_lenfree = the same with b = 0 (w_j = pi: sequence and damage only); logL_lencond - logL_lenfree = what a length-dependent class weight adds.\n"
         "#   length_slope_b < 0: the modern / second class holds the longer reads. partner_lencond: the partner of the k2_k1genome_* row re-evaluated under this model\n"
         "#   ('none' = g1 itself is as good within 1e-4; the row then equals k2_same_genome). Sampler rows: the same on their frozen per-read terms.\n"
         "#   Descriptive likelihood comparisons, not calibrated tests; ajvar's detection rule remains the contamination call.\n"
         "#   length_slope_at_boundary = yes when the maximizing |length_slope_b| is at the bound " << LC_B_MAX << " (within 0.01 %): the length dependence of the class weight\n"
         "#   would grow further (a nearly length-determined class split); NA where no slope is fitted.\n";
    if (!K.notes.empty()) {
        f << "#\n";
        for (const string &n : K.notes) f << "# NOTE: " << n << "\n";
    }
    f << "method\thypothesis\tk\tendogenous_genome\tcontaminant_genome\tfraction_second_class\tpi_at_boundary\tlogL\tdelta_logL_vs_k1\tn_params\tBIC\tn_reads\tn_observations\tmatches_ajvar_call"
         "\tlogL_lencond\tdelta_lencond_vs_k1\tlogL_lenfree\tfraction_second_class_lencond\tlength_slope_b\tpartner_lencond\tlength_slope_at_boundary\n";
    for (const KHyp &h : K.rows) {
        const double k1 = h.method == "pile" ? K.ll_k1 : K.s_k1;
        const double bic = -2.0 * h.loglik + h.n_params * std::log((double) std::max<size_t>(1, h.n_reads));
        f << h.method << '\t' << h.hyp << '\t' << h.k << '\t' << h.endo << '\t' << h.cont << '\t' << nn(h.second_frac, 6) << '\t' << h.boundary << '\t' << nn(h.loglik, 12) << '\t'
          << nn(h.loglik - k1, 8) << '\t' << h.n_params << '\t' << nn(bic, 12) << '\t' << h.n_reads << '\t' << (std::isfinite(h.n_obs) ? to_string((long long) h.n_obs) : string("NA"))
          << '\t' << (h.matches ? "yes" : "no");
        const double lk1 = h.method == "pile" ? K.lc_k1 : K.s_lc_k1;
        f << '\t' << nn(h.lc_ll, 12) << '\t' << nn(h.lc_ll - lk1, 8) << '\t' << nn(h.lf_ll, 12) << '\t' << nn(h.lc_frac, 6) << '\t' << nn(h.lc_b, 6) << '\t' << h.lc_partner
          << '\t' << (std::isfinite(h.lc_b) ? (std::fabs(h.lc_b) >= LC_B_MAX * (1.0 - 1e-4) ? "yes" : "no") : "NA") << '\n';
    }
    f.close();
    return !f.fail();
}

// <out>_k1_placement.tsv: the best tree nodes of the k = 1 placement. Returns false if the file could not be written.
static bool write_k1_placement(Context &C, const KReport &K) {
    ofstream f(C.opt.out + "_k1_placement.tsv");
    if (!f) return false;
    f << "# ajvar k = 1 placement (pile likelihood of <out>_k_models.tsv, whole tree, damage profile at ancient fraction 1, raw tree node sequences, no length term):\n"
         "# the best tree nodes and their log-likelihood difference to the best (identical sequences tie: leaves first, then the lower node id)\n";
    f << "rank\tnode\tlabel\tlogL_difference_to_best\n";
    for (size_t r = 0; r < K.k1_top.size(); ++r) {
        ostringstream t; t << setprecision(8) << K.k1_top[r].second;
        f << r + 1 << '\t' << K.k1_top[r].first << '\t' << node_label_of(C, K.k1_top[r].first) << '\t' << t.str() << '\n';
    }
    f.close();
    return !f.fail();
}

static Outcome run_models(Context &C) {
    const set<string> ab_pruned = C.dta->in_pruned_set;        // the search space of models A / B (also used by the k-model report's model K)
    vector<double> start = C.rpvg_props;
    vector<ModelRun> runs;
    for (char label : {'A', 'B'}) {
        if (C.opt.no_mcmc) {
            ModelRun M; M.label = label; M.endo_source = label == 'A' ? 0 : 1; M.pi_start = start[M.endo_source];
            M.pi_mcmc_median = M.pi_median = NAN; M.mix_loglik = NAN; M.dic = NAN; M.rhat_ll = M.rhat_pi = NAN;
            runs.push_back(M);
        } else runs.push_back(run_model(C, label, start));
    }

    const ModelRun &A = runs[0], &B = runs[1];
    // Sampler-based comparison. The models have the same number of free parameters, so the maximized read-level mixture log-likelihood
    // at the posterior placements (sequence + damage + fragment length) is compared directly; the sampler's DIC is a second opinion.
    const double d_ll = A.mix_loglik - B.mix_loglik;           // > 0 favors model A
    const double d_dic = B.dic - A.dic;
    Outcome O;
    int endo_source = d_ll >= 0 ? 0 : 1;
    double w_best = 1.0 / (1.0 + std::exp(-std::min(700.0, std::fabs(d_ll))));
    O.delta_dic = std::fabs(d_dic);
    O.delta_loglik = std::fabs(d_ll);

    // Pile-based roles and fraction. Candidate genome pairs: the sampler's placements under either role and the contaminant search's pair;
    // the pair with the largest likelihood gain over a single genome is used.
    struct Pair { int n1, n2; string what; };
    // The pair RPVG (or the contaminant search) found is the starting point; the sampler's placements under either role are only used if the pile gives no usable
    // information for that pair. (Benchmarked: starting the pile-based refinement from the sampler's placements gave worse estimates in some cells, e.g. 56.9 % vs 52.3 %
    // with truth 51.8 %, although the likelihood was higher: the sampler's placements are not reliable enough to steer the answer. They stay as diagnostics.)
    auto detected_of = [&](const PileFit &f) {
        return f.ok && f.gain >= MIN_DETECTION_GAIN && f.minor_reads >= MIN_MINOR_READS && f.minor_cols >= MIN_MINOR_COLUMNS && f.minor_windows >= MIN_MINOR_WINDOWS;
    };
    // One selection: test a starting pair, then refine both placements on the whole tree from the pile (alternating: contaminant given the ancient genome,
    // ancient genome given the contaminant) and test the refined pair.
    struct Sel { bool valid = false; PileFit pf; Pair chosen{-1, -1, ""}; int endo_source = 0; vector<pair<int, double>> post_anc, post_mod; vector<double> pooled; };
    auto select_from = [&](const Pair &pr, int first_is_source) -> Sel {
        Sel S;
        if (pr.n1 == pr.n2 || pr.n1 < 0 || pr.n2 < 0) return S;
        PileFit f = pile_role_test(C, pr.n1, pr.n2);
        if (f.excluded) {
            logmsg("pile-based test, " + pr.what + " (" + node_label_of(C, pr.n1) + " vs " + node_label_of(C, pr.n2) + "): not tested, neither role assignment is allowed by the candidate restriction");
            return S;
        }
        logmsg("pile-based test, " + pr.what + " (" + node_label_of(C, pr.n1) + " vs " + node_label_of(C, pr.n2) + "): " + (f.ok ? "" : "not enough information (") +
               to_string(f.n_cols) + " differing columns" + (f.ok ? ", " + to_string(f.n_reads) + " reads (minor genome: " + to_string(f.minor_reads) + " reads, " + to_string(f.minor_cols) + " columns, " + to_string(f.minor_windows) + " windows), gain " + to_string((long) f.gain) + ", genome " + to_string(f.role) + " is ancient (logL " +
               to_string((long) std::max(f.ll1, f.ll2)) + " vs " + to_string((long) std::min(f.ll1, f.ll2)) + "), its fraction " + to_string(f.fit.pi).substr(0, 5) : ")"));
        if (!f.ok) return S;
        S.valid = true; S.pf = f; S.chosen = pr;
        S.endo_source = f.role == 1 ? first_is_source : 1 - first_is_source;       // which source (0/1) is the ancient one
        Pileup &pu = ensure_pileup(C);
        ensure_node_sequences(C);
        int n_anc = f.role == 1 ? pr.n1 : pr.n2, n_mod = f.role == 1 ? pr.n2 : pr.n1;
        const double pia = std::min(0.99, std::max(0.01, f.fit.pi));
        for (int round = 0; round < 2; ++round) {
            string s_anc = C.node_seq[n_anc];
            if (pia > 0.5) s_anc = majority_sequence(pu, s_anc, 3, 0.7);       // the ancient genome dominates the pile: its private variants show
            S.post_mod = placement_posterior(C, s_anc, pia, false, 50);
            if (!S.post_mod.empty()) n_mod = S.post_mod[0].first;
            S.post_anc = placement_posterior(C, C.node_seq[n_mod], pia, true, 50);
            if (!S.post_anc.empty()) n_anc = S.post_anc[0].first;
        }
        PileFit f2 = pile_role_test(C, n_anc, n_mod);                              // genome 1 = ancient by construction
        logmsg("pile-based placement on the whole tree: endogenous " + node_label_of(C, n_anc) + " (mass " + to_string(S.post_anc.empty() ? 0.0 : S.post_anc[0].second).substr(0, 5) +
               "), contaminant " + node_label_of(C, n_mod) + " (mass " + to_string(S.post_mod.empty() ? 0.0 : S.post_mod[0].second).substr(0, 5) + ")" +
               (f2.ok ? ", gain " + to_string((long) f2.gain) + ", genome " + to_string(f2.role) + " is ancient, its fraction " + to_string(f2.fit.pi).substr(0, 5) : ", refined pair not usable"));
        if (f2.ok && f2.gain >= f.gain - 5.0) {                      // a refinement must not make the two-genome model worse
            if (f2.role == 2) S.endo_source = 1 - S.endo_source;
            S.pf = f2; S.chosen = {n_anc, n_mod, "pile placement"};
            // Placement uncertainty: the fraction depends on which haplotype stands for each genome (a placement with a mass of 0.5 among relatives of the
            // true haplotype can move it by several points). Pool the posterior of the fraction over the alternatives with a placement mass >= 5 %
            // (up to 6 endogenous x 3 contaminant), weighted by the product of their masses.
            vector<pair<int, double>> A_alts, M_alts;
            for (const auto &pr : S.post_anc) if (pr.second >= 0.05 && A_alts.size() < 6) A_alts.push_back(pr);
            for (const auto &pr : S.post_mod) if (pr.second >= 0.05 && M_alts.size() < 3) M_alts.push_back(pr);
            if (A_alts.size() * M_alts.size() > 1) {
                struct R { PileFit f; double w; };
                vector<R> rs; double ztot = 0;
                // the pairs are independent role tests: run in parallel (one thread each), then taken in the original order with their log lines
                vector<pair<pair<int, double>, pair<int, double>>> prs;
                for (const auto &a : A_alts) for (const auto &m : M_alts) prs.push_back({a, m});
                vector<PileFit> pfs(prs.size());
                vector<string> logs(prs.size());
                vector<char> reuse(prs.size(), 0);
                for (size_t q = 0; q < prs.size(); ++q) reuse[q] = prs[q].first.first == n_anc && prs[q].second.first == n_mod;
                // an exception must not leave the parallel region (std::terminate): each iteration keeps its own, and the first one in the serial
                // order is rethrown below, after the log lines of the pairs before it (as the serial loop did)
                vector<std::exception_ptr> errs(prs.size());
                #pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, (int) C.opt.threads))
                for (long q = 0; q < (long) prs.size(); ++q) {
                    if (reuse[q]) continue;
                    try { pfs[q] = pile_role_test(C, prs[q].first.first, prs[q].second.first, 1, &logs[q]); }
                    catch (...) { errs[q] = std::current_exception(); }
                }
                for (size_t q = 0; q < prs.size(); ++q) {
                    const auto &a = prs[q].first, &m = prs[q].second;
                    if (!logs[q].empty()) { string l = logs[q]; l.pop_back(); logmsg(l); }
                    if (errs[q]) std::rethrow_exception(errs[q]);
                    const PileFit &g = reuse[q] ? f2 : pfs[q];
                    if (!g.ok) continue;
                    rs.push_back({g, a.second * m.second}); ztot += a.second * m.second;
                }
                if (rs.size() > 1 && ztot > 0) {
                    for (const auto &r : rs) {
                        const size_t nd = std::max<size_t>(1, (size_t) std::lround(4000.0 * r.w / ztot));
                        for (size_t k = 0; k < nd; ++k) S.pooled.push_back(quantile_sorted(r.f.draws, (k + 0.5) / nd));
                    }
                    std::sort(S.pooled.begin(), S.pooled.end());
                    logmsg("placement uncertainty: fraction pooled over " + to_string(rs.size()) + " genome pairs (median " + to_string(quantile_sorted(S.pooled, 0.5)).substr(0, 5) +
                           " vs " + to_string(quantile_sorted(f2.draws, 0.5)).substr(0, 5) + " for the best pair)");
                }
            }
        } else {
            if (f2.ok) logmsg("the refined pair has a lower gain (" + to_string((long) f2.gain) + " vs " + to_string((long) f.gain) + "): the starting pair is kept");
            S.post_anc.clear(); S.post_mod.clear();
        }
        return S;
    };
    // The pair RPVG (or the contaminant search) found is the starting point. If, after refinement, it shows no detectable contamination the contaminant may simply not be
    // among RPVG's haplotypes (it can resolve a contaminant of a few percent as a relative of the endogenous haplotype, or not at all): search the whole tree for it before
    // reporting "not detectable", so that the upper limit is the one of the best candidate. The sampler's placements under either role are only used if the pile gives no
    // usable information. (Benchmarked: starting the refinement from the sampler's placements gave worse estimates in some cells, e.g. 56.9 % vs 52.3 % with truth 51.8 %,
    // although the likelihood was higher: they are not reliable enough to steer the answer and stay diagnostics.)
    Sel sel = select_from({C.source_nodes[0], C.source_nodes[1], C.scan_done ? "contaminant search" : "RPVG sources"}, 0);
    if (!(sel.valid && detected_of(sel.pf)) && !C.scan_done && C.opt.candidate_search != "spread") {
        C.scan_reason = "no contamination detected with RPVG's pair";
        logmsg("no detectable contamination with RPVG's pair: searching the whole tree for the contaminant");
        try {
            discover_contaminant(C);
            Sel s2 = select_from({C.source_nodes[0], C.source_nodes[1], "contaminant search"}, 0);
            const bool d1 = sel.valid && detected_of(sel.pf), d2 = s2.valid && detected_of(s2.pf);
            if (s2.valid && (!sel.valid || (d2 && !d1) || (d2 == d1 && s2.pf.gain > sel.pf.gain))) sel = s2;
        } catch (const std::exception &e) { logmsg(string("contaminant search not possible: ") + e.what()); }
    }
    if (!sel.valid && !C.opt.no_mcmc) {
        Sel sa = select_from({A.mode_node_endo, A.mode_node_cont, "model A placements"}, 0);
        Sel sb = select_from({B.mode_node_cont, B.mode_node_endo, "model B placements"}, 1);
        sel = (sa.valid && (!sb.valid || sa.pf.gain >= sb.pf.gain)) ? sa : sb;
    }
    PileFit pf = sel.pf; Pair chosen = sel.chosen; endo_source = sel.endo_source;
    if (!sel.pooled.empty()) pf.draws = sel.pooled;                                    // posterior of the fraction pooled over the placement alternatives
    vector<pair<int, double>> post_anc = sel.post_anc, post_mod = sel.post_mod;
    if (sel.valid) {
        // role 1: the first genome of the chosen pair is the ancient one
        const int anc = pf.role == 1 ? chosen.n1 : chosen.n2, mod = pf.role == 1 ? chosen.n2 : chosen.n1;
        O.best = endo_source == 0 ? A : B;
        O.other = endo_source == 0 ? B : A;
        O.best.mode_node_endo = anc; O.best.mode_node_cont = mod;
        O.best.pi_draws = pf.draws;
        O.best.pi_median = quantile_sorted(pf.draws, 0.5); O.best.pi_lo = quantile_sorted(pf.draws, 0.025); O.best.pi_hi = quantile_sorted(pf.draws, 0.975);
        O.best.mix_loglik = std::max(pf.ll1, pf.ll2);
        O.best.mu_e = pf.fit.mu_e; O.best.sd_e = pf.fit.sd_e; O.best.mu_c = pf.fit.mu_c; O.best.sd_c = pf.fit.sd_c;
        O.best.mean_len_endo = pf.fit.mean_len_e; O.best.mean_len_cont = pf.fit.mean_len_c; O.best.mix_len_used = pf.fit.separated;
        O.best.len_lp_e = pf.fit.lp_e; O.best.len_lp_c = pf.fit.lp_c;
        O.detected = detected_of(pf);
        O.minor_reads = pf.minor_reads; O.minor_cols = pf.minor_cols; O.minor_windows = pf.minor_windows;
        O.pile = true; O.pile_ll1 = pf.ll1; O.pile_ll2 = pf.ll2; O.pile_gain = pf.gain; O.pile_reads = pf.n_reads; O.pile_cols = pf.n_cols;
        O.pile_g1 = node_label_of(C, chosen.n1); O.pile_g2 = node_label_of(C, chosen.n2);
        if (getenv("AJVAR_DEBUG_PILE")) {                                   // development aid: per-read terms of the final pile-based mixture
            ofstream dbg(C.opt.out + "_pile_reads.tsv");
            dbg << "read\tlen\tle_ancient\tlc_modern\tresp_ancient\n";
            for (size_t j = 0; j < pf.le.size(); ++j) dbg << j << '\t' << pf.len[j] << '\t' << pf.le[j] << '\t' << pf.lc[j] << '\t' << (j < pf.fit.resp.size() ? pf.fit.resp[j] : NAN) << '\n';
            // the columns of the most contaminant-like reads: read base vs the two genomes
            Pileup &pu = ensure_pileup(C);
            const string sa = majority_sequence(pu, C.node_seq[anc], 3, 0.7), sm = C.node_seq[mod];
            vector<pair<double, size_t>> top;
            for (size_t j = 0; j < pf.le.size(); ++j) if (std::isfinite(pf.le[j])) top.push_back({pf.lc[j] - pf.le[j], j});
            sort(top.rbegin(), top.rend());
            ofstream cd(C.opt.out + "_pile_topreads.tsv");
            for (size_t k = 0; k < top.size() && k < 8; ++k) {
                const size_t j = top[k].second;
                cd << "# read " << j << " llr " << top[k].first << " len " << pf.len[j] << "\n";
                for (int x = 0; x < pu.frame.ncols; ++x) for (const Obs &ob : pu.cols[x]) if (ob.read == j && sa[x] != sm[x] && std::strchr("ACGT", sa[x]) && std::strchr("ACGT", sm[x]))
                    cd << "col " << x + 1 << " anc=" << sa[x] << " mod=" << sm[x] << " read=" << (ob.base == 4 ? '-' : "ACGT"[ob.rev ? 3 - ob.base : ob.base]) << " d5=" << ob.d5 << " d3=" << ob.d3 << " q=" << (int) ob.qual << "\n";
            }
        }
        // The posteriors were computed for the starting roles (first genome of the pair ancient). When the role test made the second genome the ancient one,
        // they belong to the other role. When the refinement was rejected (posteriors cleared) the reported pair is written as a point mass, as for a flat pile.
        if (pf.role != 1) std::swap(post_anc, post_mod);
        if (post_anc.empty() || post_mod.empty()) { post_anc = {{anc, 1.0}}; post_mod = {{mod, 1.0}}; }
        O.post_anc = post_anc; O.post_mod = post_mod;
        {   // role check: deamination of the reads that carry only the ancient genome's alleles vs only the modern genome's alleles
            const RoleCheck K = role_damage_check(C, pf);
            O.role_check = K.state; O.rc_reads_anc = K.reads_anc; O.rc_reads_mod = K.reads_mod;
            O.rc_ev_anc = K.ev_anc; O.rc_hit_anc = K.hit_anc; O.rc_ev_mod = K.ev_mod; O.rc_hit_mod = K.hit_mod; O.rc_prob = K.prob; O.rc_prob_ratio = K.prob_ratio;
            const bool endo_minority = O.best.pi_median < 0.5;
            // uncertain: the genome reported as endogenous is the minority of the reads and the check does not confirm that it is the ancient one.
            // When the endogenous genome is the majority, the state is reported but never changes the result: in the Emp data "contradicted" with a
            // majority endogenous genome occurred in 7 samples (6 with the published haplogroup as endogenous genome, e.g. Ust'-Ishim, KK1; ajvar
            // 0.3-4 %), always with an archaic minor genome whose reads are more deaminated than the majority's: a damaged minor component, not a role
            // swap (the swapped estimate, 95-99.6 %, is far from every published value). A reverse swap (modern majority called endogenous) would look
            // the same and is not detected; no test case for one exists (bench/results/v22_report).
            O.role_uncertain = endo_minority && K.state != "confirmed";
            // candidate restriction: when the swapped roles are not allowed (e.g. --sample-species archaic with a present-day contaminant), the roles are
            // given by the restriction, not decided by the data, so they are not "uncertain" and no other-role estimate is reported (no-op without one)
            const bool other_role_allowed = roles_allowed(C, mod, anc);
            if (O.role_uncertain && !other_role_allowed) {
                O.role_uncertain = false;
                logmsg("note: the genome reported as endogenous is the minority of the reads and the role check is " + K.state
                       + ", but the swapped roles are not allowed by the candidate restriction, so the roles are kept and not flagged as uncertain");
            }
            if (O.role_uncertain && !pf.le_other.empty()) {
                O.other_draws = mixture_posterior_draws(pf.le_other, pf.lc_other, pf.len, pf.fit_other, 4000, std::max(1, (int) C.opt.threads));
                std::sort(O.other_draws.begin(), O.other_draws.end());
                O.other_len_e = pf.fit_other.mean_len_e; O.other_len_c = pf.fit_other.mean_len_c;
            }
            ostringstream os;
            os << "role check (deamination, first " << 3 << " bases of each end, of reads carrying only one genome's alleles): endogenous " << node_label_of(C, anc) << " "
               << K.reads_anc << " reads, " << K.hit_anc << "/" << K.ev_anc << " deaminated; contaminant " << node_label_of(C, mod) << " " << K.reads_mod << " reads, "
               << K.hit_mod << "/" << K.ev_mod << "; P(endogenous reads more deaminated) = " << setprecision(3) << K.prob << ", P(contaminant rate < " << ROLE_CHECK_RATIO << " x endogenous rate) = " << K.prob_ratio << ": " << K.state;
            logmsg(os.str());
            if (!endo_minority && K.state == "contradicted")
                logmsg("note: the reads carrying only the contaminant genome's alleles are MORE deaminated than the endogenous genome's: the minor genome's reads look "
                       "ancient (e.g. a damaged second source), so the contamination estimate may include ancient DNA. The roles are not changed.");
            if (O.role_uncertain)
                logmsg(string("WARNING: ROLES UNCERTAIN: ") + (K.state == "contradicted" ? "the genome reported as endogenous is the minority of the reads and the reads of the genome reported as contaminant are MORE deaminated"
                       : (K.state == "inconclusive" ? "the genome reported as endogenous is the minority of the reads and the deamination of the two genomes' reads does not confirm that it is the ancient one"
                       : "the genome reported as endogenous is the minority of the reads and there are too few deamination events (or no deamination) to confirm that it is the ancient one"))
                       + ". The estimate is reported as weak_evidence; the estimate with the roles swapped is reported as contamination_*_other_role.");
        }
        O.delta_loglik = std::fabs(pf.ll1 - pf.ll2);
        w_best = 1.0 / (1.0 + std::exp(-std::min(700.0, O.delta_loglik)));
    } else {
        O.best = endo_source == 0 ? A : B;
        O.other = endo_source == 0 ? B : A;
        if (C.opt.no_mcmc) {
            // too little data for the pile (a handful of reads at the columns where the two sources differ) and no sampler to fall back on:
            // the contamination is undetermined (flat posterior, reported as 50 % [2.5, 97.5] with estimate_quality no_information); the consensus is still called
            logmsg("WARNING: the pile has too few reads at the columns where the two sources differ: contamination undetermined (run without --no-mcmc for the sampler's estimate)");
            O.flat_pile = true;
            O.best.mode_node_endo = C.source_nodes[0]; O.best.mode_node_cont = C.source_nodes[1];
            if (!roles_allowed(C, C.source_nodes[0], C.source_nodes[1]) && roles_allowed(C, C.source_nodes[1], C.source_nodes[0]))   // candidate restriction
                std::swap(O.best.mode_node_endo, O.best.mode_node_cont);
            O.best.pi_draws.resize(2000);
            for (size_t k = 0; k < O.best.pi_draws.size(); ++k) O.best.pi_draws[k] = (k + 0.5) / O.best.pi_draws.size();
            O.best.pi_median = 0.5; O.best.pi_lo = 0.025; O.best.pi_hi = 0.975;
            O.detected = false;
            O.post_anc = {{O.best.mode_node_endo, 1.0}}; O.post_mod = {{O.best.mode_node_cont, 1.0}};
            O.pile = true;                                                  // the (empty) pile-based tables are the primary outputs
        } else {
            O.sampler_only = true;                                          // the sampler's fraction is the estimate; no pile-based verdict on the contamination
            O.detected = false;                                             // so no contamination call (was left at its default true: contamination_detected = yes)
            if (restricted(C) && !roles_allowed(C, O.best.mode_node_endo, O.best.mode_node_cont))   // the sampler itself is not restricted
                logmsg("WARNING: candidate restriction: the pile has too few reads at the columns where the two sources differ, and the sampler's placements ("
                       + node_label_of(C, O.best.mode_node_endo) + " endogenous, " + node_label_of(C, O.best.mode_node_cont) + " contaminant), which are reported, are outside the restriction");
        }
    }
    O.weight = w_best;
    const ModelRun &best = O.best;
    O.source_distance = tree_distance(C.tree->nodes[best.mode_node_endo], C.tree->nodes[best.mode_node_cont]);
    if (!pf.ok) {
        // Identifiability guard: when the placed sources are (nearly) the same haplotype, the mixture fraction between them is an artifact of
        // the placement (two sources can bracket one true haplotype), not a contamination estimate. If the contaminant search ran, its
        // posterior (single haplotype vs the best clade representative) is the contamination estimate then.
        if (C.scan_done && (!C.scan_detected || O.source_distance < MIN_SOURCE_DISTANCE)) {
            vector<double> dr = C.scan_pi_first_draws;
            if (O.best.endo_source == 1) for (auto &v : dr) v = 1.0 - v;
            sort(dr.begin(), dr.end());
            O.best.pi_draws = dr;
            O.best.pi_median = quantile_sorted(dr, 0.5); O.best.pi_lo = quantile_sorted(dr, 0.025); O.best.pi_hi = quantile_sorted(dr, 0.975);
            O.best.mean_len_endo = O.best.mean_len_cont = 0; O.best.mix_len_used = false;
            O.scan_posterior = true;
        } else if (O.source_distance < MIN_SOURCE_DISTANCE) {
            logmsg("WARNING: the placed endogenous and contaminant sources are nearly identical (tree distance " + to_string(O.source_distance) +
                   "); the contamination estimate is not identifiable from the sequence differences.");
        }
    }
    {   // every scenario that was scored, with the likelihood difference to the other role as the degree of confidence
        vector<Context::Scenario> rows = C.scenarios;
        {
            // the MCMC models: source 1 endogenous (A) / source 2 endogenous (B) from the starting pair; the start contamination of A is the share of source 2 and that of B the share of source 1
            const bool have_ll = !C.opt.no_mcmc;
            const double dll = have_ll ? std::fabs(A.mix_loglik - B.mix_loglik) : NAN;
            const string s0 = node_label_of(C, C.source_nodes[0]), s1 = node_label_of(C, C.source_nodes[1]);
            for (int m = 0; m < 2; ++m) {
                const ModelRun &R = m == 0 ? A : B;
                Context::Scenario sc;
                sc.stage = have_ll ? "MCMC model (4 chains)" : "starting pair (no MCMC)";
                sc.scenario = m == 0 ? "A: source 1 endogenous, source 2 contaminant" : "B: source 2 endogenous, source 1 contaminant";
                sc.endo = have_ll ? node_label_of(C, R.mode_node_endo) : (m == 0 ? s0 : s1);
                sc.cont = have_ll ? node_label_of(C, R.mode_node_cont) : (m == 0 ? s1 : s0);
                sc.start_contamination = 1.0 - start[m];
                sc.contamination = have_ll ? 1.0 - R.pi_median : NAN;
                sc.loglik = have_ll ? R.mix_loglik : NAN; sc.margin = dll; sc.chosen = have_ll && ((m == 0) == (d_ll >= 0));
                rows.push_back(sc);
            }
        }
        if (sel.valid) {
            const double dll = std::fabs(pf.ll1 - pf.ll2);
            for (int role = 1; role <= 2; ++role) {
                Context::Scenario sc;
                sc.stage = "pile test of the final pair";
                sc.scenario = role == 1 ? "genome 1 endogenous, genome 2 contaminant" : "genome 2 endogenous, genome 1 contaminant";
                sc.endo = node_label_of(C, role == 1 ? chosen.n1 : chosen.n2); sc.cont = node_label_of(C, role == 1 ? chosen.n2 : chosen.n1);
                sc.contamination = 1.0 - (role == 1 ? pf.pi1 : pf.pi2);
                sc.loglik = role == 1 ? pf.ll1 : pf.ll2; sc.margin = dll; sc.chosen = role == pf.role;
                rows.push_back(sc);
            }
        }
        ofstream sf(C.opt.out + "_scenarios.tsv");
        sf << "# logL: spread selection = gain over the best single genome at the fixed initial fraction (no fragment lengths); MCMC models and pile test = maximized mixture log-likelihood incl. fragment lengths."
              " logL_difference_to_other_role = the degree of confidence of the preferred role. start_contamination of the MCMC models: A = share of source 2, B = share of source 1.\n";
        sf << "stage\tscenario\tendogenous_genome\tcontaminant_genome\tstart_contamination\tcontamination_reads\tlogL\tlogL_difference_to_other_role\tchosen\n" << setprecision(5);
        auto nn = [](double v) { ostringstream t; if (std::isfinite(v)) t << setprecision(5) << v; else t << "NA"; return t.str(); };
        for (const auto &r : rows)
            sf << r.stage << '\t' << r.scenario << '\t' << r.endo << '\t' << r.cont << '\t' << nn(r.start_contamination) << '\t' << nn(r.contamination) << '\t' << nn(r.loglik) << '\t' << nn(r.margin)
               << '\t' << (r.chosen ? "yes" : "no") << '\n';
    }
    ofstream f(C.opt.out + "_models.tsv");
    f << "model\tendogenous_source\tendogenous_start_fraction\timplied_5p_terminal_damage\timplied_3p_terminal_damage\tmixture_logL\tweight\tmean_logL\tvar_logL\tDIC"
         "\tendogenous_fraction_median\tendogenous_fraction_lo95\tendogenous_fraction_hi95\tsampler_fraction_median\tRhat_logL\tRhat_fraction\tchains_ok\tchains_kept\tprecompute_s\tmcmc_s\n";
    for (const ModelRun *m : {&A, &B}) {
        const bool is_best = m->endo_source == best.endo_source;
        f << m->label << '\t' << (m->endo_source + 1) << '\t' << m->pi_start << '\t' << m->implied_A5 << '\t' << m->implied_A3 << '\t'
          << (O.pile ? (is_best ? std::max(O.pile_ll1, O.pile_ll2) : std::min(O.pile_ll1, O.pile_ll2)) : m->mix_loglik) << '\t'
          << (is_best ? w_best : 1.0 - w_best) << '\t' << m->mean_ll << '\t' << m->var_ll << '\t' << m->dic << '\t'
          << (is_best ? best.pi_median : m->pi_median) << '\t' << (is_best ? best.pi_lo : m->pi_lo) << '\t' << (is_best ? best.pi_hi : m->pi_hi) << '\t'
          << m->pi_mcmc_median << '\t' << m->rhat_ll << '\t' << m->rhat_pi << '\t' << m->chains_ok << '\t' << m->chains_kept << '\t' << m->precompute_s << '\t' << m->mcmc_s << '\n';
    }
    ostringstream ss;
    ss << "model comparison: model " << best.label << " preferred (" << (O.pile ? "pile-based" : "sampler-based") << " logL difference " << fixed << setprecision(1) << O.delta_loglik << ", weight " << setprecision(3) << w_best
       << "; sampler DIC difference " << setprecision(1) << std::fabs(d_dic) << (((d_dic >= 0) == (d_ll >= 0)) ? ", same direction" : ", OPPOSITE direction") << "): source " << (best.endo_source + 1)
       << " is endogenous, contamination " << 100.0 * (1.0 - best.pi_median) << "% of reads [" << 100.0 * (1.0 - best.pi_hi) << "," << 100.0 * (1.0 - best.pi_lo) << "]"
       << "; the sampler's own fraction is " << setprecision(3) << 100.0 * (1.0 - best.pi_mcmc_median) << "% contamination";
    logmsg(ss.str());
    if (O.scan_posterior)
        logmsg(string("contamination taken from the contaminant search (") + (C.scan_detected ? "the MCMC sources collapsed onto one haplotype" : "no contaminant detected") + "): "
               + to_string(100.0 * (1.0 - O.best.pi_median)).substr(0, 5) + "% of reads [" + to_string(100.0 * (1.0 - O.best.pi_hi)).substr(0, 5) + "," + to_string(100.0 * (1.0 - O.best.pi_lo)).substr(0, 5) + "]");
    {   // k = 1 / k = 2 likelihood report (<out>_k_models.tsv): reporting only, computed after every decision above and never fails the run
        // ajvar's verdict as a hypothesis: 0 = one genome (no contamination detected), 1 / 2 = genome 1 / genome 2 of the pair is the ancient one
        const int called_role = !O.detected ? 0 : (sel.valid ? pf.role : (O.best.endo_source == 0 ? 1 : 2));
        try {
            k_models_pile(C, O.kr, sel.valid, chosen.n1, chosen.n2, pf.seq1, pf.seq2, called_role);
        } catch (const std::exception &e) { logmsg(string("k-model report: WARNING: pile likelihoods not available: ") + e.what()); }
        if (!C.opt.no_mcmc) k_models_sampler(C, O.kr, A, B, O.best.label, O.detected, ab_pruned);
        try { if (!write_k_models(C, O.kr)) logmsg("k-model report: WARNING: cannot write " + C.opt.out + "_k_models.tsv"); }
        catch (const std::exception &e) { logmsg(string("k-model report: WARNING: cannot write ") + C.opt.out + "_k_models.tsv: " + e.what()); }
        try { if (!write_k1_placement(C, O.kr)) logmsg("k-model report: WARNING: cannot write " + C.opt.out + "_k1_placement.tsv"); }
        catch (const std::exception &e) { logmsg(string("k-model report: WARNING: cannot write ") + C.opt.out + "_k1_placement.tsv: " + e.what()); }
    }
    return O;
}

// ------------------------------------------------------------------------------------------------ placement / contamination reports
static string node_name(Context &C, int node) {
    auto &d = *C.dta;
    if (node < 0 || node >= C.tree->nodes.size()) return "NA";
    const string ln = C.tree->nodes[node]->longname;
    auto it = d.originalPathNames.find(ln);
    return it != d.originalPathNames.end() ? it->second : ln;
}

static string node_label(Context &C, int node) {
    if (node < 0 || node >= C.tree->nodes.size()) return "NA";
    return C.tree->nodes[node]->longname;           // the label used in haps.treefile
}

// Placement from the pile (whole tree, haplotype resolution): see placement_posterior.
static void write_pile_placement(Context &C, const Outcome &O) {
    ofstream f(C.opt.out + "_placement.tsv");
    f << "role\trank\ttree_node\tname\tnewick_label\tposterior_mass\tmean_branch_position\n" << setprecision(5);
    for (int role = 0; role < 2; ++role) {
        const auto &post = role == 0 ? O.post_anc : O.post_mod;
        for (size_t r = 0; r < post.size() && r < 15; ++r)
            f << (role == 0 ? "endogenous" : "contaminant") << '\t' << r + 1 << '\t' << post[r].first << '\t' << node_name(C, post[r].first) << '\t' << node_label(C, post[r].first)
              << '\t' << post[r].second << '\t' << 1.0 << '\n';
    }
    ofstream g(C.opt.out + "_placement_samples.tsv");
    g << "chain\titeration\tendogenous_node\tendogenous_name\tendogenous_label\tendogenous_branch_position\tcontaminant_node\tcontaminant_name\tcontaminant_label\tcontaminant_branch_position\tendogenous_fraction\tlogL\n";
    std::mt19937_64 rng(12345);
    auto draw = [&](const vector<pair<int, double>> &post) {
        double u = std::uniform_real_distribution<double>(0, 1)(rng), acc = 0;
        for (const auto &pr : post) { acc += pr.second; if (u <= acc) return pr.first; }
        return post.empty() ? 0 : post.back().first;
    };
    const size_t ns = O.best.pi_draws.empty() ? 0 : 2000;
    for (size_t k = 0; k < ns; ++k) {
        const int a = draw(O.post_anc), m = draw(O.post_mod);
        g << 0 << '\t' << k << '\t' << a << '\t' << node_name(C, a) << '\t' << node_label(C, a) << '\t' << 1.0 << '\t' << m << '\t' << node_name(C, m) << '\t' << node_label(C, m) << '\t' << 1.0
          << '\t' << O.best.pi_draws[k * O.best.pi_draws.size() / ns] << "\tNA\n";
    }
}

static void write_placement(Context &C, const Outcome &O, const string &suffix = "") {
    const ModelRun &M = O.best;
    ofstream f(C.opt.out + "_placement" + suffix + ".tsv");
    f << "role\trank\ttree_node\tname\tnewick_label\tposterior_mass\tmean_branch_position\n" << setprecision(5);
    for (int role = 0; role < 2; ++role) {
        std::map<int, pair<size_t, double>> acc;
        size_t total = 0;
        for (size_t ci = 0; ci < M.chains.size(); ++ci) if (M.chains[ci].ok && M.chain_kept[ci])
            for (size_t i = 0, ncur = M.chains[ci].ll.size(); i < ncur; ++i) {
                const auto &t = M.chains[ci];
                const int n = role == 0 ? t.node_endo[i] : t.node_cont[i];
                const float bp = role == 0 ? t.bp_endo[i] : t.bp_cont[i];
                auto &a = acc[n]; ++a.first; a.second += bp; ++total;
            }
        vector<pair<size_t, int>> order;
        for (auto &kv : acc) order.push_back({kv.second.first, kv.first});
        sort(order.rbegin(), order.rend());
        for (size_t r = 0; r < order.size() && r < 15; ++r) {
            const auto &a = acc[order[r].second];
            f << (role == 0 ? "endogenous" : "contaminant") << '\t' << r + 1 << '\t' << order[r].second << '\t' << node_name(C, order[r].second) << '\t' << node_label(C, order[r].second)
              << '\t' << (double) a.first / total << '\t' << a.second / a.first << '\n';
        }
    }
    // a thinned sample of the joint posterior for plotting (density along branches, fraction)
    ofstream g(C.opt.out + "_placement" + suffix + "_samples.tsv");
    g << "chain\titeration\tendogenous_node\tendogenous_name\tendogenous_label\tendogenous_branch_position\tcontaminant_node\tcontaminant_name\tcontaminant_label\tcontaminant_branch_position\tendogenous_fraction\tlogL\n";
    size_t total = 0; for (size_t ci = 0; ci < M.chains.size(); ++ci) if (M.chains[ci].ok && M.chain_kept[ci]) total += M.chains[ci].ll.size();
    const size_t step = max<size_t>(1, total / 4000);
    size_t seen = 0;
    for (size_t c = 0; c < M.chains.size(); ++c) if (M.chains[c].ok && M.chain_kept[c]) {
        const auto &t = M.chains[c];
        for (size_t i = 0; i < t.ll.size(); ++i, ++seen) if (seen % step == 0)
            g << c << '\t' << i << '\t' << t.node_endo[i] << '\t' << node_name(C, t.node_endo[i]) << '\t' << node_label(C, t.node_endo[i]) << '\t' << t.bp_endo[i] << '\t'
              << t.node_cont[i] << '\t' << node_name(C, t.node_cont[i]) << '\t' << node_label(C, t.node_cont[i]) << '\t' << t.bp_cont[i] << '\t' << t.pi_endo[i] << '\t' << t.ll[i] << '\n';
    }
}

// ------------------------------------------------------------------------------------------------ consensus
static void consensus_stage(Context &C, const Outcome &O) {
    using namespace std;
    auto &d = *C.dta;
    const Options &o = C.opt;
    auto T0 = Clock::now();

    Pileup &pu = ensure_pileup(C);
    const ColumnFrame &frame = pu.frame;

    // contaminant haplotype prior from the placed contaminant source
    const string cont_name = node_name(C, O.best.mode_node_cont);
    const string endo_name = node_name(C, O.best.mode_node_endo);
    const string cseq = path_column_sequence(d.graph, frame, cont_name);

    ReplicateModel M;
    M.pileup = &pu;
    M.damage = &C.damage;
    M.kappa = o.modern_damage;
    M.cont_prior = contaminant_prior_from_sequence(cseq, 0.02);
    M.endo_prior_seq = path_column_sequence(d.graph, frame, endo_name);
    M.endo_prior_odds = o.endo_prior_odds;
    const double pi_med = min(0.99, max(0.01, O.best.pi_median));
    if (O.best.mean_len_endo > 0 && O.best.mean_len_cont > 0) {            // from the model stage (sequence + damage + length, all reads)
        M.len_mu_e = O.best.mu_e; M.len_sd_e = O.best.sd_e; M.len_mu_c = O.best.mu_c; M.len_sd_c = O.best.sd_c;
        M.use_length = O.best.mix_len_used;
        M.len_lp_e = O.best.len_lp_e; M.len_lp_c = O.best.len_lp_c;
    } else {
        M.use_length = o.length_term && fit_length_models(M, pi_med, -1);   // --no-length-term: lengths not used here either
    }
    {
        ostringstream ss;
        if (M.use_length)
            ss << "fragment lengths: endogenous median " << fixed << setprecision(0) << exp(M.len_mu_e) << " bp (sd of log " << setprecision(2) << M.len_sd_e
               << "), contaminant median " << setprecision(0) << exp(M.len_mu_c) << " bp (sd of log " << setprecision(2) << M.len_sd_c << ")";
        else if (!o.length_term) ss << "fragment-length term switched off (--no-length-term): length evidence not used";
        else ss << "fragment lengths of the two sources do not separate: length evidence not used";
        logmsg(ss.str());
    }

    // contamination: fraction of reads (from the MCMC) and of nucleotides (reads weighted by length)
    const vector<float> w = read_endogenous_prob(M, pi_med, -1);
    {
        // Damage and fragment lengths of ALL reads and of the reads that belong to the endogenous genome (responsibility >= 0.5), and of the contaminant ones.
        // Every read is compared with the genome it belongs to (endogenous source / contaminant source, as placed above), at the aligned bases of the pile
        // (mapq >= 20). Terminal substitutions by distance from the read end, in sequencing orientation: C>T at the 5' end, G>A and C>T at the 3' end.
        const int L = 40;
        struct Cnt { vector<double> n5, s5, n3g, s3g, n3c, s3c; Cnt() : n5(L), s5(L), n3g(L), s3g(L), n3c(L), s3c(L) {} };
        Cnt grp[3];                                                   // 0 all reads, 1 endogenous, 2 contaminant
        const string &gE = M.endo_prior_seq;
        auto comp = [](char c) -> char { switch (c) { case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A'; } return 'N'; };
        for (int x = 0; x < frame.ncols; ++x)
            for (const Obs &ob : pu.cols[x]) {
                if (ob.base == 4 || ob.mapq < 20 || ob.read >= w.size()) continue;
                const bool endo = w[ob.read] >= 0.5f;
                const char g = endo ? gE[x] : cseq[x];
                if (g != 'A' && g != 'C' && g != 'G' && g != 'T') continue;
                const char gs = ob.rev ? comp(g) : g;                 // genome base in sequencing orientation
                const int gi[2] = {0, endo ? 1 : 2};
                for (int k = 0; k < 2; ++k) {
                    Cnt &c = grp[gi[k]];
                    if (ob.d5 < L && gs == 'C') { c.n5[ob.d5] += 1; if (ob.base == 3) c.s5[ob.d5] += 1; }
                    if (ob.d3 < L && gs == 'G') { c.n3g[ob.d3] += 1; if (ob.base == 0) c.s3g[ob.d3] += 1; }
                    if (ob.d3 < L && gs == 'C') { c.n3c[ob.d3] += 1; if (ob.base == 3) c.s3c[ob.d3] += 1; }
                }
            }
        {
            ofstream df(o.out + "_damage_by_group.tsv");
            df << "# damage by distance from the read end, each read against the genome it belongs to (responsibility >= 0.5: endogenous genome, else contaminant genome); the 'all' group is both together\n";
            df << "group\tcurve\tdistance\tsites\tsubstitutions\trate\n";
            const char *gname[3] = {"all_reads", "endogenous_reads", "contaminant_reads"};
            for (int g = 0; g < 3; ++g)
                for (int dd = 0; dd < L; ++dd) {
                    const Cnt &c = grp[g];
                    auto row = [&](const char *curve, double n, double sb) { df << gname[g] << '\t' << curve << '\t' << dd << '\t' << (long) n << '\t' << (long) sb << '\t' << (n > 0 ? sb / n : NAN) << '\n'; };
                    row("5p_CT", c.n5[dd], c.s5[dd]); row("3p_GA", c.n3g[dd], c.s3g[dd]); row("3p_CT", c.n3c[dd], c.s3c[dd]);
                }
        }
        std::map<int, array<double, 5>> hist;                         // length -> all, endogenous (>= 0.5), contaminant, endogenous weighted, contaminant weighted
        for (size_t j = 0; j < w.size() && j < pu.reads.size(); ++j) {
            auto &h = hist[(int) pu.reads[j].length];
            h[0] += 1; (w[j] >= 0.5f ? h[1] : h[2]) += 1; h[3] += w[j]; h[4] += 1.0 - w[j];
        }
        ofstream lf(o.out + "_fragment_lengths.tsv");
        lf << "# fragment (insert) length = aligned read length after trimming/merging; endogenous / contaminant = responsibility >= 0.5 / < 0.5 in the final mixture, *_weighted = sum of the responsibilities\n";
        lf << "length\tall_reads\tendogenous_reads\tcontaminant_reads\tendogenous_weighted\tcontaminant_weighted\n";
        for (const auto &kv : hist) lf << kv.first << '\t' << (long) kv.second[0] << '\t' << (long) kv.second[1] << '\t' << (long) kv.second[2] << '\t' << setprecision(4) << kv.second[3] << '\t' << kv.second[4] << '\n';
    }
    double se = 0, sc = 0, le = 0, lc = 0;
    for (size_t j = 0; j < w.size(); ++j) { const double len = pu.reads[j].length; se += w[j]; sc += 1 - w[j]; le += w[j] * len; lc += (1 - w[j]) * len; }
    double Le = se > 0 ? le / se : 0, Lc = sc > 0 ? lc / sc : 0;
    if (O.best.mean_len_endo > 0 && O.best.mean_len_cont > 0) { Le = O.best.mean_len_endo; Lc = O.best.mean_len_cont; }   // responsibilities from the mixture
    vector<double> cread, cnuc;
    for (double pi : O.best.pi_draws) {
        const double c = 1.0 - pi;
        cread.push_back(c);
        cnuc.push_back(Le > 0 && Lc > 0 ? c * Lc / (c * Lc + (1 - c) * Le) : c);
    }
    sort(cread.begin(), cread.end()); sort(cnuc.begin(), cnuc.end());
    // Not detectable: a clean sample (small upper limit) is reported as 0 with the one-sided 95 % upper limit instead of a positive-biased point
    // estimate. If the upper limit is large the data cannot tell (e.g. almost no ancient reads): the posterior median and 95 % interval of the
    // fraction are still reported, so that every run returns an estimate, and estimate_quality says how far it can be trusted:
    //   detected        the two-genome model is supported (gain >= MIN_DETECTION_GAIN, enough reads and columns); the estimate and its interval are the result
    //   not_detectable  no contamination found and a small upper limit: 0 with the one-sided 95 % upper limit in hi95
    //   weak_evidence   no verdict, but the pile (or the sampler) gives a fraction; conditioned on the best pair of genomes, so the interval is too narrow
    //   no_information  the pile has no usable column: the posterior is the flat prior (50 % [2.5, 97.5]); the estimate carries no information
    struct Rep { double med, lo, hi; const char *quality; };
    auto rep = [&](const vector<double> &v) -> Rep {
        // sampler only (no pile verdict): the sampler's median and 95 % interval, weak_evidence
        if (O.sampler_only) return Rep{quantile_sorted(v, 0.5), quantile_sorted(v, 0.025), quantile_sorted(v, 0.975), "weak_evidence"};
        // roles uncertain (role check): the estimate depends on which genome is the ancient one, so no verdict either
        if (O.role_uncertain) return Rep{quantile_sorted(v, 0.5), quantile_sorted(v, 0.025), quantile_sorted(v, 0.975), "weak_evidence"};
        if (O.detected) return Rep{quantile_sorted(v, 0.5), quantile_sorted(v, 0.025), quantile_sorted(v, 0.975), "detected"};
        const double up = quantile_sorted(v, 0.95);
        // a single genome without deamination is as likely to be a modern sample (or a UDG-treated ancient one): no verdict on the contamination then
        if (up <= 0.2 && C.damage.detected) return Rep{0.0, 0.0, up, "not_detectable"};
        return Rep{quantile_sorted(v, 0.5), quantile_sorted(v, 0.025), quantile_sorted(v, 0.975), O.flat_pile ? "no_information" : "weak_evidence"};
    };
    const Rep rr = rep(cread), rn = rep(cnuc);
    // the estimate with the roles swapped (only when the roles are uncertain): the reported contaminant genome is then the ancient one
    Rep ro{NAN, NAN, NAN, "NA"}, rno{NAN, NAN, NAN, "NA"};
    if (O.role_uncertain && !O.other_draws.empty()) {
        vector<double> oread, onuc;
        const double Leo = O.other_len_e, Lco = O.other_len_c;
        for (double pi : O.other_draws) { const double c = 1.0 - pi; oread.push_back(c); onuc.push_back(Leo > 0 && Lco > 0 ? c * Lco / (c * Lco + (1 - c) * Leo) : c); }
        sort(oread.begin(), oread.end()); sort(onuc.begin(), onuc.end());
        ro = Rep{quantile_sorted(oread, 0.5), quantile_sorted(oread, 0.025), quantile_sorted(oread, 0.975), "weak_evidence"};
        rno = Rep{quantile_sorted(onuc, 0.5), quantile_sorted(onuc, 0.025), quantile_sorted(onuc, 0.975), "weak_evidence"};
    }
    {
        ofstream f(o.out + "_contamination.tsv");
        f << "quantity\testimate\tlo95\thi95\n" << setprecision(5);
        auto na = [](double v) { ostringstream t; if (std::isfinite(v)) t << setprecision(5) << v; else t << "NA"; return t.str(); };
        f << "contamination_fraction_of_reads\t" << na(rr.med) << '\t' << na(rr.lo) << '\t' << na(rr.hi) << '\n';
        f << "contamination_fraction_of_nucleotides\t" << na(rn.med) << '\t' << na(rn.lo) << '\t' << na(rn.hi) << '\n';
        f << "estimate_quality_reads\t" << rr.quality << "\t.\t.\n" << "estimate_quality_nucleotides\t" << rn.quality << "\t.\t.\n";
        f << "mean_length_endogenous\t" << Le << "\t.\t.\n" << "mean_length_contaminant\t" << Lc << "\t.\t.\n";
        f << "endogenous_source\t" << endo_name << "\t.\t.\n" << "contaminant_source\t" << cont_name << "\t.\t.\n";
        f << "model_preferred\t" << O.best.label << "\t.\t.\n" << "model_weight\t" << O.weight << "\t.\t.\n" << "delta_logL\t" << O.delta_loglik << "\t.\t.\n"
          << "delta_DIC\t" << O.delta_dic << "\t.\t.\n" << "source_selection\t" << (O.pile ? "pile" : "sampler") << "\t.\t.\n"
          << "contamination_detected\t" << (O.detected ? (O.role_uncertain ? "yes (two genomes are present; which one is endogenous is uncertain: see roles_uncertain)" : "yes") : (string(rr.quality) == "not_detectable" ? "no (estimate 0, upper limit in hi95)" : "no (no verdict, see estimate_quality)")) << "\t.\t.\n";
        f << "role_check\t" << O.role_check << "\t.\t.\n";
        f << "roles_uncertain\t" << (O.role_uncertain ? "yes (the estimate above assumes " + endo_name + " is endogenous; with " + cont_name + " endogenous see the _other_role rows, best genome pair only)" : string("no")) << "\t.\t.\n";
        if (O.role_uncertain) {
            f << "contamination_fraction_of_reads_other_role\t" << na(ro.med) << '\t' << na(ro.lo) << '\t' << na(ro.hi) << '\n';
            f << "contamination_fraction_of_nucleotides_other_role\t" << na(rno.med) << '\t' << na(rno.lo) << '\t' << na(rno.hi) << '\n';
            f << "endogenous_source_other_role\t" << cont_name << "\t.\t.\n" << "contaminant_source_other_role\t" << endo_name << "\t.\t.\n";
        }
    }
    {
        ostringstream ss;
        auto pc = [&](double v) { ostringstream t; if (std::isfinite(v)) t << fixed << setprecision(1) << 100 * v << "%"; else t << "undetermined"; return t.str(); };
        ss << fixed << setprecision(1) << "contamination: " << pc(rr.med) << " of reads [" << 100 * rr.lo << "," << 100 * rr.hi << "], " << pc(rn.med) << " of nucleotides [" << 100 * rn.lo << ","
           << 100 * rn.hi << "]" << (O.role_uncertain ? "  (weak_evidence: ROLES UNCERTAIN, see the next line)" : O.detected ? "" : (string(rr.quality) == "not_detectable" ? "  (not detectable: one-sided upper limit)" : "  (" + string(rr.quality) + ": no contamination verdict, indicative only)"))
           << "  (endogenous " << endo_name << ", contaminant " << cont_name << ")";
        if (O.role_uncertain)
            ss << "\n[ajvar] ROLES UNCERTAIN (role check " << O.role_check << ", P(endogenous reads more deaminated) = " << setprecision(3) << O.rc_prob << setprecision(1) << "): if " << cont_name << " is the endogenous genome instead, contamination is " << pc(ro.med) << " of reads ["
               << 100 * ro.lo << "," << 100 * ro.hi << "], " << pc(rno.med) << " of nucleotides [" << 100 * rno.lo << "," << 100 * rno.hi << "]";
        logmsg(ss.str());
    }

    // development aid: AJVAR_DEBUG_COLS="520,530" dumps the pileup at those (1-based) columns (as aligned here, and again after the indel re-layout below)
    auto debug_cols = [&](const char *what, const string &cs_seq) {
        const char *dc = getenv("AJVAR_DEBUG_COLS");
        if (!dc) return;
        stringstream cs(dc); string tok;
        while (getline(cs, tok, ',')) {
            const int x = stoi(tok) - 1;
            if (x < 0 || x >= frame.ncols) continue;
            cerr << "[ajvar-debug] " << what << "column " << x + 1 << " ref=" << frame.reference_seq[x] << " cont=" << cs_seq[x] << " depth=" << pu.cols[x].size() << " insertions=" << pu.ins[x].size() << "\n";
            for (const auto &ob : pu.cols[x])
                cerr << "    read " << ob.read << " base=" << "ACGT-"[ob.base] << " rev=" << (int) ob.rev << " q=" << (int) ob.qual << " mapq=" << (int) ob.mapq
                     << " d5=" << ob.d5 << " d3=" << ob.d3 << " w=" << w[ob.read] << " len=" << pu.reads[ob.read].length << "\n";
            for (const auto &in : pu.ins[x]) cerr << "    insertion read " << in.read << " seq=" << in.seq << "\n";
        }
    };
    debug_cols("", cseq);

    // machine-readable summary of the whole run (read by the benchmark collector)
    auto write_summary = [&](const string &cons_note) {
        ofstream sm(o.out + "_summary.tsv");
        auto kv = [&](const string &k, const string &v) { sm << k << '\t' << v << '\n'; };
        auto num = [&](double v) { ostringstream t; t << setprecision(6) << v; return t.str(); };
        kv("status", "ok");
        kv("reads_total", to_string(C.n_reads_total)); kv("reads_used", to_string(C.n_reads_used)); kv("reads_unmapped", to_string(C.n_reads_unmapped));
        kv("model_preferred", string(1, O.best.label)); kv("model_weight", num(O.weight)); kv("delta_DIC", num(O.delta_dic));
        kv("endogenous_source", endo_name); kv("contaminant_source", cont_name);
        auto num_na = [&](double v) { return std::isfinite(v) ? num(v) : string("NA"); };
        kv("contamination_reads", num_na(rr.med)); kv("contamination_reads_lo95", num(rr.lo)); kv("contamination_reads_hi95", num(rr.hi));
        kv("contamination_nucleotides", num_na(rn.med)); kv("contamination_nucleotides_lo95", num(rn.lo)); kv("contamination_nucleotides_hi95", num(rn.hi));
        kv("estimate_quality_reads", rr.quality); kv("estimate_quality_nucleotides", rn.quality);
        kv("mean_length_endogenous", num(Le)); kv("mean_length_contaminant", num(Lc));
        kv("source_selection", O.pile ? "pile" : "sampler"); kv("contamination_detected", O.detected ? "yes" : "no");
        if (O.pile) { kv("pile_logL_genome1_ancient", num(O.pile_ll1)); kv("pile_logL_genome2_ancient", num(O.pile_ll2)); kv("pile_gain_logL", num(O.pile_gain)); kv("minor_genome_reads", to_string(O.minor_reads)); kv("minor_genome_supported_columns", to_string(O.minor_cols)); kv("minor_genome_windows", to_string(O.minor_windows));
                      kv("pile_informative_reads", to_string(O.pile_reads)); kv("pile_differing_columns", to_string(O.pile_cols)); kv("pile_genomes", O.pile_g1 + "," + O.pile_g2); }
        kv("library", C.damage.library); kv("damage_detected", C.damage.detected ? "yes" : "no");
        kv("damage_5p_terminal", num(C.damage.ct5.A)); kv("damage_3p_terminal", num(C.damage.three().A));
        kv("rpvg_endogenous_fraction", num(C.rpvg_props.empty() ? NAN : C.rpvg_props[O.best.endo_source]));
        kv("rhat_logL", num(O.best.rhat_ll)); kv("rhat_fraction", num(O.best.rhat_pi)); kv("chains_ok", to_string(O.best.chains_ok)); kv("chains_kept", to_string(O.best.chains_kept));
        kv("delta_loglik", num(O.delta_loglik)); kv("sampler_fraction", num(O.best.pi_mcmc_median)); kv("fragment_lengths_separated", O.best.mix_len_used ? "yes" : "no");
        kv("contaminant_search", C.scan_done ? "panel_scan" : "rpvg");
        if (C.scan_done) {
            kv("search_reason", C.scan_reason); kv("search_candidate", C.scan_candidate); kv("search_delta_loglik", num(C.scan_delta_ll));
            kv("search_detected", C.scan_detected ? "yes" : "no"); kv("search_panel_size", to_string(C.scan_panel_size));
        }
        kv("source_tree_distance", num(O.source_distance)); kv("contamination_from_search", O.scan_posterior ? "yes" : "no");
        kv("pileup_mean_depth", num((double) pu.n_obs / max<int>(1, frame.ncols)));
        kv("consensus", cons_note);
        // k = 1 / k = 2 likelihood report (see <out>_k_models.tsv); appended after the existing keys
        // (log-likelihoods with 12 significant digits; fraction_second_class_* are mixture weights, NOT contamination estimates)
        const KReport &K = O.kr;
        auto ll12 = [](double v) { if (!std::isfinite(v)) return string("NA"); ostringstream t; t << setprecision(12) << v; return t.str(); };
        kv("k1_genome", K.k1_genome); kv("logL_k1", ll12(K.ll_k1)); kv("logL_k2_same_genome", ll12(K.ll_same));
        kv("logL_k2_k1genome_ancient", ll12(K.ll_a)); kv("k2_k1genome_ancient_partner", K.partner_cont); kv("fraction_second_class_k2_k1genome_ancient", num_na(K.frac_a));
        kv("logL_k2_k1genome_contaminant", ll12(K.ll_b)); kv("k2_k1genome_contaminant_partner", K.partner_anc); kv("fraction_second_class_k2_k1genome_contaminant", num_na(K.frac_b));
        kv("logL_ajvar_pair_genome1_ancient", ll12(K.ll_pair1)); kv("logL_ajvar_pair_genome2_ancient", ll12(K.ll_pair2));
        kv("fraction_second_class_ajvar_pair_genome1_ancient", num_na(K.frac_pair1)); kv("fraction_second_class_ajvar_pair_genome2_ancient", num_na(K.frac_pair2));
        kv("ajvar_pair_genomes", K.pair_genomes);
        kv("sampler_logL_k1", ll12(K.s_k1)); kv("sampler_logL_k2_A", ll12(K.s_A)); kv("sampler_logL_k2_B", ll12(K.s_B));
        // length-conditional values (see the header of <out>_k_models.tsv); appended after the existing keys
        kv("logL_lencond_k1", ll12(K.lc_k1)); kv("logL_lencond_k2_same_genome", ll12(K.lc_same));
        kv("logL_lencond_k2_k1genome_ancient", ll12(K.lc_a)); kv("logL_lencond_k2_k1genome_contaminant", ll12(K.lc_b));
        kv("logL_lencond_ajvar_pair_genome1_ancient", ll12(K.lc_pair1)); kv("logL_lencond_ajvar_pair_genome2_ancient", ll12(K.lc_pair2));
        kv("length_slope_b_k2_same_genome", num_na(K.b_same));
        // role check (role_damage_check); appended after the existing keys
        kv("role_check", O.role_check); kv("role_check_prob", num_na(O.rc_prob)); kv("role_check_prob_ratio", num_na(O.rc_prob_ratio));
        kv("role_check_reads_endogenous", to_string(O.rc_reads_anc)); kv("role_check_deaminated_endogenous", to_string(O.rc_hit_anc) + "/" + to_string(O.rc_ev_anc));
        kv("role_check_reads_contaminant", to_string(O.rc_reads_mod)); kv("role_check_deaminated_contaminant", to_string(O.rc_hit_mod) + "/" + to_string(O.rc_ev_mod));
        kv("roles_uncertain", O.role_uncertain ? "yes" : "no");
        kv("contamination_reads_other_role", num_na(ro.med)); kv("contamination_reads_other_role_lo95", num_na(ro.lo)); kv("contamination_reads_other_role_hi95", num_na(ro.hi));
        kv("contamination_nucleotides_other_role", num_na(rno.med)); kv("contamination_nucleotides_other_role_lo95", num_na(rno.lo)); kv("contamination_nucleotides_other_role_hi95", num_na(rno.hi));
        kv("endogenous_source_other_role", O.role_uncertain ? cont_name : string("NA"));
        // options of the run that change the candidates or the likelihood (2026-12-14): any / modern / archaic, any / present_day, on / off
        kv("candidates_endogenous", C.endo_restriction); kv("candidates_contaminant", C.cont_restriction);
        kv("archaic_clade", restricted(C) && C.archaic_root >= 0 ? node_label_of(C, C.archaic_root) : string("NA"));
        kv("fragment_length_term", o.length_term ? "on" : "off");
    };
    if (o.replicates == 0) {
        write_summary("skipped");
        logmsg("replicates = 0: consensus skipped");
        return;
    }

    // One indel layout for every read: within windows with indel evidence, the reads (and the two haplotype priors) are placed on the columns by
    // their sequence, not by the graph path they were aligned to (see harmonize_indel_layout). Without it, reads of one sequence that took
    // different paths put the same base on neighboring columns and the per-column calls could add a base that no read carries (rCRS 192.1,
    // the AC repeat at 513). Done here, after every estimate: only the consensus uses the re-laid pileup.
    {
        string eseq = path_column_sequence(d.graph, frame, endo_name, '-'), cseq_l = path_column_sequence(d.graph, frame, cont_name, '-');
        const IndelLayoutStats ls = harmonize_indel_layout(pu, {&eseq, &cseq_l});
        M.endo_prior_seq = eseq;                                              // '-' and 'N' both mean no preference here ...
        M.cont_prior = contaminant_prior_from_sequence(cseq_l, 0.02);         // ... and the gap allele here, as before
        ostringstream ss;
        ss << "indel layout: " << ls.windows << " windows with indel evidence, " << ls.windows_changed << " re-laid (" << ls.reads_changed << " reads), "
           << ls.windows_split << " longer than 120 columns split at a higher evidence threshold, " << ls.windows_too_long << " longer than 120 columns left as aligned";
        logmsg(ss.str());
        debug_cols("re-laid ", cseq_l);
    }

    // independent replicates: each draws the contamination rate and the damage profile from their posteriors
    const unsigned R = o.replicates;
    vector<ReplicateCall> reps(R);
    const size_t ndraw_dmg = max<size_t>(1, C.damage.ct5.draws.size());
    const unsigned long long base_seed = C.rng();
    logmsg("calling " + to_string(R) + " endogenous-genome replicates (" + to_string(o.threads) + " threads) ...");
#ifdef AJVAR_DEBUG_HOOKS
    if (getenv("AJVAR_DEBUG_TIMING")) cerr << "[ajvar-debug] replicates start at " << secs(T0) << " s\n";
#endif
    // Each replicate's inputs (its fraction draw and damage bootstrap draw) come from its own generator; call_replicate is a deterministic function of
    // them. The inputs are drawn first, replicates with the same inputs are called once and copied.
    vector<double> rpi(R);
    vector<long> src(R);
    {
        std::map<pair<double, int>, long> first;
        for (long r = 0; r < (long) R; ++r) {
            std::mt19937_64 rr(base_seed + 7919ULL * (unsigned long long) r);
            double pi = pi_med;
            if (!O.best.pi_draws.empty()) pi = O.best.pi_draws[std::uniform_int_distribution<size_t>(0, O.best.pi_draws.size() - 1)(rr)];
            pi = min(0.99, max(0.01, pi));
            rpi[r] = pi;
            src[r] = first.emplace(make_pair(pi, (int) (r % ndraw_dmg)), r).first->second;
        }
    }
    vector<long> uniq;
    for (long r = 0; r < (long) R; ++r) if (src[r] == r) uniq.push_back(r);
    const ReplicatePrep prep = prepare_replicates(M);
    #pragma omp parallel for num_threads(o.threads) schedule(dynamic, 1)
    for (long u = 0; u < (long) uniq.size(); ++u) {
        const long r = uniq[u];
        std::mt19937_64 rr(base_seed + 7919ULL * (unsigned long long) r);      // unused by call_replicate (kept for its signature)
        reps[r] = call_replicate(M, rpi[r], (int) (r % ndraw_dmg), rr, &prep);
    }
    for (long r = 0; r < (long) R; ++r) if (src[r] != r) reps[r] = reps[src[r]];
#ifdef AJVAR_DEBUG_HOOKS
    const bool dbg_t = getenv("AJVAR_DEBUG_TIMING") != nullptr;      // development aid: step times of the consensus stage on stderr
#else
    constexpr bool dbg_t = false;
#endif
    if (dbg_t) cerr << "[ajvar-debug] replicates called: " << uniq.size() << " distinct of " << R << " at " << secs(T0) << " s\n";
    write_replicates(o.out + "_replicates.txt.gz", frame, reps);
    if (dbg_t) cerr << "[ajvar-debug] replicates written at " << secs(T0) << " s\n";

    ConsConsOptions co;
    co.out = o.out + "_endogenous";
    co.name = "ajvar_endogenous";
    ConsConsSummary S; string err;
    if (!run_conscons(o.out + "_replicates.txt.gz", co, S, err)) throw runtime_error("[ajvar] consensus of consensuses failed: " + err);
    if (dbg_t) cerr << "[ajvar-debug] conscons done at " << secs(T0) << " s\n";
    ostringstream ss;
    ss << "consensus of " << S.replicates << " replicates done in " << fixed << setprecision(1) << secs(T0) << " s:";
    for (size_t t = 0; t < co.thresholds.size(); ++t) ss << "  PHRED>=" << (int) co.thresholds[t] << ": " << S.called_bases[t] << " bases, " << S.masked_bases[t] << " N";
    logmsg(ss.str());
    {
        ostringstream cn;
        cn << S.replicates << " replicates";
        for (size_t t = 0; t < co.thresholds.size(); ++t) cn << "; q" << (int) co.thresholds[t] << " called=" << S.called_bases[t] << " masked=" << S.masked_bases[t];
        write_summary(cn.str());
    }
}

} // namespace ajvar_

// ------------------------------------------------------------------------------------------------ Ajvar class
Ajvar::Ajvar() {}
Ajvar::~Ajvar() {}

string Ajvar::usage() const {
    stringstream u;
    u << "Usage: vgan ajvar [options]\n\n"
      << "Contamination estimate and endogenous genome inference for ancient hominin mtDNA.\n"
      << "Reads (FASTQ or pre-mapped GAM) are mapped to the mtDNA pangenome, split into an endogenous (ancient,\n"
      << "deaminated) and a contaminant (modern) source, and the endogenous genome is called with its uncertainty.\n\n"
      << "Input:\n"
      << "\t-fq1 [STR]\t\tFASTQ input (single-end, or first mate)\n"
      << "\t-fq2 [STR]\t\tFASTQ second mate\n"
      << "\t-i\t\t\tFASTQ (-fq1) is interleaved\n"
      << "\t-g [STR]\t\tpre-mapped GAM from the TrailMix graph (skips mapping)\n"
      << "Output:\n"
      << "\t-o [STR]\t\toutput prefix (default: ajvar_out)\n"
      << "General:\n"
      << "\t-t [INT]\t\tthreads (default: 1)\n"
      << "\t-z [DIR]\t\ttemporary directory (default: <prefix>_tmp, removed at the end)\n"
      << "\t--keep-tmp\t\tkeep the temporary directory\n"
      << "\t--ajvardb [DIR]\t\tajvar database directory (default: ../share/vgan/ajvardb/; --tm-files is accepted as an alias)\n"
      << "\t--dbprefix [STR]\tgraph file prefix (default: graph)\n"
      << "\t--library [STR]\t\tdouble | single | auto (default: auto) deamination pattern of the library\n"
      << "\t--min-len [INT]\t\tdiscard reads shorter than this (default: 20)\n"
      << "\t-v\t\t\tverbose\n"
      << "MCMC:\n"
      << "\t--chains [INT]\t\tchains per model (default: 4)\n"
      << "\t--iter [INT]\t\titerations per chain (default: 6000)\n"
      << "\t--burnin [INT]\t\tburn-in iterations (default: 2000)\n"
      << "\t--depth [INT]\t\ttree depth that bounds the search space (default: 10)\n"
      << "\t--no-mcmc\t\tskip the MCMC placement models (roles, fraction and placements from the pile only; much faster)\n"
      << "\t--no-k1-model\t\tdo not run the one-source sampler model K (k = 1) reported in <prefix>_k_models.tsv (MCMC mode only)\n"
      << "Second-genome search (when RPVG's k=2 pair is one haplotype or two near-identical ones):\n"
      << "\t--candidate-search [STR]\texhaustive | spread | spread-all (default: exhaustive = every tree node; spread = N evenly spaced leaves per role, see --spread-leaves)\n"
      << "\t--spread-leaves [INT]\tleaves per role for the spread search (default: 16)\n"
      << "\t--no-rpvg-k1\t\tspread search: take the anchor from the k=2 pair instead of running RPVG with k=1\n"
      << "\t--no-role-damage\t\tdo not use the terminal damage of every read to decide which genome is ancient (default: used; a small ancient fraction cannot explain a high overall damage)\n"
      << "\t--role-damage\t\tthe default, accepted for explicitness\n"
      << "Candidate restrictions (default: every tree node can be either genome):\n"
      << "\t--present-day-contaminant\tthe contaminant must be a present-day human node (not in the archaic clade, not an ancestor of the human/archaic split)\n"
      << "\t--sample-species [STR]\tmodern | archaic | any (default: any): the endogenous genome must be a present-day human node / in the archaic clade\n"
      << "\t--archaic-clade [STR]\troot node of the archaic clade (default: the MRCA of the archaic anchor genomes, Node6213 in ajvardb)\n"
      << "Model:\n"
      << "\t--modern-damage [FLOAT]\tdeamination of the modern source as a fraction of the endogenous one (default: 0.02)\n"
      << "\t--no-length-term\tno fragment-length term in the mixture likelihood of the estimate (ablation; default: used)\n"
      << "Consensus:\n"
      << "\t--endo-prior-odds [FLOAT]\tprior odds of the placed endogenous haplotype's base against each other base (default: 3; 1 = flat)\n"
      << "\t--replicates [INT]\tindependent endogenous-genome inferences (default: 1000)\n"
      << "\t--seed [INT]\t\trandom seed for the consensus replicates and the MCMC chains (default: random)\n"
      << "Debugging:\n"
      << "\t--stop-after [STR]\tsetup | map | rpvg | damage | models | consensus\n";
    return u.str();
}

const int Ajvar::run(int argc, char *argv[], const string &cwdProg) {
    using namespace ajvar_;
    if (argc >= 4 && string(argv[1]) == "--internal-rpvg") return rpvg_main(argc - 2, argv + 2);     // child of run_rpvg_k1: RPVG in a fresh process (argv[2] = program name of its argument list)
    Options o;
    auto need = [&](int i) -> string {
        if (i + 1 >= argc) throw runtime_error(string("[ajvar] option ") + argv[i] + " needs a value");
        return string(argv[i + 1]);
    };
    for (int i = 1; i < argc; ++i) {
        const string a = argv[i];
        if (a == "-fq1") { o.fq1 = need(i); ++i; }
        else if (a == "-fq2") { o.fq2 = need(i); ++i; }
        else if (a == "-i") { o.interleaved = true; }
        else if (a == "-g") { o.gam = need(i); ++i; }
        else if (a == "-o") { o.out = need(i); ++i; }
        else if (a == "-t") { o.threads = max(1, stoi(need(i))); ++i; }
        else if (a == "-z") { o.tmp_dir = need(i); ++i; }
        else if (a == "--keep-tmp") { o.keep_tmp = true; }
        else if (a == "--ajvardb" || a == "--tm-files") { o.tm_dir = need(i); ++i; }
        else if (a == "--dbprefix") { o.graph_prefix = need(i); ++i; }
        else if (a == "--library") { o.library = need(i); ++i; }
        else if (a == "--min-len") { o.min_len = stoul(need(i)); ++i; }
        else if (a == "--chains") { o.chains = stoul(need(i)); ++i; }
        else if (a == "--iter") { o.iter = stoi(need(i)); ++i; }
        else if (a == "--burnin") { o.burnin = stoi(need(i)); ++i; }
        else if (a == "--depth") { o.depth = stoi(need(i)); ++i; }
        else if (a == "--modern-damage") { o.modern_damage = stod(need(i)); ++i; }
        else if (a == "--replicates") { o.replicates = stoul(need(i)); ++i; }
        else if (a == "--seed") { o.seed = stoull(need(i)); ++i; }
        else if (a == "--stop-after") { o.stop_after = parse_stage(need(i)); ++i; }
        else if (a == "--debug-sources") { o.debug_sources = need(i); ++i; }
        else if (a == "--debug-pi") { o.debug_pi = stod(need(i)); ++i; }
        else if (a == "--no-mcmc") { o.no_mcmc = true; }
        else if (a == "--no-k1-model") { o.k1_model = false; }
        else if (a == "--candidate-search") { o.candidate_search = need(i); ++i; }
        else if (a == "--spread-leaves") { o.spread_leaves = stoul(need(i)); ++i; }
        else if (a == "--no-rpvg-k1") { o.rpvg_k1 = false; }
        else if (a == "--role-damage") { o.role_damage = true; }
        else if (a == "--no-role-damage") { o.role_damage = false; }
        else if (a == "--endo-prior-odds") { o.endo_prior_odds = stod(need(i)); ++i; }
        else if (a == "--present-day-contaminant") { o.present_day_contaminant = true; }
        else if (a == "--sample-species") { o.sample_species = need(i); ++i; }
        else if (a == "--archaic-clade") { o.archaic_clade = need(i); ++i; }
        else if (a == "--no-length-term") { o.length_term = false; }
        else if (a == "-v") { o.verbose = true; }
        else throw runtime_error("[ajvar] unknown option " + a + " (see 'vgan ajvar -h')");
    }
    if (o.fq1.empty() && o.gam.empty()) throw runtime_error("[ajvar] no input: give -fq1 (FASTQ) or -g (GAM)");
    if (!o.fq1.empty() && !o.gam.empty()) throw runtime_error("[ajvar] give either -fq1 or -g, not both");
    if (!o.fq1.empty()) require_file(o.fq1, "FASTQ input");
    if (!o.fq2.empty()) require_file(o.fq2, "second FASTQ input");
    if (!o.gam.empty()) require_file(o.gam, "GAM input");
    if (o.library != "auto" && o.library != "double" && o.library != "single") throw runtime_error("[ajvar] --library must be double, single or auto");
    if (o.burnin >= o.iter) throw runtime_error("[ajvar] --burnin must be smaller than --iter");
    if (o.chains < 2) throw runtime_error("[ajvar] --chains must be at least 2 (needed for convergence diagnostics)");
    if (o.candidate_search != "exhaustive" && o.candidate_search != "spread" && o.candidate_search != "spread-all")
        throw runtime_error("[ajvar] --candidate-search must be exhaustive, spread or spread-all");
    if (o.spread_leaves < 2) throw runtime_error("[ajvar] --spread-leaves must be at least 2");
    if (o.sample_species != "any" && o.sample_species != "modern" && o.sample_species != "archaic")
        throw runtime_error("[ajvar] --sample-species must be modern, archaic or any");

    o.tm_dir = add_slash(o.tm_dir.empty() ? std::filesystem::weakly_canonical(cwdProg + "../share/vgan/ajvardb/").string()
                                          : std::filesystem::weakly_canonical(o.tm_dir).string());
    if (o.tmp_dir.empty()) o.tmp_dir = o.out + "_tmp";
    {
        const auto parent = std::filesystem::path(o.out).parent_path();
        if (!parent.empty()) std::filesystem::create_directories(parent);
        o.tmp_dir = std::filesystem::absolute(o.tmp_dir).string();
        o.out = std::filesystem::absolute(o.out).string();
    }
    setenv("TMPDIR", o.tmp_dir.c_str(), 1);        // keep vg::temp_file and friends inside the run's directory

    if (!vg::io::register_libvg_io()) throw runtime_error("[ajvar] could not register libvg types");

    // Any failure inside the pipeline is recorded in <prefix>_summary.tsv (status=failed + the reason) so that batch runs never lose a cell silently.
    try {
    Context C;
    C.opt = o;
    C.cwdProg = cwdProg;
    C.rng.seed(o.seed != 0 ? o.seed : std::random_device{}());
    logmsg("vgan ajvar  graph=" + o.tm_dir + o.graph_prefix + "  threads=" + to_string(o.threads) + "  out=" + o.out);
    auto T0 = Clock::now();

    setup_context(C);
    setup_restrictions(C);
    if (!o.length_term) logmsg("fragment-length term of the mixture likelihood switched off (--no-length-term): the estimate uses sequence and damage only");
    if (o.stop_after == Stage::Setup) return 0;
    map_reads(C);
    if (o.stop_after == Stage::Map) return 0;

    Outcome O;
    if (o.debug_sources.empty()) {
        run_rpvg(C);
        choose_sources(C);
        if (o.stop_after == Stage::Rpvg) { logmsg("stopping after rpvg (" + to_string(secs(T0)) + " s)"); return 0; }
        estimate_overall_damage(C);
        if (o.stop_after == Stage::Damage) { logmsg("stopping after damage (" + to_string(secs(T0)) + " s)"); return 0; }
        if (C.scan_needed) discover_contaminant(C);
        O = run_models(C);
        if (O.pile) { if (!o.no_mcmc) write_placement(C, O, "_mcmc"); write_pile_placement(C, O); }     // the pile-based placement is the primary one, the sampler's is kept
        else write_placement(C, O);
    } else {
        // development shortcut: the two sources and the endogenous fraction are given, RPVG and the MCMC are skipped
        estimate_overall_damage(C);
        if (o.stop_after == Stage::Damage) return 0;
        const size_t comma = o.debug_sources.find(',');
        if (comma == string::npos) throw runtime_error("[ajvar] --debug-sources wants ENDOGENOUS,CONTAMINANT");
        auto &d = *C.dta;
        { CerrToFile quiet(o.out + "_engine.log"); AJV_CALL(C.tm, create_path_node_map, C.dta); }
        auto find_node = [&](const string &nm) -> int {
            for (const auto &kv : d.originalPathNames)
                if (kv.second == nm || kv.first == nm) { auto it = d.path_node_map.find(kv.first); if (it != d.path_node_map.end()) return it->second; }
            throw runtime_error("[ajvar] unknown source '" + nm + "'");
        };
        O.best.label = 'A';
        O.best.mode_node_endo = find_node(o.debug_sources.substr(0, comma));
        O.best.mode_node_cont = find_node(o.debug_sources.substr(comma + 1));
        O.best.pi_median = o.debug_pi;
        for (int i = 0; i < 200; ++i) O.best.pi_draws.push_back(o.debug_pi);
        O.weight = 1.0;
    }
    if (o.stop_after == Stage::Models) { logmsg("stopping after models (" + to_string(secs(T0)) + " s)"); return 0; }

    consensus_stage(C, O);
    logmsg("finished in " + to_string((int) secs(T0)) + " s; results: " + o.out + "_*");
    if (!o.keep_tmp) std::filesystem::remove_all(o.tmp_dir);
    return 0;
    } catch (const std::exception &e) {
        cerr << "[ajvar] FAILED: " << e.what() << endl;
        ofstream sm(o.out + "_summary.tsv");
        string msg = e.what();
        for (auto &ch : msg) if (ch == '\t' || ch == '\n') ch = ' ';
        sm << "status\tfailed\nmessage\t" << msg << "\n";
        return 2;
    }
}
