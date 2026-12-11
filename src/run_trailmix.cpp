#include "TrailMix.h"
#include "HaploCart.h"
#include "gam2prof.h"
#include "time.h"
#include <algorithm>
#include <functional>
#include "rpvg_main.hpp"
#include "damage.h"
#include "sys/wait.h"
#include "sys/stat.h"
#include "MCMC.h"
#include "trailmix_functions.h"
#include "precompute.h"
#ifdef AJVAR_DEBUG_HOOKS
#include "debug_score.h"
#endif
#include "writeDeconvolvedReads.h"
#include "Dup_Remover.h"

#define PRINT_KEYS(map) \
    do { \
        for (const auto& pair : map) { \
            std::cerr << pair.first << "\n"; \
        } \
    } while (0)

#define PRINTVEC(v) \
    for (int i = 0; i < v.size(); ++i) { \
        cerr << setprecision(10) << v[i] << '\t'; \
    } \
    cerr << endl << endl;

#define RPVG

#define PRINT_SET(SET) \
    do { \
        std::cerr << "Set contents:\n"; \
        for (const auto& elem : SET) { \
            std::cerr << " - " << elem << '\n'; \
        } \
    } while (0)

void Trailmix::run_mcmc(shared_ptr<Trailmix_struct>& dta) {
    string prefix = dta->TM_outputfilename;

    vector<string> rpvgarguments;
    RunTreeProportionParams params(dta->tree);
    params.chains = dta->chains;
    std::vector<std::vector<MCMCiteration>> MCMCiterationsVec(params.chains);
    MCMC mcmc;

    for (int i = dta->minid; i < dta->minid + dta->nodevector.size(); ++i) {
        vector<string> paths;
        uint64_t node = i;
        bdsg::handle_t node_handle = dta->graph.get_handle(node);
        paths = Trailmix::paths_through_node(dta->graph, node_handle);
        dta->nodepaths.emplace_back(paths);
    }

    initializeParams(params, dta);

    if (dta->gamfilename != "") {
        ifstream gam_check(dta->gamfilename);
        if (!gam_check.good()) {
            throw runtime_error("Cannot read the GAM input file " + dta->gamfilename + " (-g): it does not exist or is not readable");
        }
    }

    string first_fifo = dta->tmpdir + random_string(9);
    dta->fifo_A = first_fifo.c_str();
    mkfifo(dta->fifo_A, 0666);

    dta->pid1 = fork();

    if (dta->pid1 == -1) {
        throw runtime_error("Error in fork");
    }

    if (dta->pid1 == 0) {
        if (dta->gamfilename == "") {
            Trailmix::map_giraffe("", dta);
        } else {
            // GAM input: nothing to map, but readGAM() below reads from fifo_A and blocks
            // until a writer opens it, so pass the file through the pipe.
            ifstream gam_in(dta->gamfilename, ios::binary);
            ofstream gam_fifo(dta->fifo_A, ios::binary);
            char buf[1 << 16];
            while (gam_in.read(buf, sizeof(buf)) || gam_in.gcount() > 0) {
                gam_fifo.write(buf, gam_in.gcount());
            }
        }
        exit(0);
    }

    // Do NOT waitpid() here before reading: fifo_A is a real pipe, and the mapping
    // child (map_giraffe, whether in-process or -- as with the safari subprocess --
    // one level further removed) blocks writing to it until a reader opens the other
    // end. Read concurrently first (matching Euka::run's fifo_A / readGAM3 pattern),
    // then reap the child once the pipe is drained.
    dta->algnvector = readGAM(dta);

    int status;
    waitpid(dta->pid1, &status, 0);

    /*
    if (dta->quiet == false && dta->fastafilename == "") {
        cerr << "Removing PCR duplicates ..." << '\n';
    }
    shared_ptr<vector<bool>> thing = Dup_Remover().remove_duplicates_internal(dta->algnvector, 1, dta->quiet);

    auto& vec = *(dta->algnvector); // Access the vector object
    auto it = vec.begin();
    for (size_t i = 0; it != vec.end();) { // Use the vector's iterator and bounds
        if (!(*thing)[i]) {
            // Erase returns the iterator to the next element, so no increment in this branch
            it = vec.erase(it);
        } else {
            ++it;
            ++i; // Increment the index only when not erasing
        }
    }
    */

#ifdef RPVG
    dta->rpvg_pid = fork();

    if (dta->rpvg_pid == -1) {
        throw runtime_error("Error in RPVG fork");
    }
#endif

    if (dta->rpvg_pid == 0) {
        rpvgarguments = buildRpvgArguments(dta);
        char** rpvgargvtopass = new char*[rpvgarguments.size()];
        for (size_t i = 0; i < rpvgarguments.size(); i++) {
            rpvgargvtopass[i] = const_cast<char*>(rpvgarguments[i].c_str());
        }
#ifdef RPVG
        int retcode1 = rpvg_main(rpvgarguments.size(), rpvgargvtopass);
        rpvgarguments.clear();
        exit(0);
#endif
    }

    waitpid(dta->rpvg_pid, &status, 0);

#ifdef RPVG
    dta->rpvg_ht_pid = fork();

    if (dta->rpvg_ht_pid == -1) {
        throw runtime_error("Error in RPVG fork");
    }
#endif

    if (dta->rpvg_ht_pid == 0) {
        rpvgarguments = buildRpvgArgumentsHaplotypeTranscripts(dta);
        char** rpvgargvtopass = new char*[rpvgarguments.size()];
        for (size_t i = 0; i < rpvgarguments.size(); i++) {
            rpvgargvtopass[i] = const_cast<char*>(rpvgarguments[i].c_str());
        }
#ifdef RPVG
        int retcode1 = rpvg_main(rpvgarguments.size(), rpvgargvtopass);
        rpvgarguments.clear();
        exit(0);
#endif
    }

    waitpid(dta->rpvg_ht_pid, &status, 0);

    // cerr << "TEMPDIR: " << dta->tmpdir << endl;

#ifdef RPVG
    while ((dta->rpvg_pid = wait(&dta->rpvg_status)) > 0)
        ;
    while ((dta->rpvg_ht_pid = wait(&dta->rpvg_ht_status)) > 0)
        ;
#endif

    dta->rpvg_status = 0;
    dta->rpvg_ht_status = 0;

    if (dta->debug) {
        cerr << "Loading RPVG output" << endl;
    }

#ifdef RPVG
    // RPVG's own raw results (rpvg_hap.txt / rpvg_ht.txt) otherwise only
    // ever live in the per-run tmpdir and are lost once it's cleaned up --
    // preserve a copy next to TrailMix's own result files, using the same
    // -o prefix convention (prefix + descriptive name + .txt).
    {
        namespace fs = std::filesystem;
        const string rpvg_hap_src = dta->tmpdir + "rpvg_hap.txt";
        const string rpvg_ht_src  = dta->tmpdir + "rpvg_ht.txt";
        if (fs::exists(rpvg_hap_src)) {
            fs::copy_file(rpvg_hap_src, prefix + "RPVGHaplotypes.txt", fs::copy_options::overwrite_existing);
        }
        if (fs::exists(rpvg_ht_src)) {
            fs::copy_file(rpvg_ht_src, prefix + "RPVGHaplotypeTranscripts.txt", fs::copy_options::overwrite_existing);
        }
    }

    load_hap_combos(dta);
    load_tpms(dta);
    assert(!dta->tpms.empty());
    load_read_probs(dta);
    Trailmix::create_path_node_map(dta);

    // Convert dta->tpms to a hash table for faster lookups
    std::unordered_map<decltype(dta->tpms)::value_type::first_type, decltype(dta->tpms)::value_type::second_type> tpms_map;
    for (const auto& p : dta->tpms) {
        tpms_map[p.first] = p.second;
    }

    bool in_pruned = false;

    for (int m = 0; m < dta->path_names.size(); ++m) {
        in_pruned = false; // Reset in_pruned at the beginning of each iteration

        auto it = tpms_map.find(dta->path_names[m]);
        if (it != tpms_map.end()) {
            if (!isnan(it->second) && it->second > 1.0) {
                in_pruned = true;
            }
        }

        if (in_pruned) {
            string toadd = dta->path_names[m];
            auto initial_node = dta->tree->nodes[dta->path_node_map[toadd]];
            if (dta->depth != -1) {
                mcmc.add_nodes_at_depth(initial_node, dta->depth, dta);
                // if (initial_node->parent) {
                //     mcmc.add_nodes_at_depth(initial_node->parent, dta->depth, dta);
                // }
            }
            // std::cerr << "Inserting '" << dta->path_names[m] << "' into in_pruned_set as its TPM is valid and greater than 1." << std::endl;
        }
    }
#endif

    if (dta->debug) {
        cerr << "Number of hap combos: " << dta->hap_combos.size() << endl;
    }

    cerr << "Precomputing..." << endl;
    auto gam = precompute_GAM_trailmix(dta);
#ifdef AJVAR_DEBUG_HOOKS
    if (std::getenv("AJVAR_DEBUG_SCORE_STATES")) {   // verification harness (debug_score.h)
        RunTreeProportionParams dparams(dta->tree);
        initializeParams(dparams, dta);
        dparams.align = gam;
        const char *po = std::getenv("AJVAR_DEBUG_SCORE_OUT");
        dbg_score_states(dta, dparams, string(po ? po : prefix.c_str()) + "_trailmix", [](size_t, const DbgState &, FILE *) {});
    }
#endif
    cerr << "Done with precomputations" << endl;

    double max_posterior = -1.0; // Start with a very low value; assuming posterior probabilities are non-negative
    vector<int> sigNodes;

    vector<spidir::Node*> max_single_combo; // This will store the combo with the highest posterior

    for (auto& combo : dta->hap_combos) {
        vector<spidir::Node*> single_combo;
        double current_posterior = -1.0;
        bool invalidCombo = false;

        std::unordered_set<std::string> seen_elements;

        for (size_t i = 0; i < combo.size(); ++i) {
            // Check for duplicates
            if (seen_elements.find(combo[i]) != seen_elements.end()) {
                invalidCombo = true;
                break; // Break out of loop if duplicate found
            }

            if (i < combo.size() - 2) {
                modifyPathNameInPlace(dta, combo[i]);
                auto found_itr = find(dta->path_names.begin(), dta->path_names.end(), combo[i]);

                if (found_itr == dta->path_names.end()) {
                    std::cerr << "Path not found: " << combo[i] << std::endl;
                    invalidCombo = true;
                    break;
                } else {
                    single_combo.emplace_back(dta->tree->nodes[dta->path_node_map[combo[i]]]);
                }
            } else if (i == combo.size() - 1) {
                current_posterior = stod(combo[i]);
            }
        }

        if (invalidCombo) {
            // cerr << "Invalid combo, continuing" << endl;
            continue; // Skip the current combo and move on to the next one
        }

        // cerr << "CURRENT POSTERIOR: " << current_posterior << endl;
        // If current_posterior is the new max, store the current combo
        if (current_posterior > max_posterior) {
            max_posterior = current_posterior;
            max_single_combo = single_combo;
        }
    }

    for (auto& node : max_single_combo) {
        cerr << "SIGNATURE NODE: " << dta->originalPathNames[node->longname] << endl;
        sigNodes.emplace_back(node->name);
    }

    if (!sigNodes.empty()) {
        vector<string> topass;
        for (auto& node : max_single_combo) {
            topass.emplace_back(node->longname);
        }

        if (dta->randStart) {
            dta->seed = std::vector<double>(dta->k, 1.0 / dta->k);
        } else {
            Trailmix::get_seed_source_estimates(dta, topass);
        }
    }

    if (!sigNodes.empty()) {
        if (dta->randStart) {
            std::random_device rd;  // Random number generator
            std::mt19937 gen(rd()); // Seed the generator
            std::uniform_int_distribution distrib(0, dta->tree->nodes.size() - 1);

            params.sources.resize(dta->k); // Resize vector to hold k elements
            for (int i = 0; i < dta->k; ++i) {
                params.sources[i] = distrib(gen); // Assign random number within the range
            }
        } else {
            params.sources = sigNodes;
        }
    } else {
        std::random_device rd;  // Random number generator
        std::mt19937 gen(rd()); // Seed the generator
        std::uniform_int_distribution distrib(0, dta->tree->nodes.size() - 1);

        params.sources.resize(dta->k); // Resize vector to hold k elements
        for (int i = 0; i < dta->k; ++i) {
            params.sources[i] = distrib(gen); // Assign random number within the range
        }
    }

    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    // This map will store the vectors of statistics for all chains, with branch names as keys
    unordered_map<string, vector<vector<vector<double>>>> branchStatsMap;
    vector<double> chainLogLikes;

    // Open diagnostics file for this chain
    std::ofstream diagnostics;
    std::string filename = prefix + "Diagnostics.txt";

    // Check if file exists
    bool file_exists = std::filesystem::exists(filename);

    // Open file in append mode
    diagnostics.open(filename, std::ios_base::app);

    // Write header only if file is newly created
    if (!file_exists) {
        diagnostics << "Source\tProportion Rhat\tBranch Placement Rhat" << std::endl;
    }

    for (unsigned int chain = 0; chain < params.chains; ++chain) {
        initializeParams(params, dta);
        cerr << "On chain: " << chain + 1 << "  out of " << params.chains << endl;
        params.probMatrix = convertMapsToVector(gam);
        params.align = gam;
        std::vector<MCMCiteration> chainiter = move(mcmc.run_tree_proportion(params, MCMCiterationsVec[chain], dta->graph, dta->nodepaths,
                                                                             dta->TM_outputfilename, dta, true, chain));

        // Process the MCMC iterations to get the statistics map for this chain
        pair<unordered_map<string, vector<vector<double>>>, double> intermStatsMapPair =
            move(mcmc.processMCMCiterations(dta, chainiter, dta->k, prefix, chain, dta->tree, dta->n_leaves));

        auto& intermStatsMap = intermStatsMapPair.first;
        chainLogLikes.emplace_back(intermStatsMapPair.second);
        // For each branch name, add the current chain's statistics vector to the main map
        for (const auto& branchStat : intermStatsMap) {
            const auto& branchName = branchStat.first;
            const vector<vector<double>>& statsForCurrentChain = branchStat.second;

            // Ensure that we have a vector to store the stats for this branch
            if (branchStatsMap.find(branchName) == branchStatsMap.end()) {
                branchStatsMap[branchName] = vector<vector<vector<double>>>();
            }

            // Add the stats for the current chain to the corresponding branch in the map
            branchStatsMap[branchName].emplace_back(statsForCurrentChain);
        }

        cerr << "Finished running chain: " << chain + 1 << endl;
    }

    //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    // Now, calculate R-hat statistics for each branch across all chains
    int numChains = params.chains;
    int chainLength = dta->iter - dta->burnin; // Assume all chains have the same length

    for (const auto& branchStat : branchStatsMap) {
        const auto& branchName = branchStat.first;
        const auto& allChainStats = branchStat.second;

        if (allChainStats.empty()) {
            throw runtime_error("all Chains vector is empty");
        }
        std::vector<double> Propmeans(numChains);
        std::vector<double> Propvariances(numChains);
        std::vector<double> Posmeans(numChains);
        std::vector<double> Posvariances(numChains);

        // Collect the statistics for each chain for this branch
        for (int chain = 0; chain < numChains; ++chain) {
            if (allChainStats.size() <= chain) {
                continue;
            }
            if (allChainStats[chain].empty()) {
                continue;
            }
            if (allChainStats[chain][0].size() < 4) {
                continue;
            }
            // Now it's safe to access the elements
            Propmeans[chain] = allChainStats[chain][0][0];
            Propvariances[chain] = allChainStats[chain][0][1];
            Posmeans[chain] = allChainStats[chain][0][2];
            Posvariances[chain] = allChainStats[chain][0][3];
        }

        // Calculate R-hat for proportions
        double PropRhat = mcmc.calculateRhat(Propmeans, Propvariances, chainLength, params.chains);

        if (PropRhat > 1.05) {
            std::cerr << "Warning: R-hat for proportion of branch " << branchName
                      << " is above 1.05, indicating that the chains have not converged for the parameter."
                      << std::endl;
        }

        // Calculate R-hat for positions
        double PosRhat = mcmc.calculateRhat(Posmeans, Posvariances, chainLength, params.chains);

        if (PosRhat > 1.05) {
            std::cerr << "Warning: R-hat for position of branch " << branchName
                      << " is above 1.05, indicating that the chains have not converged for the parameter."
                      << std::endl;
        }

        // Write the R-hat statistics for this branch to the diagnostics file
        if (PosRhat != -1) {
            diagnostics << branchName << '\t' << PropRhat << '\t' << PosRhat << endl;
        }
    }

    diagnostics.close();

    write_summary(dta);
}

void Trailmix::write_summary(shared_ptr<Trailmix_struct> &dta) {
    const string path = dta->TM_outputfilename + "summary.txt";
    ofstream out(path);
    if (!out) {
        cerr << "[TrailMix] Warning: could not write run summary: " << path << endl;
        return;
    }

    time_t now = time(nullptr);
    string timestamp = ctime(&now);
    if (!timestamp.empty() && timestamp.back() == '\n') {timestamp.pop_back();}

    // Plain "key: value" lines, one per line -- trivial for both humans and
    // the plotting script (plot_trailmix_trees.py) to parse. "database_tree"
    // is the field the plotting script relies on to auto-configure itself
    // from just an output prefix: it is the exact tree (haps.treefile from
    // the --tm-files database) that the MCMC placements' internal node names
    // refer to, as opposed to any separately-rerooted tree used only for
    // display.
    out << "# TrailMix run summary\n";
    out << "date: " << timestamp << "\n";
    out << "output_prefix: " << dta->TM_outputfilename << "\n";
    out << "sample: " << dta->samplename << "\n";
    out << "input_fastq1: " << dta->fastq1filename << "\n";
    out << "input_fastq2: " << dta->fastq2filename << "\n";
    out << "input_gam: " << dta->gamfilename << "\n";
    out << "k: " << dta->k << "\n";
    out << "chains: " << dta->chains << "\n";
    out << "iterations: " << dta->iter << "\n";
    out << "burnin: " << dta->burnin << "\n";
    out << "depth: " << dta->depth << "\n";
    out << "contamination_mode: " << (dta->cont_mode ? "true" : "false") << "\n";
    out << "rand_start: " << (dta->randStart ? "true" : "false") << "\n";

    out << "is_ancient:";
    for (size_t i = 0; i < dta->is_ancient_vec.size(); ++i) {
        out << (i == 0 ? " " : ",") << (dta->is_ancient_vec[i] ? "1" : "0");
    }
    out << "\n";

    out << "database_dir: " << dta->graph_dir << "\n";
    out << "database_prefix: " << dta->graph_prefix << "\n";
    out << "database_tree: " << dta->treePath << "\n";
    out << "n_threads: " << dta->n_threads << "\n";

    out.close();
    cerr << "[TrailMix] Wrote run summary: " << path << endl;
}

