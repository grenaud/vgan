#include <cstring>
#pragma once
#include "MCMC.h"
#include "Euka.h"
#include "libgab.h"
#include <algorithm>
#include <gzstream.h>
#include "MCMC_functions.h"
//#define DEBUGGENERATEVEC
//#define VERBOSE_MCMC
//#define DEBUGMCMCDig
//#define DEBUGMCMCPOS
//#define DEBUGMCMCPOS2
//#define DEBUGPAIN

#define PRINTVEC(v) for (int i=0; i<v.size(); ++i){cout << setprecision(10) << v[i] << '\t';}cout << endl << endl;

MCMC::MCMC(){

}

MCMC::~MCMC(){

}
pair<unordered_map<string, vector<vector<double>>>, double> MCMC::processMCMCiterations(const std::vector<MCMCiteration> MCMCiterations, int k, string num, int chain, const spidir::Tree* tr, int numofleafs) {


    unordered_map<string, vector<vector<double>>> branchStatisticsMap;

    vector<vector<double>> chainStatistic;

    std::ofstream estimatesFile, branchestimateFile;


    unsigned int chainIndex = 0;

    
    estimatesFile.open(num+"ProportionEstimates"+to_string(k)+".txt", std::ios::app | std::ios::out);
    branchestimateFile.open(num+"BranchEstimate"+to_string(k)+".txt", std::ios::app | std::ios::out);
    

    // Check if the files are open
    if (!estimatesFile.is_open() || !branchestimateFile.is_open()) {
        std::cerr << "Failed to open the files." << std::endl;
        // Handle error appropriately
    }
    // Write column names to both files.
    estimatesFile << "Source\tChain\tMean Proportion Estimate\t5% CI\tMedian Proportion Estimate\t95% CI\tEffective Sample Size\tAutocorrelation\tVariance\n";
    branchestimateFile << "Source\tChain\tMean Branch Position\t5% CI\tMedian Branch Position\t95% CI\tEffective Sample Size\tAutocorrelation\tVariance\tEffective Sample Size for the source estimation\n";
    double chainloglike = MCMCiterations[0].logLike;
    for (int source = 0; source < k; ++source) {

        vector<double> sourceStatistic = {};
        vector<long double> proportionVec = {};
        vector<long double> positionVec = {};
        string branchName;
        vector<double> initialPatristicDistances;
        vector<long double> euc_distances;
        initialPatristicDistances = vector<double>(numofleafs, 1.0);
        unordered_map<string, size_t> branchVisits;   // [FIX 6] visits per branch for this source slot
        
        size_t totalIterations = MCMCiterations.size();
        size_t startIdx = totalIterations > 500 ? totalIterations - 500 : 0;

        for (size_t idx = 0; idx < totalIterations; ++idx) {
            const auto& iteration = MCMCiterations[idx];
        

            if(iteration.logLike > chainloglike){
                chainloglike = iteration.logLike;
            }
            branchName = iteration.positions_tree[source].pos->longname;
            ++branchVisits[branchName];   // [FIX 6] count how often this source slot sits on each branch (see below the loop)
            if (branchStatisticsMap.find(branchName) == branchStatisticsMap.end()) {
                // If not, initialize it with an empty vector of vectors
                branchStatisticsMap[branchName] = vector<vector<double>>();
            }   
            
           
            proportionVec.emplace_back(iteration.proportions[source]);
            positionVec.emplace_back(iteration.positions_tree[source].pos_branch);
            double t1 = iteration.positions_tree[source].pos->dist * iteration.positions_tree[source].pos_branch;
            double posonbranch = iteration.positions_tree[source].pos->dist - t1;

            
            const vector<double> patristic_distances = getPatristicDistances(tr,iteration.positions_tree[source].pos, numofleafs, posonbranch);
            //PRINTVEC(patristic_distances)
            long double euc_dist = calculateEuclideanDistance(patristic_distances, initialPatristicDistances);
            euc_distances.emplace_back(euc_dist); 

            

        }


        // [FIX 6] Which branch is this row about? (ported from the TrailMix fix in MCMC_functions.h)
        // The "Source" column of ProportionEstimates<k>.txt / BranchEstimate<k>.txt, the key of branchStatisticsMap and the branch
        // named in the effective-sample-size warnings below was whatever branch this source slot was on in the LAST iteration of
        // the chain, while the statistics themselves are pooled over every branch the slot visited. That label is arbitrary: a
        // source that spent 94% of the run on one branch could be reported under the unrelated branch it happened to be on at
        // the end. The row is now labelled with the MOST VISITED branch, i.e. the source's best-supported placement
        // (ties: the lexicographically smaller name, so the output is deterministic).
        // OLD: (branchName was left as the branch of the last iteration processed)
        if (!branchVisits.empty()) {
            size_t bestCount = 0;
            for (const auto &kv : branchVisits) {
                if (kv.second > bestCount || (kv.second == bestCount && kv.first < branchName)) {
                    bestCount = kv.second;
                    branchName = kv.first;
                }
            }
        }

        //unsorted vec
        long double meanTheta = mean(proportionVec);
        long double meanPos = mean(positionVec);
        long double Theta_autoc = autocorrelation(proportionVec, 1);
        long double Theta_ess = effectiveSampleSize(proportionVec);
        if(Theta_ess < 100){
            cerr << "Warning: The effective sample size for the proportion estimation of chain "<< chain << " is below 100. The estimation of the proportion for the branch " << branchName << " can not be ensured. A rerun using a higher number of iterations is recommended." << endl;
        }
        long double Theat_var = variance(proportionVec, meanTheta);
        long double Pos_autoc = autocorrelation(positionVec, 1);
        long double Pos_ess = effectiveSampleSize(positionVec);
        //cout << "Pos vect size " << positionVec.size() << endl;
        if(Pos_ess < 100){
            cerr << "Warning: The effective sample size for the estimation of the branch position for chain "<< chain << " is below 100. The estimation of the position for the branch " << branchName << " can not be ensured. A rerun using a higher number of iterations is recommended." << endl;
        }
        long double dist_ess = effectiveSampleSize(euc_distances);
        //cout << "euc_distances size " << euc_distances.size() << endl;
        if(dist_ess < 100){
            cerr << "Warning: The effective sample size for the estimation of the branch for chain "<< chain << " is below 100. The estimation of the branch " << branchName << " as a source can not be ensured." << endl;
        }
        long double Pos_var = variance(positionVec, meanPos);

        //now we need to sort for quantiles
        sort(positionVec.begin(), positionVec.end());
        sort(proportionVec.begin(), proportionVec.end());
        long double Theta_fq = getQuantile2(proportionVec, 0.05);
        long double Theta_tq = getQuantile2(proportionVec, 0.95);
        
        long double Theta_median = getQuantile2(proportionVec, 0.5);
        long double Pos_fq = getQuantile2(positionVec, 0.05);
        long double Pos_median = getQuantile2(positionVec, 0.5);
        long double Pos_tq = getQuantile2(positionVec, 0.95);

        //estimation of autocorrelation and effective sample size. 
        //rule of thump: higher ESS and lower correlation is good, indicating better mixing between sample. 
        

        
        estimatesFile << branchName << '\t' << chain <<'\t' << meanTheta << '\t' << Theta_fq << '\t' << Theta_median << '\t' << Theta_tq << '\t' << Theta_ess << '\t' << Theta_autoc <<'\t' << Theat_var <<'\n';
        branchestimateFile << branchName << '\t' << chain <<'\t' << meanPos << '\t' << Pos_fq << '\t' << Pos_median << '\t' << Pos_tq <<'\t' << Pos_ess << '\t' << Pos_autoc <<'\t' << Pos_var <<'\t'<<dist_ess<<'\n';
        


        sourceStatistic.emplace_back(meanTheta);
        sourceStatistic.emplace_back(Theat_var);
        sourceStatistic.emplace_back(meanPos);
        sourceStatistic.emplace_back(Pos_var);


        branchStatisticsMap[branchName].emplace_back(sourceStatistic);
    }

    return make_pair(branchStatisticsMap, chainloglike);


}

            

void MCMC::generateNumbers(double num1) {
    static std::random_device rd;
    static std::mt19937 gen(rd());
    
    std::normal_distribution<double> dis(num1, 0.1);

    double lower_bound = 0.00001;
    double upper_bound = 0.999999;

    do {
        num1 = dis(gen);
    } while (num1 <= lower_bound || num1 >= upper_bound);

    
}



void MCMC::updatePosition(PosTree &current_position, double move_distance, bool move_forward) {
#ifdef DEBUGMCMCPOS
    //current_position.pos_branch = 0.5;
    std::cerr << "---- Function Called ----" << std::endl;
    
    // Initial validations
    std::cerr<< std::setprecision(14) << "Initial pos_branch: " << current_position.pos_branch << std::endl;
    std::cerr<< std::setprecision(14) << "Initial move_distance: " << move_distance << std::endl;
    std::cerr << std::setprecision(14)<< "Initial move_forward: " << std::boolalpha << move_forward << std::endl;
#endif 
    if (current_position.pos_branch < 0.0 || current_position.pos_branch > 1.0) {
        throw std::runtime_error("Error: Initial pos_branch is out of valid range.");
                                                                                }

    if (current_position.pos == nullptr) {
        throw std::runtime_error("Error: current position pointer is null.");
    }

    if (move_distance < 0.0) {
        throw std::runtime_error("Error: move distance cannot be negative.");
    }

    double move_distance_abs = std::abs(move_distance); // - current_position.pos_branch
#ifdef DEBUGMCMCPOS
    std::cerr<< std::setprecision(14) << "Initial move_distance_abs: " << move_distance_abs << std::endl;
#endif
    while (move_distance_abs > 0.0)
    {
#ifdef DEBUGMCMCPOS
    std::cerr << "Entering while loop with move_distance_abs: " << move_distance_abs << std::endl;
#endif
        if (move_forward)
        {
#ifdef DEBUGMCMCPOS
        std::cerr << "Moving Forward..." << std::endl;

#endif      
            //double updateMoveDist = abs(current_position.pos_branch - move_distance_abs);
            if (current_position.pos_branch + move_distance_abs < 1.0) {
#ifdef DEBUGMCMCPOS
                std::cerr << "Sufficient distance on the current branch to move forward." << std::endl;
#endif
                current_position.pos_branch += move_distance_abs;
#ifdef DEBUGMCMCPOS
                std::cerr << std::setprecision(14) << "New pos_branch: " << current_position.pos_branch << std::endl;
#endif
                 if (current_position.pos_branch < 0.0 || current_position.pos_branch > 1.0) {
                     throw std::runtime_error("Error: pos_branch is out of valid range after increment.");
                                                                                             }
                move_distance_abs = 0.0;
            } else {
#ifdef DEBUGMCMCPOS
                std::cerr << "Insufficient distance on the current branch. Need to move to child node." << std::endl;
#endif
                if (current_position.pos->children == nullptr) {
                    // This is a leaf node, no further movement is possible
                    //current_position.pos_branch = 0.99999; 
                    //move_distance_abs = 0.0;
                    move_forward = false;
                    continue;
                }
                double remaining_distance = move_distance_abs - (1.0 - current_position.pos_branch);
                if (remaining_distance < 0.0) {
                    remaining_distance = 0.0;
                }
#ifdef DEBUGMCMCPOS
                cerr << std::setprecision(14) << "The remaining_distance is "  << remaining_distance << endl;
#endif
                int num_children = current_position.pos->nchildren;
                int random_index = rand() % num_children;
#ifdef DEBUGMCMCPOS
                cerr << "Moving from parent " << current_position.pos->longname << endl;
#endif 
                current_position.pos = current_position.pos->children[random_index];
#ifdef DEBUGMCMCPOS
                cerr << "Moved to child " << current_position.pos->longname << endl;
#endif
                double next_branch_length = current_position.pos->dist;
#ifdef DEBUGMCMCPOS
                cerr << std::setprecision(14)<< "Branch length of the child node is " << next_branch_length << endl;
#endif
                if (next_branch_length < 0.0) {
                    throw std::runtime_error("Error: next branch length cannot be negative.");
                }

                if (remaining_distance > 1.0) {
                    current_position.pos_branch = 1.0;
                    move_distance_abs = remaining_distance - 1.0;
                    
#ifdef DEBUGMCMCPOS
                    cerr << std::setprecision(14)<< "remaining distance exceeded the branch length of " << 1 << endl;
                    cerr << std::setprecision(14)<< "The new move_distance_abs is " << move_distance_abs << endl;
#endif

                } else {
#ifdef DEBUGMCMCPOS
                    cerr << "The remaining_distance is not longer than the next branch length. Calculating next position on the branch. " << endl;
                    cerr << std::setprecision(14)<< "remaining_distance " << remaining_distance << " next_branch_length " << next_branch_length << endl; 
#endif              //current_position.pos_branch = 0.0;
                    current_position.pos_branch = remaining_distance;
                    move_distance_abs = 0.0;
#ifdef DEBUGMCMCPOS
                    cerr << std::setprecision(14)<< "Forward move new branch position 11 " << current_position.pos_branch << endl;
#endif
                }
            }
        } else
        {
#ifdef DEBUGMCMCPOS
             std::cerr << "Moving Backward..." << std::endl;
#endif
            //double current_position_reversed = abs(current_position.pos_branch - move_distance_abs);
#ifdef DEBUGMCMCPOS
            cerr << std::setprecision(14) << "current_position_reversed is " << current_position.pos_branch << endl;
#endif
            if (current_position.pos_branch - move_distance_abs > 0.0) {

                current_position.pos_branch = current_position.pos_branch - move_distance_abs;
#ifdef DEBUGMCMCPOS
                cerr << std::setprecision(14) << "Backwards move on the branch " << current_position.pos_branch << endl;
#endif
                move_distance_abs = 0.0;
            } else
            {

                std::vector<spidir::Node*> possible_nodes;

                if (current_position.pos->parent == nullptr) {
#ifdef DEBUGMCMCPOS
                    cerr << "Root was hit"<< current_position.pos->longname << endl;
                    cerr << "Root children " << current_position.pos->children[0]->longname << " " << current_position.pos->children[1]->longname << " " << current_position.pos->children[2]->longname << endl;
#endif
                    // This is a root node, no further movement is possible
                    move_forward = true; // Change direction if a leaf node is reached
                    int num_children = current_position.pos->nchildren;
                    int random_index = rand() % num_children;

                    current_position.pos = current_position.pos->children[random_index];

                    double next_branch_length = current_position.pos->dist; // come back here: should probably be just 1 because we assume that all the branch lengths are the same in the MCMC

                    if (next_branch_length < 0.0) {
                        throw std::runtime_error("Error: next branch length cannot be negative.");
                    }
                    continue;  
                     
                }else{
                    possible_nodes.push_back(current_position.pos->parent);

                }
                // Add the children except the curent one
                if (current_position.pos->children != nullptr) {
                    for (int i = 0; i < current_position.pos->parent->nchildren; ++i) {
                        if (current_position.pos->parent->children[i] != current_position.pos) {
                            possible_nodes.push_back(current_position.pos->parent->children[i]);
#ifdef DEBUGMCMCPOS
                            cerr << "Current branch " << current_position.pos->longname << endl;
                            cerr << "Possible child node " << current_position.pos->parent->children[i]->longname << endl;
#endif
                        }
                    }
                }
                // If there are no possible nodes to choose from (which is very unlikely but just in case)
                if (possible_nodes.empty()) {
                    throw std::runtime_error("Error: No valid nodes to move to.");
                }

                spidir::Node* chosen_node = possible_nodes[rand() % possible_nodes.size()];

                // Continuous backwards move to the parent node
                if (chosen_node == current_position.pos->parent)
                { //&& chosen_node->parent != nullptr
#ifdef DEBUGMCMCPOS
                    std::cerr << "Current position reversed: " << current_position.pos_branch << std::endl;
                    std::cerr << "Move distance abs: " << move_distance_abs << std::endl;
                    std::cerr << "Calculated remaining distance before check: " << (move_distance_abs - current_position.pos_branch) << std::endl;
#endif
                    double remaining_distance = move_distance_abs - current_position.pos_branch;
                    if (remaining_distance < 0.0) {
                        remaining_distance = 0.0;
#ifdef DEBUGMCMCPOS
                        cerr << "This should never happen" << endl;
#endif
                    }

                    //setting the parent node as the new position 
                    current_position.pos = current_position.pos->parent;
                    double parent_branch_length = current_position.pos->dist;

                    if (parent_branch_length < 0.0) {
                        throw std::runtime_error("Error: parent branch length cannot be negative.");
                    }

                    if (remaining_distance > 1.0) {
                        current_position.pos_branch = 0.0;
                        move_distance_abs = remaining_distance - 1.0;
                        continue;
                        
                    } else {
#ifdef DEBUGMCMCPOS
                        std::cerr << "Remaining distance: " << remaining_distance << std::endl;
                        std::cerr << "Parent branch length: " << parent_branch_length << std::endl;
#endif
                        double new_pos_branch = 1.0 - remaining_distance;
#ifdef DEBUGMCMCPOS
                        std::cerr << "New pos branch: " << new_pos_branch << std::endl;
#endif

                        if (new_pos_branch <= 0.0 || new_pos_branch >= 1.0) {
                            throw std::runtime_error("Error: new position branch is not in the valid range.");
                        }

                        current_position.pos_branch = new_pos_branch;
                        move_distance_abs = 0.0;
                    }
                }else{// Chosen node is the sibling
                    move_forward = true;
                    current_position.pos = chosen_node;
                    double remaining_distance = move_distance_abs - current_position.pos_branch;
                    current_position.pos_branch = 0.0;

#ifdef DEBUGMCMCPOS
                    cerr << "Chose the sibling " << current_position.pos->longname << endl;
                    cerr << "Moving Forward again" << endl;
                    cerr << "The remaining_distance is " << remaining_distance << endl;
#endif

                    if (current_position.pos_branch + remaining_distance < 1.0) {
#ifdef DEBUGMCMCPOS
                        std::cerr << "Sufficient distance on the current branch to move forward." << std::endl;
#endif
                        current_position.pos_branch = remaining_distance;
#ifdef DEBUGMCMCPOS
                        std::cerr << std::setprecision(14) << "New pos_branch: " << current_position.pos_branch << std::endl;
#endif

                        if (current_position.pos_branch < 0.0 || current_position.pos_branch > 1.0) {
                            throw std::runtime_error("Error: pos_branch is out of valid range after increment.");
                        }
                        move_distance_abs = 0.0;
                    } else { // would exceed the leaf 
#ifdef DEBUGMCMCPOS
                        std::cerr << "Insufficient distance on the current branch. Need to move to child node." << std::endl;
#endif
                        if (current_position.pos->children == nullptr) {
                            // This is a leaf node, no further movement is possible
                            //current_position.pos_branch = 0.99999; 
                            //move_distance_abs = 0.0;
                            move_forward = false;
                            continue;
                        }
                        double remaining_distance = move_distance_abs - (1.0 - current_position.pos_branch);
                        if (remaining_distance < 0.0) {
                            remaining_distance = 0.0;
                        }
#ifdef DEBUGMCMCPOS
                        cerr << std::setprecision(14) << "The remaining_distance is "  << remaining_distance << endl;
#endif
                        int num_children = current_position.pos->nchildren;
                        int random_index = rand() % num_children;
#ifdef DEBUGMCMCPOS
                        cerr << "Moving from parent " << current_position.pos->longname << endl;
#endif 
                        current_position.pos = current_position.pos->children[random_index];
#ifdef DEBUGMCMCPOS
                        cerr << "Moved to child " << current_position.pos->longname << endl;
#endif
                        double next_branch_length = current_position.pos->dist;
#ifdef DEBUGMCMCPOS
                        cerr << std::setprecision(14)<< "Branch length of the child node is " << next_branch_length << endl;
#endif
                        if (next_branch_length < 0.0) {
                            throw std::runtime_error("Error: next branch length cannot be negative.");
                        }

                        if (remaining_distance > 1.0) {
                            current_position.pos_branch = 1.0;
                            move_distance_abs = remaining_distance - 1.0;
                            
#ifdef DEBUGMCMCPOS
                            cerr << std::setprecision(14)<< "remaining distance exceeded the branch length of " << 1 << endl;
                            cerr << std::setprecision(14)<< "The new move_distance_abs is " << move_distance_abs << endl;
#endif
                        
                        }
                    }
                
                }
            }
        }
#ifdef DEBUGMCMCPOS
        std::cerr << std::setprecision(14) << "Updated move_distance_abs: " << move_distance_abs << std::endl;
        std::cerr << std::setprecision(14)<< "Updated pos_branch: " << current_position.pos_branch << std::endl;
#endif
        
    }
    if (current_position.pos_branch < 0.0 || current_position.pos_branch > 1.0) {
            throw std::runtime_error("Error: pos_branch is out of valid range after movement.");
        }
    return;
}


const std::vector<long double> MCMC::sample_normal_euka(std::vector<long double>& x, long double alpha) {
    std::vector<long double> result;
    std::vector<std::normal_distribution<long double>> dists;
    static std::default_random_engine generator(std::chrono::system_clock::now().time_since_epoch().count()); // initialize with a random seed
    for (size_t i = 0; i < x.size(); ++i) {
        long double stdev = alpha; // define alpha as a fraction of max_branch_lens
        std::normal_distribution<long double> dist(x[i], stdev);
        long double sample = dist(generator);
        //cerr << "SAMPLE: " << sample << endl;
        result.emplace_back(std::max(0.0000001L, std::min(sample, alpha)));
    }
    return result;
}

// samples the proportion of the sources 
std::vector<double> MCMC::sample_normal(std::vector<double>& x, double alpha) {
    constexpr double epsilon = 1e-9;
    std::vector<double> result;
    std::vector<std::normal_distribution<double>> dists;
    static std::mt19937 generator_rd(std::random_device{}());
    std::mt19937 &generator = mcmc_entropy_source() ? mcmc_sample_normal_seeded_gen() : generator_rd;

    if (x.empty()) {
        throw std::invalid_argument("vector can't be empty");
    }

    long double sum = 0.0L; // Variable to store the sum of sampled values

    for (size_t i = 0; i < x.size(); ++i) {
        std::normal_distribution<double> dist(x[i], 0.1);
        double sample;

        do {
            sample = dist(generator);
        } while (sample < 0.0L || sample > 1.0L);

        result.emplace_back(sample);
        sum += sample;
    }

    // Normalize the sampled values to ensure they sum up to 1
    for (size_t i = 0; i < result.size(); ++i) {
        result[i] /= sum;
    }

    return result;
}




std::vector<MCMCiteration> MCMC::run_tree_proportion(RunTreeProportionParams params, std::vector<MCMCiteration> state_t_vec, const bdsg::HashGraph& graph, vector<vector<string>> nodepaths, string num, int n_threads, int numPaths, int chainindex, double con) {

    const unsigned int n_sources = params.sources.size();
    cerr << "number of sources " << n_sources << endl;
    //cerr << "con " << con << endl;
    
    int total_proposals = 0;
    int n_accept = 0;
    double acceptance_rate = 0.5;
    MCMCiteration state_t_1;
    double likelihood_t_1;
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dis(0.0, 1.0);
    std::vector<PosTree> current_positions(n_sources);
    std::vector<double> random_numbers(n_sources);
    MCMCiteration state_t = initializeState(params);
    int accept_count = 0;

    double proposal_sd; 
    double initSD;

    if(numPaths <= 30.0){
        initSD = 3.0;
    }else{
        initSD = numPaths * (3.0/30.0);
    }

    double step = (initSD - 0.1)/ (params.burn - 1);
    double step2 = (0.1 - 1e-5)/((params.maxIter - params.burn)- 1);

    ogzstream mcmcout;
    mcmcout.open((num+"Result"+to_string(n_sources)+to_string(chainindex)+".mcmc").c_str(), ios::out);
    for (int sou = 1; sou< n_sources + 1; ++sou){
        mcmcout << "Source_" << sou << '\t' << "Log-likelihood" << '\t' << "proportion" << '\t' << "branch_position_derived" << '\t'; 
    }
    mcmcout << endl;

    ogzstream mcmcdetail;

    mcmcdetail.open((num+"Trace"+to_string(n_sources)+to_string(chainindex)+".detail.mcmc").c_str(), ios::out);
    for (int sou = 1; sou< n_sources + 1; ++sou){
        mcmcdetail << "Source_" << sou << '\t' << "Log-likelihood" << '\t' << "proportion_" << sou << '\t' << "branch_position_derived_" << sou << '\t' << "Move" << '\t'; 
    }
    mcmcdetail << endl;

    for (unsigned int iteration = 0; iteration <= params.maxIter; iteration++)
    {
        // Ensure that 'params.burn' is less than 'params.maxIter'
        if (params.burn >= params.maxIter) {
            throw runtime_error("Number of brun in iteration exceedes the number of total iterations. Exiting. ");
        }

        double step = (initSD - 0.1) / std::max(static_cast<unsigned int>(1), params.burn - 1);

        double step2 = (0.1 - 1e-5) / std::max(static_cast<unsigned int>(1), (params.maxIter - params.burn) - 1);


        state_t_1 = state_t;

        if (iteration < params.burn){

             proposal_sd = std::max(1e-5, initSD - iteration * step);
            //cerr << proposal_sd << endl;
        }else{
            if (iteration % 100000 == 0){
                proposal_sd = 1;
            }else{
                proposal_sd = std::max(1e-5, 0.1 - (iteration - params.burn) * step2);
            }
            
            //proposal_sd = 0.1;
        }

        //cerr <<std::setprecision(14)<< proposal_sd << endl;

        if (iteration != 0){
            
        


            for (unsigned int i = 0; i < state_t_1.n_components; i++) {
                
                std::normal_distribution<double> distribution_bl(0, proposal_sd); //state_t_1.positions_tree[i].pos_branch,
                double proposed_position = distribution_bl(gen);
#ifdef DEBUGMCMCPOS2
                cerr << std::setprecision(14) << "sd " << proposal_sd << endl;
                cerr << std::setprecision(14)<<"proposed position " << proposed_position << endl;
                cerr << std::setprecision(14)<<"state t position " << state_t.positions_tree[i].pos_branch << endl;
                cerr << std::setprecision(14)<<"state_t_1 position " << state_t_1.positions_tree[i].pos_branch << endl;
#endif
                if (proposed_position < 0.0) {
                    //if(proposed_position > 0.0){
                        //double newP = proposed_position - state_t_1.positions_tree[i].pos_branch;
                        //proposed_position = newP;
#ifdef DEBUGMCMCPOS2
                        //cerr<< std::setprecision(14) << "Moving Backwards on the same branch with positive move " << proposed_position << endl;
#endif 
                    //}
    //                 if (state_t_1.positions_tree[i].pos->parent == nullptr && state_t_1.positions_tree[i].pos_branch <= 0.0000001) {

    //                     const auto rootChildren = state_t_1.positions_tree[i].pos->children;
    //                     std::uniform_int_distribution<int> distribution(0.0, state_t_1.positions_tree[i].pos->nchildren);
    //                     const unsigned int selectedChildIndex = distribution(gen);
    //                     state_t_1.positions_tree[i].pos = rootChildren[selectedChildIndex];
    //                     double proposed_position_abs = abs(proposed_position);
    //                     //updatePosition(state_t_1.positions_tree[i], proposed_position, true);
    //                     state_t_1.positions_tree[i].pos_branch = proposed_position_abs;
    // #ifdef DEBUGMCMCPOS2
    //                     cerr<< std::setprecision(14) << "The position is at root nullptr; new pos branch is " << state_t_1.positions_tree[i].pos_branch << endl;
    // #endif                    
    //                 } else {
#ifdef DEBUGMCMCPOS2
                        cerr << "Backwards move!" << endl;
#endif
                        updatePosition(state_t_1.positions_tree[i], -proposed_position, false);
#ifdef DEBUGMCMCPOS2
                        cerr<< std::setprecision(14) << "new position on the tree (function1) " << state_t_1.positions_tree[i].pos_branch << endl;
#endif
                }else{
                        /*    
                    }
                } else {
                    if (proposed_position > state_t_1.positions_tree[i].pos_branch) {
                        if (state_t_1.positions_tree[i].pos->isLeaf() && state_t_1.positions_tree[i].pos_branch >= 0.99999999999) {
    #ifdef DEBUGMCMCPOS2
                        cerr << "Hit the leaf" << endl;
                        cerr << "branch position after hitting the leaf " << state_t_1.positions_tree[i].pos_branch << endl;
    #endif                        
                            //state_t_1.positions_tree[i].pos_branch = 0.999999;
                            continue;
                        } else {*/
    #ifdef DEBUGMCMCPOS2
                        cerr << "Forward move!" << endl;
    #endif
                            updatePosition(state_t_1.positions_tree[i], proposed_position, true);
    #ifdef DEBUGMCMCPOS2
                        cerr<< std::setprecision(14) << "new position on the tree (function2) " << state_t_1.positions_tree[i].pos_branch << endl;
    #endif

                        }
    //                 } else {
    //                     state_t_1.positions_tree[i].pos_branch = proposed_position;
    //                     //updatePosition(state_t_1.positions_tree[i], proposed_position, false);
    // #ifdef DEBUGMCMCPOS2
    //                     cerr<< std::setprecision(14) << "new position on the tree " << state_t_1.positions_tree[i].pos_branch << endl;
    // #endif
    //                 }
    //             }
                if (state_t_1.positions_tree[i].pos_branch == 1.0){
                    state_t_1.positions_tree[i].pos_branch == 0.99999999;
                    //cerr << "The tree position is shit" << endl;
                }
                //cerr <<"child in loop "<< state_t_1.positions_tree[i].pos->longname << endl;
                //cerr <<"parent in loop "<< state_t_1.positions_tree[i].pos->parent->longname << endl;
            }
        }
        
        std::vector<double> tmp_theta;
        for (auto& p : state_t_1.positions_tree) {
            tmp_theta.emplace_back(p.theta);
            
        }


        
     
        tmp_theta = sample_normal(tmp_theta, 0.01);
        for (int idx = 0; idx < current_positions.size(); ++idx) {
            state_t_1.positions_tree[idx].theta = tmp_theta[idx];
            //generateNumbers(state_t_1.positions_tree[idx].pos_branch);
        }



        state_t_1.proportions = tmp_theta;
        vector<string> pathNames;
        vector<string> parentpathNames;
        for (auto & p : state_t_1.positions_tree){

            pathNames.emplace_back(p.pos->longname);
            //cerr << "first pathNames " << p.pos->longname << endl; 
            
            if (p.pos->parent != nullptr) {
                parentpathNames.emplace_back(p.pos->parent->longname);

            }else{
                parentpathNames.emplace_back(p.pos->longname);
            }
        }
        
#ifdef DEBUGMCMC
        cerr << "state_t_1.proportions " << state_t_1.proportions[0] << " " << state_t_1.proportions[1] << endl;
        cerr << "pathNames " << pathNames[0] << " " << pathNames[1] << endl;
#endif

#ifdef DEBUGPAIN

        //state_t_1.positions_tree[0].pos_branch = 0.9999;
        //state_t_1.positions_tree[0].pos_branch = 1 - 0.9999;

        //pathNames[0] = "N3Ursidae";
        //pathNames[0] = "N4Ursidae";
        //pathNames[0] = "N10Ursidae";

        
        //cerr << pathNames[0] << endl;
        int mismatch = 0;
        int mismatchP = 0;
        int unsup = 0;
        int unsupP = 0;

        cerr << "Calculating log likelihood for child " << pathNames[0] << " at branch position " << state_t_1.positions_tree[0].pos_branch << endl;
        cerr << "Calculating log likelihood for parent" << parentpathNames[0] << " at branch position " << 1- state_t_1.positions_tree[0].pos_branch << endl;
#endif

        double logLike = 0.0;
        #pragma omp parallel for num_threads(n_threads) reduction(+:logLike)
        for (auto read : *(params.align))
        {   
            
            double readLogLike = 0.0;
            double readLogLikeP = 0.0;
            // single source 
            if (pathNames.size() == 1)
            {
                int counter = 0;
                if (state_t_1.positions_tree[0].pos_branch == 1.0){
                    state_t_1.positions_tree[0].pos_branch == 0.9999999999;
                }
                // getting the proportion of t:
                double t = 0.0;
                t = state_t_1.positions_tree[0].pos->dist;
                if (t == 0.0){ //this will only happen at the root node. This node does not have a branch length because we have an unrooted tree.
                    t = 0.00001;
                }
                double t1 = state_t_1.positions_tree[0].pos_branch * t;
                double t2 = t - t1;
                
#ifdef DEBUGPAIN
                cerr << "Sequence " << read->name << " " << read->seq << endl;
                cerr << "pathName " << pathNames[0] << endl;
                cerr << "Size of vector at key '" << pathNames[0] << "': " << read->detailMap[pathNames[0]].size() << endl;
                if (read->detailMap.find(pathNames[0]) != read->detailMap.end()){
                    cerr << "Found it " << endl;
                }else{
                    cerr << "can't find it " << endl;
                }
#endif
                for(int basevec = 0; basevec < read->detailMap[pathNames[0]].size(); ++basevec)
                {
                    //cerr << "I enter the loop 1" << endl;
                    for (int base = 0; base < read->detailMap[pathNames[0]][basevec].size(); ++base)
                    {
#ifdef DEBUGPAIN
                        cerr << "I enter the loop 2" << endl;
                         cerr << "read "<< read->detailMap[pathNames[0]][basevec][base].readBase << " reference " << read->detailMap[pathNames[0]][basevec][base].referenceBase << endl;
#endif
                        if (read->detailMap[pathNames[0]][basevec][base].pathSupport)
                        {
                            counter++;
                            readLogLike += computeBaseLogLike(read, params, basevec, base, pathNames[0], t2, con);

                            
                            
#ifdef DEBUGPAIN
                            
                            if (read->detailMap[pathNames[0]][basevec][base].readBase != read->detailMap[pathNames[0]][basevec][base].referenceBase){
                                mismatch++;
                                cerr << "Mismatch ? " << read->detailMap[pathNames[0]][basevec][base].readBase << " reference " << read->detailMap[pathNames[0]][basevec][base].referenceBase << endl;
                            }
                            if (isnan(readLogLike) || isnan(readLogLikeP)){
                                cerr << "broke in computation for path" << endl;
                            }
#endif
                        }
                        else
                        {
                            counter++;
                            readLogLike += read->detailMap[pathNames[0]][basevec][base].logLikelihood;
                            
#ifdef DEBUGPAIN
                            
                            if (read->detailMap[pathNames[0]][basevec][base].readBase != read->detailMap[pathNames[0]][basevec][base].referenceBase){unsup++;}
                            if (isnan(readLogLike) || isnan(readLogLikeP)){
                                cerr << "broke in accessing pre calc path " << endl;
                            }
#endif
                        }
                        if(read->detailMap[parentpathNames[0]][basevec][base].pathSupport)
                        {
                            counter++;
                            readLogLikeP += computeBaseLogLike(read, params,basevec, base, parentpathNames[0], t1, con);


#ifdef DEBUGPAIN
                            
                            if (read->detailMap[parentpathNames[0]][basevec][base].readBase != read->detailMap[parentpathNames[0]][basevec][base].referenceBase)
                                {mismatchP++;}
                            if (isnan(readLogLike) || isnan(readLogLikeP)){
                                cerr << "broke in computation for parent path" << endl;
                            }
#endif
                        }
                        else
                        {
                            counter++;
                            readLogLikeP += read->detailMap[parentpathNames[0]][basevec][base].logLikelihood;
                            
                           
#ifdef DEBUGPAIN
                            if (read->detailMap[pathNames[0]][basevec][base].readBase != read->detailMap[pathNames[0]][basevec][base].referenceBase){unsupP++;}
                            
                            if (isnan(readLogLike) || isnan(readLogLikeP)){
                                cerr << "broke in accessing pre calc parent path" << endl;
                            }
#endif
                        }

//#ifdef DEBUGPAIN

                        {
                        #pragma omp critical
                            //cerr << pathNames[0] << endl;
                        if (readLogLike > 0 || std::isnan(readLogLike) || std::isinf(readLogLike) || readLogLikeP > 0 || std::isnan(readLogLikeP) || std::isinf(readLogLikeP)){


                            cerr << std::setprecision(14)<< "readLogLike " << readLogLike << " readLogLikeP " << readLogLikeP << endl;
                            {cerr << "path "; for (const auto& pn : pathNames) {cerr << pn << " ";} cerr << " parent "; for (const auto& pn : parentpathNames) {cerr << pn << " ";} cerr << endl;}
                            cerr << std::setprecision(14)<< "t " << t << " t1 " << t1 << " t2 " << t2 << endl;
                            cerr << std::setprecision(14)<< "pre calc log like " << read->detailMap[pathNames[0]][basevec][base].logLikelihood << endl;
                            cerr << std::setprecision(14)<< "parent pre calc log like " << read->detailMap[parentpathNames[0]][basevec][base].logLikelihood << endl;
                            double test = computeBaseLogLike(read, params,basevec, base, pathNames[0], t2, t2); 
                            double what = computeBaseLogLike(read, params,basevec, base, parentpathNames[0], t1, t1);
                            cerr << std::setprecision(14)<< "path calc " << test << endl;
                            cerr << std::setprecision(14)<< "parent path calc " << what << endl;
                            throw std::runtime_error("Error: Log-likelihood is nan.");
                        }}

//#endif

                        
                    }
                }
                

                double interProp = calculateLogWeightedAverage(readLogLike, state_t_1.positions_tree[0].pos_branch, readLogLikeP, (1 - state_t_1.positions_tree[0].pos_branch));

#ifdef DEBUGPAIN
                
                //cerr << std::setprecision(14)<< "prop for child " <<  readLogLikeW << " at position " << state_t_1.positions_tree[0].pos_branch <<  " prop for parent " <<  readLogLikePW << " at position " << 1 - state_t_1.positions_tree[0].pos_branch << endl;
                cerr << std::setprecision(14)<< "weighted average log " << interProp << endl;
                cerr << std::setprecision(14)<< "log for child " <<  readLogLike << " at position " << state_t_1.positions_tree[0].pos_branch <<  " log for parent " <<  readLogLikeP << " at position " << 1 - state_t_1.positions_tree[0].pos_branch << endl;
                
#endif

                logLike += interProp;
                // if (counter != (read->seq.size() * 2)){
                //     cerr << "Counter counted " << counter << " the read size is " << read->seq.size() * 2 << endl;
                //     throw runtime_error("The MCMC did not go throug all necessary bases");
                // }
                //logLike += (readLogLike + log(state_t_1.positions_tree[0].pos_branch));
               
                
                    
                    
#ifdef DEBUGMCMC
                cerr << "intermediate logLike " << logLike << endl;
                cerr << "read->pathMap[parentpathNames[0]] " << read->pathMap[parentpathNames[0]] << endl;
                cerr << "Position on Branch " << state_t_1.positions_tree[0].pos_branch << endl;
#endif

            }
            else
            {
                int counter = 0;
                double inter = -std::numeric_limits<double>::infinity(); 
                for (int y = 0; y < pathNames.size(); ++y)
                {
                    double readLogLike = 0.0;
                    double readLogLikeP = 0.0;
                    double t = 0.0;
                    t = state_t_1.positions_tree[y].pos->dist;
                    if (t == 0.0){ //this will only happen at the root node. This node does not have a branch length because we have an unrooted tree.
                        t = 0.00001;
                    }
                    double t1 = state_t_1.positions_tree[y].pos_branch * t;
                    double t2 = t - t1;
                    if (state_t_1.positions_tree[y].pos_branch == 1.0){
                        state_t_1.positions_tree[y].pos_branch == 0.99999;
                    }
                    //#pragma omp parallel for num_threads(15) private(read)
                    for (int basevec = 0; basevec < read->detailMap[pathNames[y]].size(); ++basevec){

                        for (int base = 0; base < read->detailMap[pathNames[y]][basevec].size(); ++base)
                        {              
                            
                            if (read->detailMap[pathNames[y]][basevec][base].pathSupport)
                            {
                                counter++;
                                readLogLike += computeBaseLogLike(read, params,basevec, base, pathNames[y], t2, con);//;
                                
                                
                            }
                            else
                            {
                                counter++;
                                readLogLike += read->detailMap[pathNames[y]][basevec][base].logLikelihood;    
                            }
                            if(read->detailMap[parentpathNames[y]][basevec][base].pathSupport)
                            {
                                counter++;
                                readLogLikeP += computeBaseLogLike(read, params,basevec, base, parentpathNames[y], t1, con); //
                                
                                
                            }
                            else
                            {
                                counter++;
                                readLogLikeP += read->detailMap[parentpathNames[y]][basevec][base].logLikelihood;
                            }

//#ifdef DEBUGPAIN

                            if (readLogLike > 0.0 || std::isnan(readLogLike) || std::isinf(readLogLike) || readLogLikeP > 0.0 || std::isnan(readLogLikeP) || std::isinf(readLogLikeP)){
                            //cerr << pathNames[y] << endl;
                            //if (parentpathNames[y] == "NC_062361.1_Hippotragus_niger_roosevelti_voucher_ZMUC_H.R.Siegismund_1646_haplogroup_Eastern_1_mitocho" || pathNames[y] == "NC_062361.1_Hippotragus_niger_roosevelti_voucher_ZMUC_H.R.Siegismund_1646_haplogroup_Eastern_1_mitocho"){
                                cerr << std::setprecision(14)<<"state_t_1.proportions[y]" << state_t_1.proportions[y] << endl;
                                cerr << std::setprecision(14)<< "readLogLike " << readLogLike << " readLogLikeP " << readLogLikeP << endl;
                                {cerr << "path "; for (const auto& pn : pathNames) {cerr << pn << " ";} cerr << " parent "; for (const auto& pn : parentpathNames) {cerr << pn << " ";} cerr << endl;}
                                cerr << std::setprecision(14)<< "t " << t << " t1 " << t1 << " t2 " << t2 << endl;
                                cerr << std::setprecision(14)<< "pre calc log like " << read->detailMap[pathNames[y]][basevec][base].logLikelihood << endl;
                                cerr << std::setprecision(14)<< "parent pre calc log like " << read->detailMap[parentpathNames[y]][basevec][base].logLikelihood << endl;
                                double test = computeBaseLogLike(read, params,basevec, base, pathNames[y], t2, con); 
                                double what = computeBaseLogLike(read, params,basevec, base, parentpathNames[y], t1, con);
                                cerr << std::setprecision(14)<< "path calc " << test << endl;
                                cerr << std::setprecision(14)<< "parent path calc " << what << endl;

                                throw runtime_error("Problem in the likelihood compuation! Intermediate log likelihood is -nan, -inf or positive.");}
//#endif

                        }
                            
                            
                    }
                    double interc2 = log(state_t_1.positions_tree[y].pos_branch) + readLogLike;
                    //cerr << "interc2 " << interc2 << endl;
                    double interp2 = log((1 - state_t_1.positions_tree[y].pos_branch)) + readLogLikeP;
                    //cerr << "interp2 " << interp2 << endl;
                    //double inter2 = calculateLogWeightedAverage(readLogLike, state_t_1.positions_tree[y].pos_branch, readLogLikeP,(1 - state_t_1.positions_tree[y].pos_branch));
                    //cerr << "inter2 " << inter2 << endl;
                    double inter2 = oplusnatl(interc2, interp2);
                    inter = oplusInitnatl(inter , (inter2 + log(state_t_1.proportions[y])));
                    //cerr << "inter " << inter << endl;

                }
                
                
                logLike += inter;
                //cerr << "Increasing logLike " << logLike << endl;
                //cerr << "Total number of bases " << counter << endl;
                // if (counter != (read->seq.size() * 2)){
                //     cerr << "Counter counted " << counter << " the read size is " << read->seq.size()*2 << endl;
                //     throw runtime_error("The MCMC did not go throug all necessary bases");
                // }


            }


            
        }

#ifdef DEBUGPAIN
        cerr << std::setprecision(14) << "Log likelihood " << logLike << endl;

        cerr << "Path name child " << pathNames[0] << " Pathname parent " << parentpathNames[0] << endl;
        cerr << "Path name child 2 " << pathNames[1] << " Pathname parent 2" <<parentpathNames[1] << endl;


#endif
        
        bool initialized=false;
        vector<double> initialPatristicDistances;

        // This should be done once before the loop starts, at the place where initialPatristicDistances is first accessible.
        if (!initialized) {
            initialPatristicDistances = vector<double>(15, 1.0);
            initialized = true;
        }
        likelihood_t_1 = logLike;
#ifdef DEBUGMCMC
        cerr << "logLike " << likelihood_t_1 << endl;
#endif
        state_t_1.logLike = likelihood_t_1;

        double acceptance_prob = (state_t_1.logLike - state_t.logLike > 0) ? 1.0 : exp(state_t_1.logLike - state_t.logLike);
        double u = dis(gen);
        

        if (u <= acceptance_prob || iteration == 0) {

            for (auto p : state_t_1.positions_tree){
                mcmcdetail << std::setprecision(14) << p.pos->longname  << "\t" << state_t_1.logLike << '\t' << p.theta << '\t' <<  p.pos_branch << '\t' << "accepted" << '\t';

            }
            mcmcdetail << endl;
            
             
            if (iteration > params.burn){
                accept_count++;
                for (auto & p : state_t.positions_tree){
                    
                    mcmcout << setprecision(14) << p.pos->longname << '\t' << state_t.logLike << '\t' << p.theta << '\t' <<  p.pos_branch << '\t';
                }
                state_t_vec.emplace_back(state_t);
                mcmcout << endl;
                
#ifdef DEBUGMCMC        
                cerr << std::setprecision(16) << "\t" << state_t.logLike << '\t' << "proposal sd" <<  '\t' << proposal_sd << '\t' << acceptance_rate << endl;
#endif
            }
                                                   

            n_accept++;
            total_proposals++;
            state_t = state_t_1;
            
        } else {

            for (auto p : state_t_1.positions_tree){
                mcmcdetail << std::setprecision(14) << p.pos->longname  << "\t" << state_t_1.logLike << '\t' << p.theta << '\t' <<  p.pos_branch << '\t'<< "rejected" << '\t';

            }
            mcmcdetail << endl;
            if (iteration > params.burn)
            {
#ifdef DEBUGMCMC        
            cerr << "Rejected Log likelihood " << state_t_1.logLike << "  Current: " << state_t.logLike << "  Proposal SD: " << proposal_sd << endl;
#endif
           for (auto & p : state_t.positions_tree){
                mcmcout << setprecision(14) << p.pos->longname << '\t' << state_t.logLike << '\t' << p.theta << '\t' <<  p.pos_branch << '\t';
#ifdef DEBUGMCMC
                cerr << "proposal sd: " << proposal_sd << endl;
                cerr << "Current sources: " << std::setprecision(16) << (p.pos->longname.size() < 65 ? p.pos->longname : p.pos->longname.substr(0, 65)) \
                                         << p.pos->name << "  accept rate: " << acceptance_rate << " proportions " << state_t_1.proportions[0] << '\t' << state_t_1.proportions[1] <<endl;
#endif
                }
                mcmcout << endl;

                state_t_vec.emplace_back(state_t);
             }
                

                                          

            total_proposals++;
        }

        //get_proposal_sd(acceptance_rate, iteration, params.maxIter);
        acceptance_rate = static_cast<double>(n_accept) / total_proposals;
        //cerr << "acception rate " << acceptance_rate << endl;
    }

    return state_t_vec;

}




//////////////// START EUKA MCMC ///////////////////////////////////
// function to generate the proposal vector for the MCMC runs
const vector<long double> MCMC::generate_proposal(vector<long double> &current_vec, const double &alpha, const bool branch_pos){
	// checking that vector sums up to 1

	long double check = 0.0;
	for (size_t p = 0; p<current_vec.size(); p++){
#ifdef DEBUGGENERATEVEC
		cerr << current_vec.at(p) << endl;
#endif
		check += current_vec.at(p);
	}
#ifdef DEBUGGENERATEVEC
	cerr << "check "<< check << endl;
#endif
	long double lower = 0.99;
	long double upper = 1.01;


#ifdef DEBUGGENERATEVEC
	for (const auto &element:current_vec){
        cerr << "Current vec before log: "<< element << endl;
    }
#endif

        //if(!branch_pos){assert(check > lower && check < upper);}

	vector <long double> current_vec_log;
	// transform vector into log space.
	for (size_t q = 0; q<current_vec.size(); q++){
		current_vec_log.emplace_back(log(current_vec.at(q)));

	}
#ifdef DEBUGGENERATEVEC
	for (const auto &element:current_vec_log){
        cerr << "Current vec after log: "<< element << endl;

    }
#endif
    // generate random number generator
	std::random_device rd;
	std::mt19937 g(rd());
	// looping through the vector of log transformed distributions.
	//For each element we will sample from a normal distribution to get a new draw.
        vector<long double> projected_vec;

        if (!branch_pos) {

        vector<long double> proposal_vec;
	for (long double element:current_vec_log){
		std::normal_distribution<long double> d{element,alpha};

#ifdef DEBUGGENERATEVEC
		cerr << "exp proposal_vec " << exp(d(g)) << endl;
#endif
		proposal_vec.emplace_back(d(g));
	}

	// transforming the proposal_vec with the softmax function
	projected_vec = MCMC::softmax(proposal_vec);
                        }

        else{
        projected_vec = MCMC::sample_normal_euka(current_vec, alpha);
            }

#ifdef DEBUGGENERATEVEC
	for (auto element:projected_vec){
        cerr << "exp projected_vec: " << element << endl;
    }
#endif
	check = accumulate(projected_vec.begin(), projected_vec.end(), 0.0);
	lower = 0.99;
	upper = 1.01;
	// Check that we have successfully projected back onto the unit simplex

	if(!branch_pos){assert(check > lower && check < upper);}

	return projected_vec;
}


long double MCMC::get_proposal_likelihood(const vector <long double> &proposal_vec, vector<Clade *> * clade_vec, vector<int> &clade_list_id){

	long double proposal_log_likelihood = 0.0;
	vector<double> total_f_list;
    for (int i=0; i<clade_list_id.size(); i++){

    	total_f_list.emplace_back(clade_list_id.at(i));
        total_f_list.emplace_back(proposal_vec.at(i));
    }

    for (int j = 0; j<total_f_list.size(); j+=2){
        // Make sure we have an even number of elements
    	assert(total_f_list.size() % 2 == 0);

    	int vec_len = total_f_list.size()/2;
        double frac = total_f_list.at(j+1);
        double total_frac = 0.0;
    	for (int k = 1; k<clade_vec->at(total_f_list.at(j)*6+1)->clade_like.size(); k++){
		total_frac += log(((frac * clade_vec->at(total_f_list.at(j)*6+1)->clade_like.at(k)) + (clade_vec->at(total_f_list.at(j)*6+1)->clade_not_like.at(k)  * (1/334))));
    		//total_frac += log((frac * clade_vec->at(total_f_list.at(j)*6+1)->clade_like.at(k)) + (clade_vec->at(total_f_list.at(j)*6+1)->clade_not_like.at(k)/ vec_len));
#ifdef DEBUGGENERATEVEC
    		cerr << "total_frac " << total_frac << endl;
#endif

    	}

    	proposal_log_likelihood += total_frac;

    	}

#ifdef DEBUGGENERATEVEC
    	cerr << "proposal_log_likelihood: " << proposal_log_likelihood << endl;

#endif

    return proposal_log_likelihood;

	
}



vector<long double > MCMC::run(int iter, int burnin, double tol, const vector<long double> &init_vec, vector<Clade *> * clade_vec, vector<int> &clade_list_id){

	MCMC mcmc;

	vector <long double> current_best = init_vec;
	//vector <long double> current_best = {0.0909090909,0.0909090909, 0.0909090909, 0.0909090909, 0.0909090909,0.0909090909,0.0909090909,0.0909090909,0.0909090909,0.0909090909,0.0909090909};
	vector <long double> proposal_vec;

    long double current_log_likelihood = -9999999;
    double acceptance_prob = 0;
    double u=0;
    std::random_device rd;
    std::mt19937 gen(rd());

    struct mcmc_moves{
    	long double log_like;
    	vector <long double> abund_vec;
    };
#ifdef DEBUGGENERATEVEC
    ofstream outputFile("proposal_log_likelihood.txt", ios::trunc);
    outputFile << "-1" << "\t" << current_log_likelihood << '\t' << current_best[0] << '\t' << current_best[1] << endl;
#endif
    mcmc_moves move[iter];
    int no = 0;

    cerr << "Computing MCMC:" << endl;
	for (int iteration = 0; iteration<iter; iteration++){

		printprogressBarCerr( float(iteration + 1)/float(iter) );

		proposal_vec = mcmc.generate_proposal(current_best, 0.1, false);
        long double proposal_log_likelihood = mcmc.get_proposal_likelihood(proposal_vec, clade_vec, clade_list_id);

       // we are not adding proposal vectors to the struct before after the burin in period
		if (iteration > burnin){

        move[iteration].log_like = proposal_log_likelihood;
        move[iteration].abund_vec = proposal_vec;
         
    	}
        else{

        	continue; 
        }

        

#ifdef DEBUGGENERATEVEC
        outputFile << iteration << '\t' << proposal_log_likelihood << '\t' << proposal_vec[0] << '\t' << proposal_vec[1] <<'\t' << proposal_vec[2] << '\t' << proposal_vec[3] <<'\t' << '\t' << proposal_vec[4] << '\t' << proposal_vec[5] <<'\t' << '\t' << proposal_vec[6] << '\t' << proposal_vec[7] <<'\t' << '\t' << proposal_vec[8] << '\t' << proposal_vec[9] <<'\t' << '\t' << proposal_vec[10] << '\t';

        cerr << "proposal_log_likelihood " << proposal_log_likelihood << endl; 
#endif
        acceptance_prob = min((long double)(1.0), expl(proposal_log_likelihood-current_log_likelihood));
#ifdef DEBUGGENERATEVEC
        cerr << "acceptance_prob " << acceptance_prob << endl; 
#endif
        std::uniform_real_distribution<> dis(0, 1);
        u = dis(gen);
#ifdef DEBUGGENERATEVEC
        cerr << u << endl;
        //proposal_log_likelihood > current_log_likelihood
#endif
        if (u <= acceptance_prob || iteration == 0) {
#ifdef DEBUGGENERATEVEC
        	outputFile << "accept" << endl;
#endif 
#ifdef VERBOSE_MCMC
            cerr << "ACCEPTING proposal." << endl;
            cerr << "Proposal log likelihood: " << proposal_log_likelihood << endl;
#endif
            current_log_likelihood = proposal_log_likelihood;
            current_best = proposal_vec;
                                                    }
        else {
#ifdef DEBUGGENERATEVEC
        	outputFile << "reject" << endl; 
#endif
#ifdef VERBOSE_MCMC
            cerr << "REJECTING proposal" << endl;
#endif
            current_best = current_best;
             }
#ifdef VERBOSE_MCMC
        cerr << "\n\nCurrent log likelihood: " << current_log_likelihood << endl;
#endif
	}
	cerr<<endl;

#ifdef VERBOSE_MCMC
	cerr << "MCMC completed. The final log likelihood is: " << current_log_likelihood << endl; 
#endif


	
	int per85 = 0.85 * (iter - burnin); 
	int per95 = 0.95 * (iter - burnin);
	long double sums[proposal_vec.size()] = {0.0};
	vector<long double> posterior_estimate;
	vector<long double> sorted_clade; 

	// The posterior mean as well as the confidence intervalls will be calculated per clade (each clade is independent from each other)
	//We are lọoping through the abundance vector with j
	// 
	for (int j=0; j<proposal_vec.size(); j++){

		for (int i = burnin+1; i<iter; i++){
			
			sums[j] += move[i].abund_vec[j];
#ifdef DEBUGOUTPUT
			cerr << "before " <<move[i].abund_vec[j] <<endl;  
#endif		
			sorted_clade.emplace_back(move[i].abund_vec[j]);

		}
		// sorting the struct for highest posterior density intervall (HDI)

		sort(sorted_clade.begin(), sorted_clade.end());

		const int m = sorted_clade.size()/2;
		
		long double p = sorted_clade[m];


		// posterior point estimate for each clade (each fraction of the abdundance vector)
		//long double p = sums[j]/(iter-burnin);
#ifdef DEBUGOUTPUT
		cerr << "posterior_estimate " << p << endl; 
#endif 
		posterior_estimate.emplace_back(p);

		long double low_end_85 = quant(sorted_clade, 0.15);
		long double high_end_85 = quant(sorted_clade, 0.85);
		long double low_end_95 = quant(sorted_clade, 0.05);
		long double high_end_95 = quant(sorted_clade, 0.95);

		posterior_estimate.emplace_back(low_end_85);
		posterior_estimate.emplace_back(high_end_85);
		posterior_estimate.emplace_back(low_end_95); 
		posterior_estimate.emplace_back(high_end_95);

		sorted_clade.clear();


		
	}
	
	cerr<<".. done"<<endl;
	return posterior_estimate;

}

// =============================================================================
// TrailMix-specific additions below (ported from vgan_dev, adapted to this
// codebase's helper signatures). These are new methods/overloads; nothing
// above this point was touched.
// =============================================================================

// getRandomBool used to construct a std::mt19937 from a fresh seed for every call (624-word seeding + a full 624-word twist for
// one output) and is called for every source at every step of the loop that moves proposals back into the MCMC search space
// (10^8 - 6 x 10^8 steps per chain on small search spaces: 80-95 % of the chain's time). The first output of std::mt19937(s)
// depends on state words 0, 1 and 397 only, so it is computed from those (same seeding recurrence, same twist, same tempering as
// the standard specifies); MtFirstDraw hands exactly the outputs std::mt19937(s) would to the same uniform_int_distribution, falling
// back to a real std::mt19937 if the distribution ever asks for a second output. Same seed -> same bool, bit for bit.
static inline uint32_t mt19937_first_output(uint32_t s) {
    uint32_t x = s, x1 = 0;
    for (uint32_t i = 1; i <= 397; ++i) {
        x = 1812433253u * (x ^ (x >> 30)) + i;
        if (i == 1) x1 = x;
    }
    const uint32_t y = (s & 0x80000000u) | (x1 & 0x7fffffffu);
    uint32_t z = x ^ (y >> 1) ^ ((y & 1u) ? 0x9908b0dfu : 0u);
    z ^= z >> 11;
    z ^= (z << 7) & 0x9d2c5680u;
    z ^= (z << 15) & 0xefc60000u;
    z ^= z >> 18;
    return z;
}
struct MtFirstDraw {
    using result_type = std::mt19937::result_type;
    static constexpr result_type min() { return std::mt19937::min(); }
    static constexpr result_type max() { return std::mt19937::max(); }
    explicit MtFirstDraw(uint32_t s) : seed(s) {}
    result_type operator()() {
        if (n++ == 0) return mt19937_first_output(seed);
        if (!rest) { rest.reset(new std::mt19937(seed)); rest->discard(1); }
        return (*rest)();
    }
    uint32_t seed;
    unsigned n = 0;
    std::unique_ptr<std::mt19937> rest;
};

bool getRandomBool() {
    MtFirstDraw gen(mcmc_entropy_draw()); // = std::mt19937 gen(seed) (chain stream; hardware entropy only outside a chain)
    std::uniform_int_distribution<> distr(0, 1); // Define the range
    return distr(gen) != 0;
}


bool MCMC::is_in_pruned_set(spidir::Node* p, shared_ptr<Trailmix_struct> &dta) {

if (dta->in_pruned_set.find(p->longname) != dta->in_pruned_set.end()) {
    return true;
}

return false;

}


void MCMC::add_nodes_at_depth(spidir::Node* p, const int depth, shared_ptr<Trailmix_struct> &dta) {
    #ifdef DEBUG
    static std::ofstream debugFile("prune_debug.txt", std::ios::app);
    #endif

    // Base case: add the current node if the depth is less than or equal to the target depth
    if (depth >= 0) {
        dta->in_pruned_set.insert(p->longname);
        if (p->parent){dta->in_pruned_set.insert(p->parent->longname);}
        #ifdef DEBUG
        debugFile << "Added node: " << p->longname
                  << " at depth: " << depth
                  << " (reason: base case)" << std::endl;
                  if (p->parent){debugFile << " also adding parent: " << p->parent->longname << endl;}
        #endif
    }

    // Continue exploring if depth is greater than 0
    if (depth > 0) {
        // Explore the parent node if it exists
        if (p->parent) {
            #ifdef DEBUG
            debugFile << "Exploring parent of node: " << p->longname
                      << " at depth: " << depth << std::endl;
            #endif

            add_nodes_at_depth(p->parent, depth - 1, dta);
        }

        // Explore children nodes if it's not a leaf
        if (!p->isLeaf()) {
            for (int i = 0; i < p->nchildren; ++i) {
                spidir::Node* child = p->children[i];
                if (child) {
                    #ifdef DEBUG
                    debugFile << "Exploring child " << i
                              << " of node: " << p->longname
                              << " at depth: " << depth << std::endl;
                    #endif

                    add_nodes_at_depth(child, depth - 1, dta);
                } else {
                    #ifdef DEBUG
                    debugFile << "Child " << i
                              << " of node: " << p->longname
                              << " is null, skipping." << std::endl;
                    #endif
                }
            }
        } else {
            #ifdef DEBUG
            debugFile << "Node: " << p->longname
                      << " is a leaf, not exploring children." << std::endl;
            #endif
        }
    } else {
        #ifdef DEBUG
        debugFile << "Depth is 0 or less for node: " << p->longname
                  << ", no further exploration." << std::endl;
        #endif
    }
}

std::vector<MCMCiteration> MCMC::run_tree_proportion(RunTreeProportionParams &params, std::vector<MCMCiteration> &state_t_vec, const bdsg::HashGraph& graph, \
                               const vector<vector<string>> &nodepaths, string num, shared_ptr<Trailmix_struct> &dta, bool running_trailmix, int chain) {


    const unsigned int n_sources = params.sources.size();
    cerr << "number of sources " << n_sources << endl;
    if (n_sources > 10){throw runtime_error("We cannot handle this many sources");}

    unsigned int total_proposals = 0;
    unsigned long long prune_steps = 0;   // diagnostics: steps of the loop that moves proposals back into the search space
    unsigned int n_accept = 0;
    double acceptance_rate = 0.5;
    MCMCiteration state_t_1;
    double likelihood_t_1;
    std::random_device rd;
    {   // deterministic chain (ajvar --seed, or AJVAR_DEBUG_CHAIN_SEED in an AJVAR_DEBUG_HOOKS build; see mcmc_entropy_source in MCMC.h); default: hardware entropy
#ifdef AJVAR_DEBUG_HOOKS
        const char *dbg_seed = std::getenv("AJVAR_DEBUG_CHAIN_SEED");
#else
        const char *dbg_seed = nullptr;
#endif
        // Without a seed the chain used to take hardware entropy for every random draw (a std::random_device constructed per draw,
        // ~2.5 us each, twice per step of the prune loop). It now draws one 64-bit seed from hardware entropy and runs exactly the
        // seeded code path with it (statistically the same sampler; the seed is logged for diagnosis; --seed does not replay it, since it also seeds the damage/scan RNG and is shared by all chains).
        const bool fixed_seed = dbg_seed || mcmc_chain_seed_override() != 0;
        unsigned long long sd;
        if (fixed_seed) {
            sd = dbg_seed ? std::strtoull(dbg_seed, nullptr, 10) : mcmc_chain_seed_override();
        } else {
            do { sd = ((unsigned long long) rd() << 32) | (unsigned long long) rd(); } while (sd == 0);
        }
        static std::mt19937_64 chain_src;
        chain_src.seed(sd * 1000003ULL + (unsigned long long) chain);
        mcmc_entropy_source() = &chain_src;
        mcmc_sample_normal_seeded_gen().seed(mcmc_entropy(rd));
        if (!fixed_seed) cerr << "[chain " << (chain + 1) << "] no seed given: chain stream seed " << sd << " (chain index " << chain << ")" << endl;
    }
    std::mt19937 gen(mcmc_entropy(rd));
    std::srand(mcmc_entropy(rd));   // seed rand() ONCE per chain (see the note at the top of the iteration loop)
    std::uniform_real_distribution<> dis(0.0, 1.0);
    std::vector<PosTree> current_positions(n_sources);
    std::vector<double> random_numbers(n_sources);
    MCMCiteration state_t = initializeState(params, dta->seed);
    // Search-space membership per tree node, by node index, for the prune loop below (it called is_in_pruned_set, a std::set<string>
    // lookup, four times per step). 1 = in, 2 = out, 0 = not cached (a node whose index does not map back to it: set lookup as before).
    // The search space does not change during a chain.
    vector<char> inSpace;
    if (dta->tree) {
        inSpace.assign(dta->tree->nnodes, 0);
        for (int i = 0; i < dta->tree->nnodes; ++i) {
            spidir::Node *nd = dta->tree->nodes[i];
            if (nd && nd->name == i) inSpace[i] = is_in_pruned_set(nd, dta) ? 1 : 2;
        }
    }
    auto inS = [&](spidir::Node *p) -> bool {
        const int i = p->name;
        if (i >= 0 && i < (int) inSpace.size() && inSpace[i] && dta->tree->nodes[i] == p) return inSpace[i] == 1;
        return is_in_pruned_set(p, dta);
    };
    auto initial_state = state_t;
    state_t_vec.emplace_back(initial_state);

    // Written gzip-compressed (ogzstream, from libgab/gzstream) -- matches
    // the convention the older soibean-facing MCMC writer already uses
    // further up in this file, and what share/vgan/plottingScripts/
    // plot_trailmix_trees.py already checks for first (Result*_chain*.mcmc.gz)
    // before falling back to an uncompressed .mcmc. These files are one row
    // per MCMC iteration and can get large for long runs, so compressing
    // them is a meaningful size win with no downstream cost: nothing in
    // vgan itself reads them back, only external plotting/analysis tools do.
    ogzstream mcmcout;
    mcmcout.open((num+"Result"+to_string(n_sources)+"_chain"+to_string(chain)+".mcmc.gz").c_str(), ios::out);
    std::ios_base::sync_with_stdio(false);
    mcmcout.tie(nullptr);

    for (int sou = 1; sou< n_sources + 1; ++sou){
        mcmcout << "Source_" << sou << '\t' << "Node_" << sou << '\t' << "Loglikelihood" << '\t' << "proportion_" << sou << '\t' << "branch_position_derived_" << sou;
        if (sou != n_sources){mcmcout << '\t';}
    }
    mcmcout << endl;

    ogzstream mcmcdetail;
    // The file name used to be  Trace<k>.detail.mcmc.gz  for every chain, so each chain reopened (truncated) the previous
    // chain's file and only the last chain survived. The chain index is now part of the name.
    mcmcdetail.open((num+"Trace"+to_string(n_sources)+"_chain"+to_string(chain)+".detail.mcmc.gz").c_str(), ios::out);
    for (int sou = 1; sou< n_sources + 1; ++sou){
        mcmcdetail << "Source_" << sou << '\t' << "Node_" << sou << '\t' << "Likelihood" << '\t' << "proportion_" << sou << '\t' << \
                      "branch_position_derived_" << sou << '\t' << "Acceptance_prob" << '\t' << "Move";
        if (sou != n_sources){mcmcdetail << '\t';}
    }
    mcmcdetail << endl;

    for (unsigned int iteration = 0; iteration <= params.maxIter; iteration++) {

//{
//#pragma omp critical
        if (iteration % 1000 == 0){
            cerr << "Chain " << (chain + 1) << " of " << params.chains << ", iteration " << iteration << " of " << params.maxIter << endl;
                                  }
//}

        state_t_1 = state_t;

 get_proposal_sd(proposal_sd, acceptance_rate, iteration, params.maxIter, params.burn);

// (srand(time(0)) used to be here, i.e. re-seeded at EVERY iteration: all rand() calls made within the same wall-clock second
// -- which source to move, the random float, which child to enter at a fork in updatePosition -- replayed the same sequence.
// The generator is now seeded once, before the loop.)

// Choose a random component index
unsigned int componentIndex = std::rand() % state_t_1.n_components;

float randomFloat = 0.01 + static_cast<float>(rand()) / (static_cast<float>(RAND_MAX/(0.99 - 0.01)));

            if (state_t_1.positions_tree[componentIndex].pos->longname == "Node1"){
                int num_children = state_t_1.positions_tree[componentIndex].pos->nchildren;
                int random_index = rand() % num_children;
                state_t_1.positions_tree[componentIndex].pos = state_t_1.positions_tree[componentIndex].pos->children[random_index];
                                                                                  }

            // Determine the mean based on the iteration
            double proposal_mean = state_t_1.positions_tree[componentIndex].pos_branch;
            std::normal_distribution<double> distribution_bl(proposal_mean, proposal_sd);
            double proposed_position = distribution_bl(gen);
            if (proposed_position < 0.0) {
                if (state_t_1.positions_tree[componentIndex].pos->parent == nullptr) {

                    const auto rootChildren = state_t_1.positions_tree[componentIndex].pos->children;
                    // uniform_int_distribution is INCLUSIVE at both ends, so the upper limit must be nchildren - 1
                    // (it was nchildren, which can select one past the last child).
                    std::uniform_int_distribution<int> distribution(0, state_t_1.positions_tree[componentIndex].pos->nchildren - 1);
                    const unsigned int selectedChildIndex = distribution(gen);
                    state_t_1.positions_tree[componentIndex].pos = rootChildren[selectedChildIndex];
                    double proposed_position_abs = abs(proposed_position);
                    state_t_1.positions_tree[componentIndex].pos_branch = proposed_position_abs;
                } else {
                        // proposed_position is the NEW absolute position on the branch (drawn around the current one) and is
                        // negative here, so the source must move back by (current position - proposed position), i.e. the
                        // distance to the start of the branch plus the overshoot |proposed_position|. It used to move back by
                        // only |proposed_position|, which made the backward and forward moves different kernels.
                        updatePosition(state_t_1.positions_tree[componentIndex], state_t_1.positions_tree[componentIndex].pos_branch - proposed_position, false);
                }
            } else {
                if (proposed_position > state_t_1.positions_tree[componentIndex].pos_branch) {
                    if (state_t_1.positions_tree[componentIndex].pos->isLeaf() && state_t_1.positions_tree[componentIndex].pos_branch == 0.9999999) {
                        continue;
                    } else {
                        // Forward by the DIFFERENCE between the proposed and the current position. It used to move forward by the
                        // full proposed position (e.g. from 0.50 with proposal 0.52 it moved by 0.52 instead of 0.02), so the
                        // forward kernel was much wider than the backward one and the proposal was not symmetric; the acceptance
                        // ratio has no Hastings correction, so the chain did not target the posterior. With displacements measured
                        // from the current position the proposal is a symmetric random walk on the tree.
                        updatePosition(state_t_1.positions_tree[componentIndex], proposed_position - state_t_1.positions_tree[componentIndex].pos_branch, true);
                    }
                } else {
                    state_t_1.positions_tree[componentIndex].pos_branch = proposed_position;
                       }
            }

        std::vector<double> tmp_theta;
        for (auto& p : state_t_1.positions_tree) {
            tmp_theta.emplace_back(p.theta);
        }

        tmp_theta = sample_normal(tmp_theta, 0.1);
        for (int idx = 0; idx < current_positions.size(); ++idx) {
            state_t_1.positions_tree[idx].theta = tmp_theta[idx];
        }


        state_t_1.proportions = tmp_theta;
        vector<string> pathNames;
        vector<string> parentpathNames;

        if (state_t_1.positions_tree.empty()){throw runtime_error("TREE POSITIONS ARE EMPTY");}

const int max_prune_iterations = 100000;
bool pruned = false; // Initially, we do not know if it's pruned, so set to false
unsigned int iteration_counter = 0; // Ensure iteration_counter is defined outside the loop
set<int> depths_used;

if (dta->depth != -1){

while (!pruned && iteration_counter < max_prune_iterations) {

 pruned = true;

    // Check if all positions are pruned
    for (auto &p : state_t_1.positions_tree) {
        if (!inS(p.pos)) {
            pruned = false; // Found an unpruned position
        }
    }

     // Check if all positions are pruned
    for (auto &p : state_t_1.positions_tree) {
        if (p.pos->parent){
           if (!inS(p.pos->parent)) {
               pruned = false; // Found an unpruned position
           }
                          }
    }

    // Exit the while loop if all positions are pruned
    if (pruned) {
        break;
    }

    // If not all positions are pruned, modify them
    for (auto &p : state_t_1.positions_tree) {
        bool random_bool = getRandomBool();
        double proposal_mean = p.pos_branch;
        std::normal_distribution<double> distribution_bl(proposal_mean, proposal_sd);
        double proposed_position = distribution_bl(gen);

        if (proposed_position < 0.0) {
            proposed_position *= -1;
            //std::cerr << "Negative position adjusted: " << proposed_position << std::endl;
        }

        updatePosition(p, proposed_position, random_bool);
        //std::cerr << "Position updated: " << proposed_position << std::endl;
    }

    iteration_counter++; // Increment at the end of each iteration
    ++prune_steps;

    if (iteration_counter == max_prune_iterations) {
        //std::cerr << "MAX PRUNE ITERATIONS REACHED. Proceeding with current positions." << std::endl;
    }
}

    // Check if all positions are pruned
    for (auto &p : state_t_1.positions_tree) {
        //if (!is_in_pruned(p.pos, dta->depth, dta, depths_used_placeholder)) {
         if (!inS(p.pos)) {
            pruned = false; // Found an unpruned position
          }

         if (p.pos->parent){
             if(!inS(p.pos->parent)){
                 pruned = false;
             }
         }
    }

}

         for (auto & p : state_t_1.positions_tree){
                pathNames.emplace_back(p.pos->longname);

            if (p.pos->parent != nullptr) {
                parentpathNames.emplace_back(p.pos->parent->longname);

            }else{
                //cerr << "placing back parent: " << p.pos->longname << endl;
                 if (p.pos->longname == ""){
                cerr << "Node number: " << p.pos->name << endl;
                throw runtime_error("Longname is empty 2");
                                           }
                parentpathNames.emplace_back(p.pos->longname);
            }
        }

        double logLike = eval_state_loglik(params, state_t_1, pathNames, parentpathNames, pruned, dta, nullptr);

#ifdef VERBOSE_MCMC
         //if (logLike >= 0.0){throw runtime_error("SINGLE SOURCE SHOULDNT HAPPEN");}
         if (iteration % 100 == 1){
            cerr << endl;
            cerr << setprecision(16) << "proposal SD: " << proposal_sd << "  acceptance rate: " << acceptance_rate << endl;
            cerr << "proposed log lik: " << setprecision(16) << logLike << "      current:  " << state_t_1.logLike << endl;
            for (auto & p : state_t_1.positions_tree){
                cerr << "BEST SOURCE: " << dta->originalPathNames[p.pos->longname] << " proportion: " << p.theta << "  pos on branch: " << p.pos_branch << endl;
                                                   }
                                  }
#endif

        likelihood_t_1 = logLike;
        state_t_1.logLike = likelihood_t_1;
        //double acceptance_prob = (state_t_1.logLike - state_t.logLike > 0) ? 1.0 : exp((state_t_1.logLike - state_t.logLike));
double acceptance_prob = (std::isinf(state_t_1.logLike) && state_t_1.logLike < 0) || (std::isinf(state_t.logLike) && state_t.logLike < 0)
    ? 0.0
    : (state_t_1.logLike - state_t.logLike > 0) ? 1.0 : exp(state_t_1.logLike - state_t.logLike);

        acceptance_prob = max(acceptance_prob, 0.00001);
        acceptance_prob = min(acceptance_prob, 0.99999);
        const double u = dis(gen);

        if (u <= acceptance_prob || iteration == 0) {

            if (iteration > params.burn){
                int source_counter=0;
                for (auto & p : state_t_1.positions_tree){

                    // state_t is still the PREVIOUS state here; the row holds the parameters of the NEW state (state_t_1), so its
                    // log-likelihood must be state_t_1.logLike (it used to log the previous state's value).
                    mcmcout << setprecision(14) << dta->originalPathNames[p.pos->longname] << '\t' << p.pos->name  << '\t' << state_t_1.logLike << '\t' << p.theta << '\t' << p.pos_branch;
                    mcmcdetail << std::setprecision(14) << dta->originalPathNames[p.pos->longname]  << '\t' << p.pos->name  << '\t' << state_t_1.logLike << '\t' << p.theta << \
                                                   '\t' <<  p.pos_branch << '\t' << acceptance_prob << '\t' << "accepted";

                    source_counter++;

                    if (source_counter < state_t.positions_tree.size()){mcmcdetail << '\t'; mcmcout << '\t';}

                }
                mcmcout << endl;
                mcmcdetail << endl;
            }

            n_accept++;
            total_proposals++;
            state_t = state_t_1;
            if (iteration >= params.burn) {
            state_t_vec.emplace_back(state_t_1);
                                          }
        } else {

            if (iteration > params.burn) {
    int total_positions = state_t.positions_tree.size();

    // Output for current state's positions
    for (auto &p : state_t.positions_tree) {
        mcmcout << std::setprecision(14) << dta->originalPathNames[p.pos->longname] << '\t' << p.pos->name << '\t'
                << state_t.logLike << '\t' << p.theta << '\t' << p.pos_branch;

        if (&p != &state_t.positions_tree.back()) mcmcout << '\t'; // No tab after last element
    }
    mcmcout << std::endl;

    // Output for previous state's positions
    for (auto &p : state_t_1.positions_tree) {
        mcmcdetail << std::setprecision(14) << dta->originalPathNames[p.pos->longname] << '\t'
                   << p.pos->name << '\t' << state_t_1.logLike << '\t'
                   << p.theta << '\t' << p.pos_branch << '\t' << acceptance_prob << '\t' << "rejected";

        if (&p != &state_t_1.positions_tree.back()) mcmcdetail << '\t'; // No tab after last element
    }
    mcmcdetail << std::endl;
}

            // A rejected proposal means the chain STAYS in state_t for this iteration, so that state must be counted again.
            // state_t_vec used to get a row only on acceptance, so the summary statistics (BaseProportionEstimates.txt,
            // BranchEstimate.txt, ESS, R-hat) were computed over accepted states only, which is not a sample from the posterior
            // (states from which moves are rarely accepted were under-counted). The .mcmc.gz files already had one row per iteration.
            if (iteration >= params.burn) {
                state_t_vec.emplace_back(state_t);
            }

            total_proposals++;
        }

        acceptance_rate = static_cast<double>(n_accept) / total_proposals;
    }

//for (auto & p : state_t.positions_tree){
//    if (p.pos->longname != ""){
//        dta->paths_to_surject.emplace_back(p.pos->longname);
//                              }
//}

if (state_t_vec.empty()){
cerr << "State_t_vec is empty!" << endl;
//throw runtime_error("State_t_vec is empty!");
}
if (!params.align->empty() && (*params.align)[0]->tm) {
    const tmpc::Model &TM = *(*params.align)[0]->tm;
    size_t kept = 0;
    for (char c : TM.keep) kept += c;
    cerr << "[chain " << (chain + 1) << "] path membership built on first visit for " << TM.nBuilt << " of " << kept
         << " precomputed paths (" << TM.keep.size() << " in the path list); likelihood evaluations " << tmCache.evals
         << ", per-source sums reused " << tmCache.hits << ", computed " << tmCache.misses << "; prune-loop steps " << prune_steps
         << "; evaluations with a missing parent path " << tmMissingEvals << endl;
}

return state_t_vec;

}
// The sampler's likelihood of one state (formerly inline in run_tree_proportion; same OpenMP loop and reduction, same order of
// operations per read). The per-read data come from the compact precompute (TMPrecompute.h): a path's columns are the read's
// columns with the supported/unsupported case chosen per chunk by the path's membership bit set. Lookup semantics of the old
// unordered_map<path, ...> are kept: a name absent from the precompute contributes nothing; the multi-source child lookup used
// operator[] and so inserted it (tmInserted), the parent lookups print "Missing key in detailMap" when it is absent.
// Kernel (bit-identical): the HKY rows are built once per branch time (tmHkyTable), the per-read sums of a source whose node and
// branch position did not change are taken from tmCache (multi-source branch), per-source constants (log of the branch position
// and of the proportion) are computed once (same calls, same arguments).
double MCMC::eval_state_loglik(RunTreeProportionParams &params, MCMCiteration &state_t_1, const vector<string> &pathNames, const vector<string> &parentpathNames,
                               bool pruned, shared_ptr<Trailmix_struct> &dta, vector<double> *per_read) {
    const vector<AlignmentInfo*> &reads = *(params.align);
    const tmpc::Model *M = reads.empty() ? nullptr : reads[0]->tm.get();
    const size_t k = pathNames.size();
    const long n = (long) reads.size();
    // the paths of the current state (the "vicinity"): slot and membership, built here (single-threaded) on first visit
    vector<int> cslot(k, -1), pslot(k, -1);
    vector<const uint64_t*> cbits(k, nullptr), pbits(k, nullptr);
    if (M) {
        for (size_t y = 0; y < k; ++y) {
            cslot[y] = M->slot(pathNames[y]);
            pslot[y] = M->slot(parentpathNames[y]);
            if (cslot[y] >= 0 && M->keep[cslot[y]]) cbits[y] = M->membership(cslot[y]);
            if (pslot[y] >= 0 && M->keep[pslot[y]]) pbits[y] = M->membership(pslot[y]);
        }
    }
    if (per_read) per_read->assign(reads.size(), 0.0);
    vector<unsigned char> missP(k, 0);   // a read's parent path was missing (set inside the read loops)
    auto report_missing = [&]() {
        bool any = false;
        for (size_t y = 0; y < k; ++y) {
            if (!missP[y]) continue;
            any = true;
            if (tmMissingReported.insert(parentpathNames[y]).second)
                cerr << "Missing key in detailMap: " << parentpathNames[y] << " (printed once per name and chain)" << endl;
        }
        if (any) ++tmMissingEvals;
    };
    const double minLogValue = log(0.0000000001); // Lower bound to prevent extremely small values
    const double maxLogValue = log(0.9999999999); // Upper bound
    double logLike = 0.0;
    if (n == 0) return logLike;
    ++tmCache.evals;

    if (k == 1) {
        ////////////////////////////////////////////////////////// SINGLE SOURCE //////////////////////////////////////////////////////
        const double t = state_t_1.positions_tree[0].pos->dist;
        const double t1 = state_t_1.positions_tree[0].pos_branch * t;
        const double t2 = t - t1;
        TMHky Hc, Hp;
        tmHkyTable(params, t2, Hc);
        tmHkyTable(params, t1, Hp);
        const bool anc = dta->is_ancient_vec[0];
        const double lpb = log(state_t_1.positions_tree[0].pos_branch);
        const double l1pb = log(1 - state_t_1.positions_tree[0].pos_branch);

        #pragma omp parallel for num_threads(dta->n_threads) reduction(+:logLike)
        for (long j = 0; j < n; ++j)
        {
            AlignmentInfo *read = reads[j];
            const tmpc::Read &R = M->store->reads[read->tmRead];
            double readLogLike =  0.0;
            double readLogLikeP = 0.0;
            // ajvar precomputes only the pruned paths: a missing key adds no term (the proposal lies outside the search space and
            // is rejected by the pruned check, logLike = -max)
            if (tmPresent(read, cslot[0], pathNames[0])) {
                tmPathAddTab(readLogLike, *M, R, cbits[0], Hc, anc);
            }
            if (readLogLike > maxLogValue) {
                readLogLike = maxLogValue;
            } else if (readLogLike < minLogValue) {
                readLogLike = minLogValue;
            }
            if (!tmPresent(read, pslot[0], parentpathNames[0])) {
                #pragma omp atomic write
                missP[0] = 1;   // reported after the loop (once per name per chain)
            } else {
                tmPathAddTab(readLogLikeP, *M, R, pbits[0], Hp, anc);
            }
            if (readLogLikeP > maxLogValue) {
                readLogLikeP = maxLogValue;
            } else if (readLogLikeP < minLogValue) {
                readLogLikeP = minLogValue;
            }
            double interc2 = lpb + readLogLike;
            double interp2 = l1pb + readLogLikeP;
            double max_val = std::max(interc2, interp2);
            double inter = max_val + log(exp(interc2 - max_val) + exp(interp2 - max_val));

            logLike += inter;
            if (per_read) (*per_read)[j] = inter;

            if (!pruned && dta->depth != -1){logLike = -std::numeric_limits<double>::max();}
        }
        report_missing();
        return logLike;
    }
    if (k < 2) return logLike;

    ////////////////////////////////////////////////////////// MULTI SOURCE (k >= 2) //////////////////////////////////////////////////
    // Mixture over the sources: per read  log sum_y theta_y [ bp_y P(read | child path, t2) + (1 - bp_y) P(read | parent path, t1) ].
    // Per source: branch times as before (t = 0 -> 1e-8). A branch position of exactly 1.0 is set to 0.999999 by the first read
    // the loop processes (read 0 with one thread): that read used t1 = t, the others t1 = 0.999999 t, all use log(0.999999).
    struct Src {
        TMHky Hc, Hp, Hc0, Hp0;   // tables for t2 / t1 (and, bp == 1.0, for read 0)
        bool first_special = false;
        bool anc = false;
        double lpb, l1pb, lth;
        TMCacheEntry *hit = nullptr, *fill = nullptr;
    };
    vector<Src> S(k);
    // cache validity: same precompute, same reads, same base frequencies
    {
        std::array<double, 7> fk = {params.freqs['R'], params.freqs['Y'], params.freqs['M'], params.freqs['A'], params.freqs['C'], params.freqs['G'], params.freqs['T']};
        if (tmCache.model != (const void *) M || tmCache.uid != M->uid || tmCache.align != (const void *) params.align || tmCache.n != (size_t) n
            || memcmp(fk.data(), tmCache.freq.data(), sizeof(double) * 7) != 0) {
            tmCache.model = (const void *) M; tmCache.uid = M->uid; tmCache.align = (const void *) params.align; tmCache.n = (size_t) n; tmCache.freq = fk;
            tmCache.src.clear();
        }
        if (tmCache.src.size() < k) tmCache.src.resize(k);
    }
    for (size_t y = 0; y < k; ++y) {
        Src &s = S[y];
        double t = state_t_1.positions_tree[y].pos->dist;
        if (t == 0.0) { t = 0.00000001; }
        const double bp0 = state_t_1.positions_tree[y].pos_branch;
        double t1 = bp0 * t;
        double t2 = t - t1;
        s.anc = dta->is_ancient_vec[y];
        if (bp0 == 1.0) {
            s.first_special = true;
            tmHkyTable(params, t2, s.Hc0);
            tmHkyTable(params, t1, s.Hp0);
            state_t_1.positions_tree[y].pos_branch = 0.999999;
            t1 = state_t_1.positions_tree[y].pos_branch * t;
            t2 = t - t1;
        }
        const double bp = state_t_1.positions_tree[y].pos_branch;
        s.lpb = log(bp);
        s.l1pb = log(1 - bp);
        s.lth = log(state_t_1.proportions[y]);
        // cache lookup (not for the bp == 1.0 case: its read 0 differs from the others)
        uint64_t bits; memcpy(&bits, &bp, sizeof bits);
        const void *node = (const void *) state_t_1.positions_tree[y].pos;
        auto &ent = tmCache.src[y];
        if (!s.first_special) {
            for (auto &e : ent)
                if (e.valid && e.node == node && e.bpBits == bits && e.anc == s.anc) { s.hit = &e; break; }
        }
        if (s.hit) {
            s.hit->stamp = ++tmCache.clock;
            ++tmCache.hits;
        } else {
            ++tmCache.misses;
            tmHkyTable(params, t2, s.Hc);
            tmHkyTable(params, t1, s.Hp);
            if (!s.first_special) {
                TMCacheEntry &e = (!ent[0].valid || (ent[1].valid && ent[0].stamp <= ent[1].stamp)) ? ent[0] : ent[1];
                e.valid = false;
                e.node = node; e.bpBits = bits; e.anc = s.anc;
                e.rl.resize(n); e.rlp.resize(n);
                s.fill = &e;
            }
        }
    }

        #pragma omp parallel for num_threads(dta->n_threads) reduction(+:logLike)
        for (long j = 0; j < n; ++j)
        {
            AlignmentInfo *read = reads[j];
            const tmpc::Read &R = M->store->reads[read->tmRead];
            double inter = -std::numeric_limits<double>::infinity();

    for (unsigned int y = 0; y < k; ++y) {
        const Src &s = S[y];
        double readLogLike = 0.0;
        double readLogLikeP = 0.0;
        if (s.hit) {
            readLogLike = s.hit->rl[j];
            readLogLikeP = s.hit->rlp[j];
        } else {
            const bool r0 = s.first_special && j == 0;
            // child path: the old loop condition used detailMap[path] (operator[]), which inserted an absent name
            if (!tmPresent(read, cslot[y], pathNames[y])) {
                read->tmInserted.push_back(pathNames[y]);
            } else {
                tmPathAddTab(readLogLike, *M, R, cbits[y], r0 ? s.Hc0 : s.Hc, s.anc);
            }
            if (readLogLike > maxLogValue) {
                readLogLike = maxLogValue;
            } else if (readLogLike < minLogValue) {
                readLogLike = minLogValue;
            }
            if (!tmPresent(read, pslot[y], parentpathNames[y])) {
                #pragma omp atomic write
                missP[y] = 1;   // reported after the loop (once per name per chain)
            } else {
                tmPathAddTab(readLogLikeP, *M, R, pbits[y], r0 ? s.Hp0 : s.Hp, s.anc);
            }
            if (readLogLikeP > maxLogValue) {
                readLogLikeP = maxLogValue;
            } else if (readLogLikeP < minLogValue) {
                readLogLikeP = minLogValue;
            }
            if (s.fill) { s.fill->rl[j] = readLogLike; s.fill->rlp[j] = readLogLikeP; }
        }

        double interc2 = s.lpb + readLogLike;
        double interp2 = s.l1pb + readLogLikeP;
        double inter2 = oplusnatl(interc2, interp2);
        auto intersum = inter2 + s.lth;
        inter = oplusInitnatl(inter, intersum);

        if (!pruned && dta->depth != -1){logLike = -std::numeric_limits<double>::max();}
    }
    logLike += inter;
    if (per_read) (*per_read)[j] = inter;
        }
    for (size_t y = 0; y < k; ++y) if (S[y].fill) { S[y].fill->valid = true; S[y].fill->stamp = ++tmCache.clock; }
    report_missing();
    return logLike;
}

#ifdef AJVAR_DEBUG_HOOKS
// Verification harness (debug_score.h): the chain's likelihood of one state with one thread, as in ajvar's forked chains.
// `pruned` is the result of the prune loop's final check.
double MCMC::debug_state_loglik(RunTreeProportionParams &params, MCMCiteration &state_t_1, shared_ptr<Trailmix_struct> &dta, vector<double> &per_read) {
    vector<string> pathNames;
    vector<string> parentpathNames;
    bool pruned = true;
    for (auto &p : state_t_1.positions_tree) {
        if (!is_in_pruned_set(p.pos, dta)) pruned = false;
        if (p.pos->parent && !is_in_pruned_set(p.pos->parent, dta)) pruned = false;
    }
    for (auto & p : state_t_1.positions_tree) {
        pathNames.emplace_back(p.pos->longname);
        if (p.pos->parent != nullptr) {
            parentpathNames.emplace_back(p.pos->parent->longname);
        } else {
            if (p.pos->longname == "") {
                cerr << "Node number: " << p.pos->name << endl;
                throw runtime_error("Longname is empty 2");
            }
            parentpathNames.emplace_back(p.pos->longname);
        }
    }
    const int saved_threads = dta->n_threads;
    dta->n_threads = 1;
    double ll = 0;
    try {
        ll = eval_state_loglik(params, state_t_1, pathNames, parentpathNames, pruned, dta, &per_read);
    } catch (...) { dta->n_threads = saved_threads; throw; }
    dta->n_threads = saved_threads;
    return ll;
}
#endif // AJVAR_DEBUG_HOOKS
