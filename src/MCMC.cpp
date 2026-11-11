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

    
    // [FIX 14] The files used to be opened in append mode for every chain, so the header was repeated for each chain and a
    // rerun with the same output prefix added to the old results. The first chain (0) of each k now truncates the file and
    // writes the header once; later chains append.
    // OLD: estimatesFile.open(num+"ProportionEstimates"+to_string(k)+".txt", std::ios::app | std::ios::out);
    // OLD: branchestimateFile.open(num+"BranchEstimate"+to_string(k)+".txt", std::ios::app | std::ios::out);
    const bool firstChain = (chain == 0);
    const std::ios::openmode outMode = firstChain ? (std::ios::out | std::ios::trunc) : (std::ios::out | std::ios::app);
    estimatesFile.open(num+"ProportionEstimates"+to_string(k)+".txt", outMode);
    branchestimateFile.open(num+"BranchEstimate"+to_string(k)+".txt", outMode);


    // Check if the files are open
    if (!estimatesFile.is_open() || !branchestimateFile.is_open()) {
        std::cerr << "Failed to open the files." << std::endl;
        // Handle error appropriately
    }
    // Write column names to both files (once, by the first chain).
    if (firstChain) {
        estimatesFile << "Source\tChain\tMean Proportion Estimate\t5% CI\tMedian Proportion Estimate\t95% CI\tEffective Sample Size\tAutocorrelation\tVariance\n";
        branchestimateFile << "Source\tChain\tMean Branch Position\t5% CI\tMedian Branch Position\t95% CI\tEffective Sample Size\tAutocorrelation\tVariance\tEffective Sample Size for the source estimation\n";
    }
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
            // [FIX 13] no empty entry for every visited branch any more: only the branch a source is reported under (below) gets
            // statistics, so soibean.cpp's R-hat code never sees branches without data.
            // OLD: if (branchStatisticsMap.find(branchName) == branchStatisticsMap.end()) { branchStatisticsMap[branchName] = vector<vector<double>>(); }
            
           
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
    static std::mt19937 generator(std::random_device{}());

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




// [FIX 15] soibean's copy of updatePosition (which stays unchanged for TrailMix), written so that the move is a symmetric random
// walk on the tree and needs no Hastings term. A position is (pos, pos_branch): pos_branch is the fraction along the branch
// from pos->parent (0) to pos (1); distances are in units of branches, as before. Differences to updatePosition:
//  * At every junction the walk continues on one of the OTHER branches meeting there, chosen uniformly. Going up from a node
//    X to its parent P this is P's own branch or a sibling of X (updatePosition only offered the siblings when X was an
//    internal node, so a jump onto a leaf could never be reversed, and a leaf went up with probability 1 against 1/nchildren
//    for the way down). Going down past a node it is one of its children, as before.
//  * After switching to a sibling, the distance still to go is the remaining distance, not the original move distance.
//  * The root of the unrooted tree has no branch of its own (dist 0), so its junction connects only its children; a source
//    is never placed on the root itself (a starting position on the root is moved to the root end of a child branch).
//  * Leaves reflect the walk, as before. Branch choices use the chain's own generator instead of rand().
void MCMC::updatePositionSoibean(PosTree &current_position, double move_distance, bool move_forward, std::mt19937 &gen) {
    if (current_position.pos == nullptr) {
        throw std::runtime_error("Error: current position pointer is null.");
    }
    if (current_position.pos_branch < 0.0 || current_position.pos_branch > 1.0) {
        throw std::runtime_error("Error: Initial pos_branch is out of valid range.");
    }
    if (move_distance < 0.0) {
        throw std::runtime_error("Error: move distance cannot be negative.");
    }
    if (current_position.pos->parent == nullptr) {
        if (current_position.pos->nchildren <= 0) {
            throw std::runtime_error("Error: the tree consists of a single node.");
        }
        std::uniform_int_distribution<int> pick(0, current_position.pos->nchildren - 1);
        current_position.pos = current_position.pos->children[pick(gen)];
        current_position.pos_branch = 0.0;
    }

    double remaining = move_distance;
    size_t steps = 0;
    while (remaining > 0.0) {
        if (++steps > 10000000) {
            throw std::runtime_error("Error: updatePositionSoibean did not terminate.");
        }
        if (move_forward) {
            if (current_position.pos_branch + remaining < 1.0) {
                current_position.pos_branch += remaining;
                remaining = 0.0;
                break;
            }
            remaining -= (1.0 - current_position.pos_branch);
            if (current_position.pos->nchildren <= 0 || current_position.pos->children == nullptr) {
                // leaf: reflect
                current_position.pos_branch = 1.0;
                move_forward = false;
                continue;
            }
            std::uniform_int_distribution<int> pick(0, current_position.pos->nchildren - 1);
            current_position.pos = current_position.pos->children[pick(gen)];
            current_position.pos_branch = 0.0;
        } else {
            if (current_position.pos_branch - remaining > 0.0) {
                current_position.pos_branch -= remaining;
                remaining = 0.0;
                break;
            }
            remaining -= current_position.pos_branch;
            spidir::Node* parent = current_position.pos->parent;
            std::vector<spidir::Node*> options;
            if (parent->parent != nullptr) {
                options.push_back(parent);   // continue upwards on the parent's own branch (the root has none)
            }
            for (int c = 0; c < parent->nchildren; ++c) {
                if (parent->children[c] != current_position.pos) {
                    options.push_back(parent->children[c]);
                }
            }
            if (options.empty()) {
                // root with a single child: reflect
                current_position.pos_branch = 0.0;
                move_forward = true;
                continue;
            }
            std::uniform_int_distribution<int> pick(0, static_cast<int>(options.size()) - 1);
            spidir::Node* chosen = options[pick(gen)];
            if (chosen == parent) {
                current_position.pos = parent;
                current_position.pos_branch = 1.0;   // lower end of the parent's branch, keep moving up
            } else {
                current_position.pos = chosen;       // sibling: enter at its upper end and move down
                current_position.pos_branch = 0.0;
                move_forward = true;
            }
        }
    }
    if (current_position.pos_branch < 0.0 || current_position.pos_branch > 1.0) {
        throw std::runtime_error("Error: pos_branch is out of valid range after movement.");
    }
}

// [FIX 15] soibean's proportion proposal (sample_normal stays unchanged for TrailMix): move mass d ~ N(0, sd) from one source
// to another (ordered pair chosen uniformly). Symmetric, keeps the sum at 1; if a proportion would leave [0,1] the
// proportions are returned unchanged (a self-transition, which keeps the proposal symmetric).
std::vector<double> MCMC::sample_proportions_soibean(const std::vector<double>& x, double sd, std::mt19937 &gen) {
    std::vector<double> result = x;
    const int n = static_cast<int>(result.size());
    if (n < 2) {
        return result;
    }
    std::uniform_int_distribution<int> pick_i(0, n - 1);
    std::uniform_int_distribution<int> pick_j(0, n - 2);
    const int i = pick_i(gen);
    int j = pick_j(gen);
    if (j >= i) {
        ++j;
    }
    std::normal_distribution<double> step(0.0, sd);
    const double d = step(gen);
    const double new_i = result[i] + d;
    const double new_j = result[j] - d;
    if (new_i < 0.0 || new_i > 1.0 || new_j < 0.0 || new_j > 1.0) {
        return result;
    }
    result[i] = new_i;
    result[j] = new_j;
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
    std::mt19937 gen(rd());   // one generator per chain; also drives the branch choices in updatePositionSoibean (no rand())
    std::uniform_real_distribution<> dis(0.0, 1.0);
    std::vector<PosTree> current_positions(n_sources);
    std::vector<double> random_numbers(n_sources);
    MCMCiteration state_t = initializeState(params);
    int accept_count = 0;

    // [FIX 15] Starting state for the symmetric moves below.
    //  * Proportions must sum to 1, because sample_proportions_soibean only moves mass between two sources (it used to be
    //    renormalised by sample_normal at iteration 0).
    //  * The root of the (unrooted) tree has no branch of its own (dist 0), so updatePositionSoibean never moves onto it; a
    //    source that starts on the root is put at the root end (pos_branch 0) of one of its child branches instead, which is
    //    the same point of the tree.
    {
        double theta_sum = 0.0;
        for (const auto &p : state_t.positions_tree) { theta_sum += max(0.0, p.theta); }
        for (size_t idx = 0; idx < state_t.positions_tree.size(); ++idx) {
            auto &p = state_t.positions_tree[idx];
            p.theta = (theta_sum > 0.0) ? max(0.0, p.theta) / theta_sum : 1.0 / state_t.positions_tree.size();
            if (p.pos->parent == nullptr && p.pos->nchildren > 0) {
                std::uniform_int_distribution<int> pick(0, p.pos->nchildren - 1);
                p.pos = p.pos->children[pick(gen)];
                p.pos_branch = 0.0;
            }
        }
        state_t.proportions.clear();
        for (const auto &p : state_t.positions_tree) { state_t.proportions.push_back(p.theta); }
    }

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
    // [FIX 14] "_chain" separator: Result110 could be k=1/chain 10 or k=11/chain 0
    // OLD: mcmcout.open((num+"Result"+to_string(n_sources)+to_string(chainindex)+".mcmc").c_str(), ios::out);
    mcmcout.open((num+"Result"+to_string(n_sources)+"_chain"+to_string(chainindex)+".mcmc").c_str(), ios::out);
    for (int sou = 1; sou< n_sources + 1; ++sou){
        mcmcout << "Source_" << sou << '\t' << "Log-likelihood" << '\t' << "proportion" << '\t' << "branch_position_derived" << '\t'; 
    }
    mcmcout << endl;

    ogzstream mcmcdetail;

    // OLD: mcmcdetail.open((num+"Trace"+to_string(n_sources)+to_string(chainindex)+".detail.mcmc").c_str(), ios::out);
    mcmcdetail.open((num+"Trace"+to_string(n_sources)+"_chain"+to_string(chainindex)+".detail.mcmc").c_str(), ios::out);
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
                        // [FIX 15] soibean's own symmetric copy (updatePosition is shared with TrailMix and left unchanged)
                        // OLD: updatePosition(state_t_1.positions_tree[i], -proposed_position, false);
                        updatePositionSoibean(state_t_1.positions_tree[i], -proposed_position, false, gen);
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
                            // OLD: updatePosition(state_t_1.positions_tree[i], proposed_position, true);
                            updatePositionSoibean(state_t_1.positions_tree[i], proposed_position, true, gen);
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
                    // OLD: state_t_1.positions_tree[i].pos_branch == 0.99999999;   (a comparison, did nothing)
                    state_t_1.positions_tree[i].pos_branch = 0.99999999;
                }
                //cerr <<"child in loop "<< state_t_1.positions_tree[i].pos->longname << endl;
                //cerr <<"parent in loop "<< state_t_1.positions_tree[i].pos->parent->longname << endl;
            }
        }
        
        std::vector<double> tmp_theta;
        for (auto& p : state_t_1.positions_tree) {
            tmp_theta.emplace_back(p.theta);

        }




        // [FIX 15] sample_normal (shared with TrailMix) drew every proportion from a normal truncated to [0,1] around its current
        // value and then renormalised: not symmetric, and there was no Hastings correction. sample_proportions_soibean moves
        // mass d ~ N(0, 0.1) between two randomly chosen sources and leaves the proportions unchanged if that would leave
        // [0,1]. That proposal is symmetric and stays on the simplex, so with the flat prior the acceptance ratio is just the
        // likelihood ratio. Not proposed at iteration 0 (the starting proportions are used as they are).
        // OLD: tmp_theta = sample_normal(tmp_theta, 0.01);
        if (iteration != 0) {
            tmp_theta = sample_proportions_soibean(tmp_theta, 0.1, gen);
        }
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
                // OLD: if (state_t_1.positions_tree[0].pos_branch == 1.0){ state_t_1.positions_tree[0].pos_branch == 0.9999999999; }
                // (a comparison that did nothing; inside this parallel loop an assignment would be a data race. The position is
                //  clamped once, after the move, before this loop.)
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
                    // OLD: if (state_t_1.positions_tree[y].pos_branch == 1.0){ state_t_1.positions_tree[y].pos_branch == 0.99999; }
                    // (no-op comparison; clamped once before this parallel loop instead)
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
        // [EUKA FIX] `(1/334)` was integer division (= 0), which dropped the "read not from this clade" term, so a single
        // read with clade_like == 0 (MQ 0) made every proposal log(0). 334 was (roughly) the number of clades in
        // euka_db.clade (335 entries); use the actual number of clades in the database, in floating point, and clamp.
        const long double n_db_clades = std::max<long double>(1.0L, (long double)(clade_vec->size() / 6));
        const long double not_from_clade_prob = 1.0L / n_db_clades;
    	for (int k = 1; k<clade_vec->at(total_f_list.at(j)*6+1)->clade_like.size(); k++){
		// OLD: total_frac += log(((frac * clade_like) + (clade_not_like  * (1/334))));
		const long double read_lik = (frac * clade_vec->at(total_f_list.at(j)*6+1)->clade_like.at(k)) + (clade_vec->at(total_f_list.at(j)*6+1)->clade_not_like.at(k) * not_from_clade_prob);
		total_frac += logl(std::max<long double>(read_lik, 1e-300L));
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

    // [EUKA FIX] Proper Metropolis-Hastings:
    //  - the chain starts at init_vec with ITS log-likelihood (was a constant -9999999);
    //  - burn-in iterations also accept/reject (they used to `continue` before the accept step, so the chain never moved);
    //  - after burn-in the CURRENT state is recorded every iteration, accepted or not (the PROPOSALS used to be recorded);
    //  - Hastings term for the proposal x' = softmax(log x + N(0, alpha^2)): it is a symmetric Gaussian random walk in
    //    additive-log-ratio coordinates, and |d alr / d x| = 1/prod(x), so q(x|x')/q(x'|x) = prod(x')/prod(x). With it the
    //    target is the likelihood times a flat (Dirichlet(1)) prior on the simplex.
    //  - the stack VLA `mcmc_moves move[iter]` is replaced by a vector (large --iter overflowed the stack).
    if (iter <= burnin) {
        throw std::runtime_error("[euka] Error, --iter (" + to_string(iter) + ") must be larger than --burnin (" + to_string(burnin) + ")");
    }
    if (init_vec.empty()) {
        throw std::runtime_error("[euka] Error, MCMC called without any detected taxa");
    }

    auto sum_log = [](const vector<long double> &v) {
        long double s = 0.0L;
        for (const long double x : v) { s += logl(std::max<long double>(x, 1e-300L)); }
        return s;
    };

    // OLD: long double current_log_likelihood = -9999999;
    long double current_log_likelihood = mcmc.get_proposal_likelihood(current_best, clade_vec, clade_list_id);
    long double current_sum_log = sum_log(current_best);
    double acceptance_prob = 0;
    double u=0;
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dis(0, 1);

#ifdef DEBUGGENERATEVEC
    ofstream outputFile("proposal_log_likelihood.txt", ios::trunc);
    outputFile << "-1" << "\t" << current_log_likelihood << '\t' << current_best[0] << '\t' << current_best[1] << endl;
#endif
    // OLD: mcmc_moves move[iter];   (stack VLA; stored proposals)
    vector<vector<long double>> samples;   // current state of every post-burn-in iteration
    samples.reserve(iter - burnin);

    cerr << "Computing MCMC:" << endl;
	for (int iteration = 0; iteration<iter; iteration++){

		printprogressBarCerr( float(iteration + 1)/float(iter) );

		proposal_vec = mcmc.generate_proposal(current_best, 0.1, false);
        long double proposal_log_likelihood = mcmc.get_proposal_likelihood(proposal_vec, clade_vec, clade_list_id);
        const long double proposal_sum_log = sum_log(proposal_vec);

        // OLD: if (iteration > burnin){ move[iteration] = proposal } else { continue; }

#ifdef DEBUGGENERATEVEC
        outputFile << iteration << '\t' << proposal_log_likelihood << '\t' << proposal_vec[0] << '\t' << proposal_vec[1] <<'\t' << proposal_vec[2] << '\t' << proposal_vec[3] <<'\t' << '\t' << proposal_vec[4] << '\t' << proposal_vec[5] <<'\t' << '\t' << proposal_vec[6] << '\t' << proposal_vec[7] <<'\t' << '\t' << proposal_vec[8] << '\t' << proposal_vec[9] <<'\t' << '\t' << proposal_vec[10] << '\t';

        cerr << "proposal_log_likelihood " << proposal_log_likelihood << endl; 
#endif
        // OLD: acceptance_prob = min(1, expl(proposal_log_likelihood-current_log_likelihood));
        acceptance_prob = min((long double)(1.0), expl((proposal_log_likelihood - current_log_likelihood) + (proposal_sum_log - current_sum_log)));
#ifdef DEBUGGENERATEVEC
        cerr << "acceptance_prob " << acceptance_prob << endl;
#endif
        u = dis(gen);
#ifdef DEBUGGENERATEVEC
        cerr << u << endl;
        //proposal_log_likelihood > current_log_likelihood
#endif
        // OLD: if (u <= acceptance_prob || iteration == 0) {
        if (u < acceptance_prob) {
#ifdef DEBUGGENERATEVEC
        	outputFile << "accept" << endl;
#endif 
#ifdef VERBOSE_MCMC
            cerr << "ACCEPTING proposal." << endl;
            cerr << "Proposal log likelihood: " << proposal_log_likelihood << endl;
#endif
            current_log_likelihood = proposal_log_likelihood;
            current_sum_log = proposal_sum_log;
            current_best = proposal_vec;
                                                    }
        else {
#ifdef DEBUGGENERATEVEC
        	outputFile << "reject" << endl;
#endif
#ifdef VERBOSE_MCMC
            cerr << "REJECTING proposal" << endl;
#endif
             }
#ifdef VERBOSE_MCMC
        cerr << "\n\nCurrent log likelihood: " << current_log_likelihood << endl;
#endif
        if (iteration >= burnin) {
            samples.emplace_back(current_best);
        }
	}
	cerr<<endl;

#ifdef VERBOSE_MCMC
	cerr << "MCMC completed. The final log likelihood is: " << current_log_likelihood << endl; 
#endif


	
	vector<long double> posterior_estimate;
	vector<long double> sorted_clade;

	// The posterior median as well as the credible intervals are calculated per clade (marginals).
	// Returned per clade, in this order: median, 15%, 85% (70% interval), 5%, 95% (90% interval) quantiles.
	for (size_t j=0; j<init_vec.size(); j++){

		// OLD: for (int i = burnin+1; i<iter; i++){ sorted_clade.emplace_back(move[i].abund_vec[j]); }
		for (const auto &state : samples){
#ifdef DEBUGOUTPUT
			cerr << "before " << state[j] <<endl;
#endif
			sorted_clade.emplace_back(state[j]);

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

bool getRandomBool() {
    std::random_device rd; // Obtain a random number from hardware
    std::mt19937 gen(rd()); // Seed the generator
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
    unsigned int n_accept = 0;
    double acceptance_rate = 0.5;
    MCMCiteration state_t_1;
    double likelihood_t_1;
    std::random_device rd;
    std::mt19937 gen(rd());
    std::srand(rd());   // seed rand() ONCE per chain (see the note at the top of the iteration loop)
    std::uniform_real_distribution<> dis(0.0, 1.0);
    std::vector<PosTree> current_positions(n_sources);
    std::vector<double> random_numbers(n_sources);
    MCMCiteration state_t = initializeState(params, dta->seed);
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
        if (!is_in_pruned_set(p.pos, dta)) {
            pruned = false; // Found an unpruned position
        }
    }

     // Check if all positions are pruned
    for (auto &p : state_t_1.positions_tree) {
        if (p.pos->parent){
           if (!is_in_pruned_set(p.pos->parent, dta)) {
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

    if (iteration_counter == max_prune_iterations) {
        //std::cerr << "MAX PRUNE ITERATIONS REACHED. Proceeding with current positions." << std::endl;
    }
}

    // Check if all positions are pruned
    for (auto &p : state_t_1.positions_tree) {
        //if (!is_in_pruned(p.pos, dta->depth, dta, depths_used_placeholder)) {
         if (!is_in_pruned_set(p.pos, dta)) {
            pruned = false; // Found an unpruned position
          }

         if (p.pos->parent){
             if(!is_in_pruned_set(p.pos->parent, dta)){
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

        unsigned int read_counter=0;
        double logLike = 0.0;

        #pragma omp parallel for num_threads(dta->n_threads) reduction(+:logLike)
        for (auto read : *(params.align))
        {
            read_counter++;
            bool safe=true;

            double readLogLike =  0.0;
            double readLogLikeP = 0.0;

////////////////////////////////////////////////////////////// SINGLE SOURCE //////////////////////////////////////////////////////////

// Apply bounds to readLogLikeP
// The clamps used to differ between this single-source branch (1e-7 / 0.9999999) and the multi-source branch below
// (1e-10 / 0.9999999999), so log-likelihoods of k = 1 and k >= 2 runs were on different scales and could not be compared.
// Both now use the multi-source values.
const double minLogValue = log(0.0000000001); // Lower bound to prevent extremely small values
const double maxLogValue = log(0.9999999999); // Upper bound

            if (pathNames.size() == 1)
            {
                const double t = state_t_1.positions_tree[0].pos->dist;
                const double t1 = state_t_1.positions_tree[0].pos_branch * t;
                const double t2 = t - t1;

                bool loopentered=false;

if (read->detailMap.find(pathNames[0]) == read->detailMap.end()) {
    cerr << "Missing key in detailMap for path: " << pathNames[0] << endl;
    throw runtime_error("Missing key");
} else {
    int lc = 0;
    for (unsigned int basevec = 0; basevec < read->detailMap[pathNames[0]].size(); ++basevec) {
        for (int base = 0; base < read->detailMap[pathNames[0]][basevec].size(); ++base) {
            loopentered = true;
            ++lc;
            // computeBaseLogLike now returns the complete, correctly
            // marginalized per-base likelihood (HKY mutation chained with
            // deamination and sequencing error, Figure 2 of the TrailMix
            // manuscript) -- see the multi-source branch's comment further
            // down in this function for the full explanation.
            if (read->detailMap[pathNames[0]][basevec][base].pathSupport) {
                double mutationLogLikelihood = computeBaseLogLike(dta, read, params, basevec, base, pathNames[0], t2, t, dta->cont_mode, dta->is_ancient_vec[0]);
                 readLogLike += mutationLogLikelihood;
            } else {
                 readLogLike += read->detailMap[pathNames[0]][basevec][base].logLikelihood;
            }
        }
    }
}



if (readLogLike > maxLogValue) {
    readLogLike = maxLogValue;
} else if (readLogLike < minLogValue) {
    readLogLike = minLogValue;
}

if (read->detailMap.find(parentpathNames[0]) == read->detailMap.end()) {
    cerr << "Missing key in detailMap for parent path: " << parentpathNames[0] << endl;
    throw runtime_error("Missing key");
} else {
    int plc = 0;
    for (unsigned int basevec = 0; basevec < read->detailMap[parentpathNames[0]].size(); ++basevec) {
        for (int base = 0; base < read->detailMap[parentpathNames[0]][basevec].size(); ++base) {
            ++plc;
            if (read->detailMap[parentpathNames[0]][basevec][base].pathSupport) {
                double mutationLogLikelihood = computeBaseLogLike(dta, read, params, basevec, base, parentpathNames[0], t1, t, dta->cont_mode, dta->is_ancient_vec[0]);
                readLogLikeP += mutationLogLikelihood;
            } else {
                readLogLikeP += read->detailMap[parentpathNames[0]][basevec][base].logLikelihood;
            }
        }
    }
}

if (readLogLikeP > maxLogValue) {
    readLogLikeP = maxLogValue;
} else if (readLogLikeP < minLogValue) {
    readLogLikeP = minLogValue;
}

        // Compute intermediate values as before
        double interc2 = log(state_t_1.positions_tree[0].pos_branch) + readLogLike;
        double interp2 = log(1 - state_t_1.positions_tree[0].pos_branch) + readLogLikeP;
        double max_val = std::max(interc2, interp2);
        double inter = max_val + log(exp(interc2 - max_val) + exp(interp2 - max_val));

        logLike += inter;

if (!pruned && dta->depth != -1){logLike = -std::numeric_limits<double>::max();}

//cerr << "LL: " << logLike << "  p: " << exp(logLike) << endl;

            }

/////////////////////////////////////////////////////////////// END SINGLE SOURCE //////////////////////////////////////////////////////

            else
            {
////////////////////////////////////////////////////////////// BEGIN MULTI SOURCE ///////////////////////////////////////////////////////

                double inter = -std::numeric_limits<double>::infinity();

//////////////////////////////////////////////// CONT MODE ///////////////////////////////////////

// Was `if (pathNames.size() == 2)`: with k >= 3 no branch was taken, logLike stayed 0 for every proposal and the chain sampled
// the prior (every row of every k=3 chain file had Loglikelihood = 0). The loop below already iterates over all sources and
// sums  theta_y * P(read | source y)  over them, so it is valid for any k >= 2.
if (pathNames.size() >= 2) {

    // Mixture likelihood for k >= 2 sources (the name of this block is historical: it does not depend on cont_mode)
    for (unsigned int y = 0; y < pathNames.size(); ++y) {
        double readLogLike = 0.0;
        double readLogLikeP = 0.0;
        double t = state_t_1.positions_tree[y].pos->dist;
        // Handle special cases for t
        if (t == 0.0) { t = 0.00000001; }
        double t1 = state_t_1.positions_tree[y].pos_branch * t;
        double t2 = t - t1;
        if (state_t_1.positions_tree[y].pos_branch == 1.0) {
            state_t_1.positions_tree[y].pos_branch = 0.999999;
        }

auto itPath = read->detailMap.find(pathNames[y]);


int lc = 0;
for (unsigned int basevec = 0; basevec < read->detailMap[pathNames[y]].size(); ++basevec) {
    // Pre-check to ensure the key exists before accessing its value

    if (itPath == read->detailMap.end()) {
        cerr << "Missing key in detailMap: " << pathNames[y] << endl;
        break; // Exit the loop if the key is missing
    }

        for (unsigned int base = 0; base < itPath->second[basevec].size(); ++base) {
    ++lc;

    // mutationLogLikelihood (computeBaseLogLike) implements the full 3-stage
    // Markov chain of Figure 2 in the TrailMix manuscript: mutation (HKY,
    // function of branch time t) -> deamination -> sequencing error, with
    // the final probability obtained by marginalizing over the hidden
    // post-mutation state (weighting each HKY transition probability by the
    // precomputed deamination+sequencing-error vector and summing). This
    // single term IS the complete per-base likelihood; it must not be added
    // to logLikelihood/logLikelihoodNoDamage (precompute.h's precomputed
    // scalar marginal), since that would double-count the deamination and
    // sequencing-error evidence already folded into this term. An earlier,
    // simpler version of this fix just dropped the damage/error marginal
    // entirely when path support existed -- that was an intermediate,
    // incomplete fix (see git history); it empirically improved placement
    // over the original double-counting bug but lost damage-awareness in
    // the dominant code path. This is the mathematically complete version.
    if (itPath->second[basevec][base].pathSupport) {
        double mutationLogLikelihood = computeBaseLogLike(dta, read, params, basevec, base, pathNames[y], t2, t, dta->cont_mode, dta->is_ancient_vec[y]);
        readLogLike += mutationLogLikelihood;
    } else {
        // No path support: no HKY term is computable here (no candidate
        // reference base to diverge from), so fall back to the precomputed
        // damage-aware/non-damage-aware marginal as the best available
        // per-source signal, exactly as before.
        double logLikelihoodValue = dta->is_ancient_vec[y] ?
                                    itPath->second[basevec][base].logLikelihood :
                                    itPath->second[basevec][base].logLikelihoodNoDamage;
        readLogLike += logLikelihoodValue;
    }
  }
}

// Apply bounds to readLogLikeP
const double minLogValue = log(0.0000000001); // Lower bound to prevent extremely small values
const double maxLogValue = log(0.9999999999); // Upper bound

if (readLogLike > maxLogValue) {
    readLogLike = maxLogValue;
} else if (readLogLike < minLogValue) {
    readLogLike = minLogValue;
}

auto itParentPath = read->detailMap.find(parentpathNames[y]);


if (itParentPath == read->detailMap.end()) {
    cerr << "Missing key in detailMap: " << parentpathNames[y] << endl;
} else {
    for (unsigned int basevec = 0; basevec < itParentPath->second.size(); ++basevec) {
        for (unsigned int base = 0; base < itParentPath->second[basevec].size(); ++base) {

            // See the matching comment above (child side) for why the HKY
            // mutation term alone, not summed with the damage/error
            // marginal, is the correct per-base likelihood here.
            if (itParentPath->second[basevec][base].pathSupport) {
                double mutationLogLikelihood = computeBaseLogLike(dta, read, params, basevec, base, parentpathNames[y], t1, t, dta->cont_mode, dta->is_ancient_vec[y]);
                readLogLikeP += mutationLogLikelihood;
            } else {
                double parentLogLikelihoodValue = dta->is_ancient_vec[y] ?
                                                  itParentPath->second[basevec][base].logLikelihood :
                                                  itParentPath->second[basevec][base].logLikelihoodNoDamage;
                readLogLikeP += parentLogLikelihoodValue;
            }
        }
    }
}


if (readLogLikeP > maxLogValue) {
    readLogLikeP = maxLogValue;
} else if (readLogLikeP < minLogValue) {
    readLogLikeP = minLogValue;
}

        // Compute intermediate values as before
        double interc2 = log(state_t_1.positions_tree[y].pos_branch) + readLogLike;
        double interp2 = log(1 - state_t_1.positions_tree[y].pos_branch) + readLogLikeP;
        double inter2 = oplusnatl(interc2, interp2);
        auto intersum = inter2 + log(state_t_1.proportions[y]);
        inter = oplusInitnatl(inter, intersum);

if (!pruned && dta->depth != -1){logLike = -std::numeric_limits<double>::max();}

    }
    logLike += inter;

}
                 //////////////////////////////////////// END CONT MODE /////////////////////////////////////////////////////////
}
//////////////////////////////////////////////////////////  END MULTI SOURCE ///////////////////////////////////////////////////////////////////////

            }
//////////////////////////////////////////////////////////  END LOOP OVER READS ///////////////////////////////////////////////////////////////////////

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

return state_t_vec;

}
