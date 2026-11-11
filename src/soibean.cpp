
#include "soibean.h"
#include <omp.h>
#include <sys/wait.h>
#include <unordered_set>
#include <map>
#include <limits>
#include <vg/io/stream.hpp>
#include <vg/io/vpkg.hpp>
#include <vg/vg.pb.h>
#include <vg.hpp>
#include <boost/algorithm/string.hpp>
#include <handlegraph/handle_graph.hpp>
#include "crash.hpp"
#include "preflight.hpp"
#include "config/allocator_config.hpp"
#include "io/register_libvg_io.hpp"
#include "miscfunc.h"
#include "vgan_utils.h"
#include "Clade.h"
#include "MCMC.h"
#include "damage.h"


//#define DEBUGLCA
//#define PRINTLCA
//#define SANITYCHECK

using namespace vg;

soibean::soibean(){

}

soibean::~soibean(){

}




// Function to print the header
void soibeanSetup() {

 preflight_check();
  vg::AllocatorConfig::configure();
  enable_crash_handling();
  temp_file::set_system_dir();

  if (!vg::io::register_libvg_io()) {
      cerr << "error[vg]: Could not register libvg types with libvgio" << endl;
      exit(1);
                                    }

    std::cerr << "                  _ \n"
                 "               _ ( )\n"
                 "   ___    _   (_)| | _     __     _ _   ___  \n"
                 " /',__) /'_`\\ | || '_`\\  /'__`\\ /'_` )/' _ `\\ \n"
                 " \\__, \\( (_) )| || |_) )(  ___/( (_| || ( ) | \n"
                 " (____/ \\___/'(_)(_,__/'`\\____)`\\__,_)(_) (_) \n"
              << std::endl;
}


string soibean::usage(const std::string& cwdProg) const {
    // Assuming getFullPath(cwdProg) returns the full directory path of the executable
    std::string execDir = getFullPath(cwdProg);

    // Construct the paths by appending the specific paths to the executable directory path
    std::string makeGraphFilesCmd = execDir + "../share/vgan/soibean_dir/make_graph_files.sh";


    return string("") +
                 "                  _ \n"
                 "               _ ( )\n"
                 "   ___    _   (_)| | _     __     _ _   ___  \n"
                 " /',__) /'_`\\ | || '_`\\  /'__`\\ /'_` )/' _ `\\ \n"
                 " \\__, \\( (_) )| || |_) )(  ___/( (_| || ( ) | \n"
                 " (____/ \\___/'(_)(_,__/'`\\____)`\\__,_)(_) (_) \n"
              +
        "\n"+
        "\n"+
        "Usage: soibean [options]\n" +
        "\n"+
        "First, to create a taxon of interest for the --dbprefix option please use:\n"+
        "      " + makeGraphFilesCmd + " [taxon name]\n" +
        "The taxon name must be from our database. To get an overview of the available taxa use:\n"
        "      " + makeGraphFilesCmd + " taxa\n" +
        "\n"+
        "\n"+
        "No damage example:\n"+
        "\tvgan soibean -fq1 [input.fq.gz] --dbprefix [taxon name] -o [output prefix]\n"
        "\n"+
        "Damage example:\n"+
        "\tvgan soibean -fq1 [input.fq.gz] --dbprefix [taxon name] -o [output prefix] --deam5p ../share/vgan/damageProfiles/dhigh5.prof --deam3p ../share/vgan/damageProfiles/dhigh3.prof\n"
        "\n"+
        "User defined MCMC:\n"+
        "\tvgan soibean -fq1 [input.fq.gz] --dbprefix [taxon name] -o [output prefix] --iter 1000000 --burnin 100000 -k 3\n"
        "\n"+

        "Options:\n" +
        "  --soibean_dir <directory>   Specify the directory containing the soibean files\n" +
        "  --tree_dir <directory>      Specify the directory containing the HKY trees\n" +
        "  --dbprefix <prefix>         Specify the prefix for the database files\n" +
        "  -o [STR]                    Output file prefix (default: beanOut) "+"\n"+
        "  -fq1 <filename>             Specify the input FASTQ file (single-end or first pair)\n" +
        "  -fq2 <filename>             Specify the input FASTQ file (second pair)\n" +
        "  -g <filename>               Specify an input GAM file instead of FASTQ (e.g. SAFARI output)\n" +
        "  -t <threads>                Specify the number of threads to use (default: 1)\n" +
        "  -z <directory>              Specify the temporary directory for intermediate files (default: /tmp/)\n" +
        "  -i                          Enable interleaved input mode\n" +
        "  -M <prefix>                 Alternative minimizer index <soibean_dir>/<prefix>.min (default: <soibean_dir>/<dbprefix>.min)\n"+
        "  -P [INT]                    Penalty for unsupported paths (default: 7)\n"+
        "  -l [INT]                    Number of clade entries per taxon read from soibean_db.clade (default: 5)\n"+

        "Damage options:"+"\n"+
        "  --deam5p [.prof]            5p deamination frequency for eukaryotic species (default: no damage)"+"\n"+
        "  --deam3p [.prof]            3p deamination frequency for eukaryotic species (default: no damage)"+"\n"+


        "Markov chain Monte Carlo options:\n" +
        "  --no-mcmc                   The MCMC does not run (default: false)\n" +
        "  --chains [INT]              Define the number of chains for the MCMC (default: 4)\n" +
        "  --iter [INT]                Define the number of iterations for the MCMC (default: 500.000)\n" +
        "  --burnin [INT]              Define the burn-in period for the MCMC (default: 75.000)\n"+
        "  --randStart                 Use random starting nodes in the tree instead of the signature nodes (default: off)\n"+
        "  -k [INT]                    User defined value of k (k = number of expected sources) (default: not defined)\n"+
        "  --max-fallback-sources [INT] If no path is the unique best hit of >=1% of the reads, start from at most this many\n"+
        "                              paths (those with the most unique best hits) (default: 5)\n"+

        "Additional output options:\n" +
        " --alignment-detail           Additional TSV file with all match alignment information to identify SNPs (default: off)\n"+
        " --pathThres [INT]            Reports all matches in additional TSV file for nodes with a number of paths less or equal to the threshold set (default: all paths)\n";
}
///////////// Begin of function storage - temporary ////////////////////////////

std::vector<std::vector<double>> soibean::convertMapsToVector(std::vector<AlignmentInfo*>* & gam) {
    std::vector<std::vector<double>> result;

    if (gam->empty()) {
        throw std::runtime_error("Error: GAM file is empty.");
    }

    for (const auto& map : *gam) {
        std::vector<double> row;
        for (const auto& pair : map->pathMap) {
            row.push_back(pair.second); 
        }

        // Compute the sum of the elements in the row
        double sum = 0.0;
        for (int i = 0; i < row.size(); i++) {
            sum += row[i];
        }

        // Push the row into the result vector
        result.push_back(row);
    }

    return result;
}

std::vector<int> soibean::generateRandomNumbers(const int maxNum, const int k) {
    std::vector<int> sigNodes;
    std::random_device rd;  
    std::mt19937 gen(rd()); 
    int min_value = 0;    
    int max_value = static_cast<int>(maxNum) - 1;  // Adjusted to prevent out-of-range
    std::uniform_int_distribution<> distrib(min_value, max_value);

    int n = static_cast<int>(k);  // Number of random numbers to generate
    for(int i = 0; i < n; ++i) {
        int random_number = static_cast<int>(distrib(gen));
        sigNodes.emplace_back(random_number);
    }

    return sigNodes;
}

double soibean::calculateRhat(const std::vector<double>& means, const std::vector<double>& variances, int chainLength) {
    int numChains = means.size();
    if (numChains < 2) {
        std::cerr << "Warning: The Rhat could not be computed, due to insufficant number of chains. " << std::endl;
        return -1;
    }

    if (means.size() != variances.size()) {
        std::cerr << "Error: Mismatched sizes of means and variances vectors." << std::endl;
        return -1;
    }

    // Compute within-chain variance W
    double W = std::accumulate(variances.begin(), variances.end(), 0.0) / numChains;

    // Compute between-chain variance B
    double grandMean = std::accumulate(means.begin(), means.end(), 0.0) / numChains;
    double B = 0.0;
    for (int i = 0; i < numChains; ++i) {
        B += std::pow(means[i] - grandMean, 2);
    }
    // [FIX 10] was  B *= chainLength / (numChains - 1);  i.e. integer division
    B *= static_cast<double>(chainLength) / static_cast<double>(numChains - 1);

    // Compute R-hat
    double varEstimate = ((chainLength - 1.0) * W + B) / chainLength;
    double Rhat = std::sqrt(varEstimate / W);

    return Rhat;
}



// [FIX 8] Match every tree node name to exactly one graph path name and re-key each read's pathMap / supportMap / detailMap /
// mostProbPath from graph path names to tree node names (see the call site in soibean::run). Throws with a clear message
// when a tree name matches no path or several paths, or when two tree nodes match the same path.
static void resolve_tree_path_names(spidir::Tree &tree, const vector<string> &graphPathNames, vector<AlignmentInfo*>* gam)
{
    unordered_set<string> graphNameSet(graphPathNames.begin(), graphPathNames.end());
    unordered_map<string, string> graphToTree;
    for (int j = 0; j < tree.nodes.size(); ++j) {
        const string treeName = tree.nodes[j]->longname;
        string match;
        if (graphNameSet.count(treeName)) {
            match = treeName;
        } else {
            size_t n_candidates = 0;
            for (const auto &p : graphPathNames) {
                if (p.size() > treeName.size() && p.compare(0, treeName.size(), treeName) == 0) {
                    match = p;
                    ++n_candidates;
                }
            }
            if (n_candidates != 1) {
                throw runtime_error("[soibean] Tree node '" + treeName + "' matches " + to_string(n_candidates) +
                                    " graph paths (expected exactly one, by full name or as a name prefix). The tree and the graph do not belong together.");
            }
        }
        if (!graphToTree.emplace(match, treeName).second) {
            throw runtime_error("[soibean] Graph path '" + match + "' matches two tree nodes ('" + graphToTree[match] + "' and '" + treeName + "').");
        }
    }
    if (graphToTree.size() != graphPathNames.size()) {
        throw runtime_error("[soibean] " + to_string(graphPathNames.size() - graphToTree.size()) + " graph path(s) have no node in the tree.");
    }

    auto toTree = [&](const string &graphName) -> const string& {
        auto it = graphToTree.find(graphName);
        if (it == graphToTree.end()) {
            throw runtime_error("[soibean] Path '" + graphName + "' from the alignments is not in the tree.");
        }
        return it->second;
    };

    for (auto *read : *gam) {
        unordered_map<string, double> pathMap;
        unordered_map<string, bool> supportMap;
        unordered_map<string, vector<vector<AlignmentInfo::BaseInfo>>> detailMap;
        pathMap.reserve(read->pathMap.size());
        supportMap.reserve(read->supportMap.size());
        detailMap.reserve(read->detailMap.size());
        for (auto &kv : read->pathMap)    { pathMap.emplace(toTree(kv.first), kv.second); }
        for (auto &kv : read->supportMap) { supportMap.emplace(toTree(kv.first), kv.second); }
        for (auto &kv : read->detailMap)  { detailMap.emplace(toTree(kv.first), std::move(kv.second)); }
        read->pathMap.swap(pathMap);
        read->supportMap.swap(supportMap);
        read->detailMap.swap(detailMap);
        for (auto &name : read->mostProbPath) {
            name = toTree(name);
        }
    }
}

const int soibean::run(int argc, char *argv[], const string & cwdProg)
{

  soibeanSetup();

  int lastOpt=1;
  bool run_mcmc=true;
  int n_threads = 1;
  bool interleaved=false;
  string fastq1filename, fastq2filename, gamfilename, samplename;
  string tmpdir = "/tmp/";
  bool sbdirspecified = false;
  bool treedirspecified = false;
  string sbdir = getFullPath(cwdProg+"../share/vgan/soibean_dir/");
  string treedir = getFullPath(cwdProg+"../share/vgan/soibean_dir/tree_dir/");
  string dbprefixS = "soibean_db";
  string outputfilename = "beanOut";
  int lengthToProf = 5;
  unsigned int iter=500000;
  unsigned int burnin=75000;
  unsigned int chains = 4;
  bool dbprefixFound=false;
  bool specifiedDeam=false;
  bool randStart = false;
  bool specifiedk = false;
  double con = 0.0;
  int k = 1;
  // OLD (unused): size_t cutk = 0;  bool saf = false;  bool safari = false;
  size_t maxFallbackSources = 5;   // [FIX 11] cap on the number of starting sources in the "no signature path" fallback
  string altMin = "soibean_db";
  int PATHTHRES = 500;
  int PENALTY = 7; 
  bool getDetail = false;
  bool inputThres = false;
  
    string deam5pfreqE;
    string deam3pfreqE;

    ifstream file(cwdProg + "../share/vgan/damageProfiles/none.prof");

    if (file) {
        // Load deamination profiles
        deam5pfreqE = getFullPath(cwdProg + "../share/vgan/damageProfiles/none.prof");
        deam3pfreqE = getFullPath(cwdProg + "../share/vgan/damageProfiles/none.prof");
    } else {
        // Handle error when getFullPath fails
        cerr << "Warning: deamination profile not found. Proceeding without the assumption of ancient damage." << endl;
        deam5pfreqE = ""; // Set to empty to handle it later
        deam3pfreqE = "";
    }

    

  for(int i=1;i<(argc);i++)
  {

    if(string(argv[i]) == "--soibean_dir" || string(argv[i]) == "--soibean-dir"){
        sbdir = argv[i+1];
        sbdirspecified=true; 
        if(sbdir.back() != '/'){sbdir += '/';}
        continue;
    }
    if(string(argv[i]) == "--tree_dir" || string(argv[i]) == "--tree-dir"){
        treedir = argv[i+1];
        treedirspecified=true; 
        if(treedir.back() != '/'){treedir += '/';}
        continue;
    }

    if(string(argv[i]) == "--dbprefix"){
        dbprefixS = argv[i+1];
        dbprefixFound=true;
        continue;
    }

    if(string(argv[i]) == "-fq1"){
        fastq1filename = argv[i+1];
        const int idx = fastq1filename.find_last_of("/");
        samplename=fastq1filename.substr(idx + 1);
        samplename=fastq1filename;
        if (fastq1filename.ends_with(".fa") || fastq1filename.ends_with(".fasta") || fastq1filename.ends_with(".fa.gz") || fastq1filename.ends_with(".fasta.gz"))
            {throw runtime_error("[soibean] Input file must be FASTQ, not FASTA");}
        continue;
                            }

    if(string(argv[i]) == "-fq2"){
        fastq2filename = argv[i+1];
        if (fastq2filename.ends_with(".fa") || fastq2filename.ends_with(".fasta") || fastq2filename.ends_with(".fa.gz") || fastq2filename.ends_with(".fasta.gz"))
            {throw runtime_error("[soibean] Input file must be FASTQ, not FASTA");}
        continue;
    }

    if(string(argv[i]) == "-g"){
        gamfilename = argv[i+1];
        samplename = gamfilename;
        continue;
                            }
    if(string(argv[i]) == "-M"){
        altMin = argv[i+1];
        continue;
                        }

    if(string(argv[i]) == "-t"){
      if (stoi(argv[i+1]) < -1 || stoi(argv[i+1]) == 0) {throw runtime_error("[soibean] Error, invalid number of threads");}
      if (stoi(argv[i+1]) == -1) {n_threads = thread::hardware_concurrency();}
      else if (stoi(argv[i+1]) <= thread::hardware_concurrency()) {
              n_threads = stoi(argv[i+1]);
                                                                       }
    else {
           cerr << "[soibean] Warning, specified number of threads is greater than the number available. Using " << n_threads << " threads\n";
           n_threads = thread::hardware_concurrency();
         }
        continue;
                                   }

      if(string(argv[i]) == "-z"){
          tmpdir = argv[i+1];
          if (tmpdir.back() != '/') {tmpdir += '/';}
          continue;
                             }
      if(string(argv[i]) == "-l"){
        lengthToProf = stoi(argv[i+1]);
        continue;
      }
      if(string(argv[i]) == "-i"){
            interleaved = true;
            if (fastq2filename != ""){throw runtime_error("[soibean] If interleaved option chosen, soibean expects only one FASTQ file");}
            continue;
                               }
       if(string(argv[i]) == "--no-mcmc"  ){
            run_mcmc=false;
            continue;
        }
        if(string(argv[i]) == "--iter" || string(argv[i]) == "--iterations"){
            iter=stoi(argv[i+1]);
            assert(iter >= 0);
            continue;
        }
        if(string(argv[i]) == "--burnin"){
            burnin=stoi(argv[i+1]);
            assert(burnin >= 0);
            continue;
        }
        if(string(argv[i]) == "--chains"){
            chains=stoi(argv[i+1]);
            assert(chains >= 0);
            continue;
        }
        if(string(argv[i]) == "--deam5p"  ){
            deam5pfreqE=string(argv[i+1]);
        specifiedDeam=true;
            continue;
        }

        if(string(argv[i]) == "--deam3p"  ){
            deam3pfreqE=string(argv[i+1]);
        specifiedDeam=true;
            continue;
        }
        if(string(argv[i]) == "-o"){
            outputfilename = argv[i+1];
            continue;
        }
        if(string(argv[i]) == "--randStart"  || string(argv[i]) == "--randstart"){
            randStart=true;
            continue;
        }
        if(string(argv[i]) == "-k"){
            k=stoi(argv[i+1]);
            assert(k >= 0);
            specifiedk = true;
            continue;
        }
        if(string(argv[i]) == "--pathThres"){
            PATHTHRES=stoi(argv[i+1]);
            assert(PATHTHRES > 0);
            inputThres = true;
            continue;
        }
       if(string(argv[i]) == "-P"){
            PENALTY=stoi(argv[i+1]);
            assert(PENALTY > 0);
            continue;
        }
        if(string(argv[i]) == "--alignment-detail" || string(argv[i]) == "--alignment_detail"){
            getDetail = true;
            continue;
        }
        // OLD: -S/--SAFARI was parsed (its value assigned to a bool) and never used; removed. A SAFARI GAM can be given with -g.
        if(string(argv[i]) == "--max-fallback-sources"){
            const int v = stoi(argv[i+1]);
            if (v < 1) {throw runtime_error("[soibean] --max-fallback-sources must be at least 1");}
            maxFallbackSources = static_cast<size_t>(v);
            continue;
        }


    }



    Euka ek;
    string altMinFull;
    string dbprefix              = sbdir + dbprefixS;
    if (altMin == "soibean_db"){
        altMinFull            = sbdir + dbprefixS;
    }else{
        altMinFull            = sbdir + altMin;
    }

    string ogfilename     = dbprefix+".og";
    string vgfilename     = dbprefix+".vg";
    string cladefilename  = sbdir + "soibean_db.clade";
    string binsfilename   = sbdir + "soibean_db.bins";
    string gbwtfilename = dbprefix+".gbwt";

    if (specifiedDeam){
        if (deam5pfreqE.size() == 0 || deam3pfreqE.size() == 0){
            throw runtime_error("Error the damage profiles do not exist. Unable to proceed.");
        }
    }
    Damage dmg;
    dmg.initDeamProbabilities(deam5pfreqE,deam3pfreqE);
    
    if (!dbprefixFound){
        throw runtime_error("No database specified. Please choose a taxon of interest and specify it with the --dbprefix option. You can create a graph for you taxon of interested by using the make_graph_file.sh script.");
    }


    vector<Clade *> * clade_vec = ek.load_clade_info(cladefilename, lengthToProf);
    if (clade_vec->empty()) {
    throw std::runtime_error("Error: The clade vector is empty. Unable to proceed. Check if the soibean.clade file is not empty.");
    }

    if (iter < burnin) {
    throw std::runtime_error("The number of iterations must be higher than the burn-in period. Unable to proceed.");
    }

   
    cerr << "Reading in variation graph ..." << endl;

  
    auto [nodevector, minid, graph, node_path_matrix, path_names] = ek.readPathHandleGraph(ogfilename, 1, gbwtfilename, dbprefixS, clade_vec);
    if (nodevector.empty()) {
	throw std::runtime_error("Error: The nodevector is empty. Unable to proceed.");
    }
    if (path_names.empty()) {
	throw std::runtime_error("Error: The path_names vector is empty. Unable to proceed.");
    }
    if (node_path_matrix.empty()) {
	throw std::runtime_error("Error: The node_path_matrix is empty. Unable to proceed.");
    }
    
#ifdef PRINTLCA
    cerr << "TOTAL NUMBER OF PATHS: " << path_names.size() << endl;
    for (int i = 0; i < path_names.size(); ++i){
        cerr << i << '\t' << path_names[i] << endl;
    }
#endif
    if(!inputThres){
        PATHTHRES = path_names.size();
    }
    //read information about different taxa

    //vector<vector<tuple<int, int, double, double >>> chunks =  ek.load_clade_chunks(binsfilename);

    const vector<double> qscore_vec = ek.get_qscore_vec();
    

    cerr << "Collecting path information ..." << endl;

    vector<vector<string>> nodepaths;

    for (int i = minid; i < minid+nodevector.size(); ++i){

        //printprogressBarCerr( float(i)/float(nodevector.size()) );

        vector<string> paths;
        //uint64_t node = reinterpret_cast<uint64_t>(nodevector[i]);
        uint64_t node = i;
        // Get the handle for the node
        bdsg::handle_t node_handle = graph.get_handle(node);
        // Find the paths that go through the given node
        paths = soibean::paths_through_node(graph, node_handle);

        nodepaths.push_back(paths);
    }

    //cout << nodepaths.size()<< endl;
    //cout << nodepaths[1].size() << endl;


    cerr << " ... done!" << endl; 

#ifdef DEBUGLCA
    cerr << nodepaths.size() <<" " << nodepaths.at(1).size() << endl; 
    for (int i = 0; i < nodepaths.at(1).size(); ++i){
        cerr << nodepaths.at(6752352)[i] << endl;
    }
#endif


    ////////////////////////////////////  GIRAFFE //////////////////////////////////////

    string first_fifo = tmpdir + random_string(9);
    const char * fifo_A = first_fifo.c_str();
    mkfifo(fifo_A, 0666);
    pid_t wpid;
    const vg::subcommand::Subcommand* sc = NULL;

    pid_t pid1 = fork();
    
    if (pid1 == -1) {
    throw runtime_error("Error in fork");
    }
    
    if(pid1 == 0) {    // Child process
	// Code for writing to the FIFO
	if (gamfilename == "") {
	    //cerr << "Mapping reads..." << endl;
	    ek.map_giraffe(fastq1filename, fastq2filename, n_threads, interleaved, fifo_A, sc, tmpdir, sbdir, dbprefix, altMinFull);
	    //cerr << "and done" << endl;
	    exit(0);
   
	} else {
	    // Redirect buffer in case of GAM input
	    ifstream src(gamfilename);
        ofstream dst(fifo_A);
        dst << src.rdbuf();
        exit(0);
	}
    }
    
    int status;
    // Block the parent process until the child process finishes writing
    //while ((wpid = wait(&status)) > 0);
    
    cerr << "...done!" << endl;
    
    /////////////////////////////////////////////////////////////////////////////////
    
    // OLD (unused): entire_graph / taxaMu were computed here and never read.

    auto gam = analyse_GAM(graph,fifo_A,clade_vec,nodevector, nodepaths, path_names, qscore_vec, false, minid, PATHTHRES, PENALTY ,getDetail, outputfilename ,false, dmg.subDeamDiNuc);
    
    //turn all alignment likelihoods for each path into a vector<vector<int>> for the MCMC input
    vector<vector<double>> probMatrix = convertMapsToVector(gam);
    
    cerr << "Number of paths: " << probMatrix[0].size() << endl;
    cerr << "Number of reads: " << gam->size() << endl;
    
    
    cerr << "Loading tree ... " << endl;
    spidir::Tree taxatree = NULL;  // Initialize taxatree pointer to nullptr
    string treename = treedir+dbprefixS+".new.dnd";
    spidir::readNewickTree(treename.c_str(), &taxatree);
    
    if (taxatree.nodes.size() == 0){
        throw runtime_error("The tree is empty");
    }
    unordered_map <string, int> pathToTreeNode;
    unordered_map <string , string > parentMap;
    int leafcounter = 0;
    double shortestBranch = taxatree.nodes[0]->dist;
    for (int j = 0; j< taxatree.nodes.size(); ++j) {
        if (taxatree.nodes[j]->isLeaf()){
            leafcounter++;
        }
        //cerr << setprecision(14)<< taxatree.nodes[j]->longname << " " << taxatree.nodes[j]->name << " " << taxatree.nodes[j]->dist << endl;
        //cerr << setprecision(14)<< "Parent " << taxatree.nodes[j]->parent->longname << " " << taxatree.nodes[j]->parent->name << " " << taxatree.nodes[j]->parent->dist << endl;
    	pathToTreeNode[taxatree.nodes[j]->longname] = taxatree.nodes[j]->name;
        if (taxatree.nodes[j]->dist < shortestBranch && taxatree.nodes[j]->dist != 0.0){shortestBranch = taxatree.nodes[j]->dist;}

	
        if (taxatree.nodes[j]->parent == NULL){
            parentMap[taxatree.nodes[j]->longname] = taxatree.nodes[j]->longname;
        }else{
            parentMap[taxatree.nodes[j]->longname] = taxatree.nodes[j]->parent->longname;
        }   
    }
    // NOTE (soibean damage-model fix): `con` (the shortest branch of the reference tree, or 0.01) used to be plugged into the
    // per-base likelihood in MCMC::computeBaseLogLike as if it were a sequencing error rate: (1 - con) for a matching base,
    // con/3 for a mismatching one. That number says nothing about the read, its quality scores or its damage, so it was
    // removed from the likelihood (see [FIX 5] in MCMC.h and [FIX 4] in getLCAfromGAM.h). `con` is still computed and passed
    // along so the function signatures stay unchanged, but nothing uses its value any more.
    if (shortestBranch != 0 && shortestBranch < 1){
        con = shortestBranch;
    }else{
        con = 0.01;
    }

    cerr << " ... done!" << endl;
    cerr << "Number of tree nodes " << taxatree.nodes.size() << endl;
    if(taxatree.nodes.size() != probMatrix[0].size()){
        throw runtime_error("The number of tree nodes and paths in the graph is unequal. Unable to proceed. Exiting...");
    }

    // [FIX 8] analyse_GAM keys every per-read map by the FULL graph path name. The MCMC and the signature search look reads up
    // by the tree's node names (spidir longname), which may be shortened versions of the path names. Map every tree node to
    // exactly one graph path (exact name, else the unique path whose name starts with the tree name) and re-key the per-read
    // maps to the tree names, so every later lookup uses one consistent name and nothing is silently default-inserted.
    resolve_tree_path_names(taxatree, path_names, gam);

    MCMC mcmc;

    std::string freqFilename = sbdir+"soibean_db.baseFreq"; 
    std::ifstream freqFile(freqFilename);

    if (!freqFile.is_open()) {
        std::cerr << "Failed to open the base frequency file." << std::endl;
        return 1;
    }

    std::string searchName = dbprefixS;
    std::array<double, 256> freqs = {}; // Initialize all values to 0
    
    std::string line;
    while (std::getline(freqFile, line)) {
        std::istringstream iss(line);
        std::string name;
        double a, c, g, t;

        iss >> name >> a >> c >> g >> t;

        if (name == searchName) {
            freqs['A'] = a;
            freqs['C'] = c;
            freqs['G'] = g;
            freqs['T'] = t;
            break; // Exit the loop once the match is found
        }
    }
    // [FIX 12] a taxon missing from soibean_db.baseFreq left all frequencies at 0, so the HKY terms became NaN and the MCMC died
    // with "HKY is invalid" much later.
    if (freqs['A'] + freqs['C'] + freqs['G'] + freqs['T'] <= 0.0) {
        throw runtime_error("[soibean] No base frequencies for '" + searchName + "' in " + freqFilename + ". Unable to proceed.");
    }

    
    freqs['R'] = freqs['A'] + freqs['G'];
    freqs['Y'] = freqs['C'] + freqs['T'];
    freqs['M'] = 1/(2*(   ((22)*(freqs['A']*freqs['G'])) + ((22)*(freqs['C']*freqs['T'])) + (freqs['A']*freqs['C'] + (freqs['A']*freqs['T']) + (freqs['G']*freqs['C'] + (freqs['G'] * freqs['T']) )) ) );

    vector<int> sigNodes;
    vector<string> sigPaths;

    if(specifiedk){
        if (k > probMatrix[0].size()){
            cerr << "Number for k cannot be larger than the number of tree nodes present. The tree has " << taxatree.nodes.size() << " nodes. Please adjust k accordingly. Exiting..." << endl;
            throw runtime_error("Invalid number of k.");
        }
        cerr << "User specified number of sources was set to k = " << k << ". A random start is being initiated."  << endl;
        sigNodes = soibean::generateRandomNumbers(probMatrix[0].size(), k);
        cerr << "Random starting nodes: ";
        
        for(int i = 0; i < sigNodes.size(); ++i) {
            cerr << sigNodes[i] << " ";
            sigPaths.emplace_back(taxatree.nodes[sigNodes[i]]->longname);
           
        }
        cerr << endl;
    }else{
        //get the signature node frequencies for the k estimnation
        cerr << "Finding the initial estimate ..." << endl;
        unordered_map <string, int> frequencies;
        for (const auto &read :*(gam))
        {

            //cout << read->pathMap["N11"] << endl;

            if (read->mostProbPath.size() == 1)
            {
                //cout << "There is a sig node" << endl;
                frequencies[read->mostProbPath[0]]++;
            }
        }
    
        //cout << freqs['M'] << endl;
        vector<pair<string, int>> freqVec(frequencies.begin(), frequencies.end());
        // ties broken by name so the order (and hence the chosen sources) does not depend on unordered_map iteration order
        sort(freqVec.begin(),freqVec.end(), [](const auto & a, const auto & b){
            return a.second > b.second || (a.second == b.second && a.first < b.first);
        });

        // [FIX 8] find() instead of operator[]: an unknown name used to become tree node 0 silently
        auto treeNodeOf = [&](const string &pathName) {
            auto it = pathToTreeNode.find(pathName);
            if (it == pathToTreeNode.end()) {
                throw runtime_error("[soibean] Path '" + pathName + "' has no node in the tree.");
            }
            return it->second;
        };

        double thres = gam->size()*0.01;
        //cout << thres << endl;
        for (const auto & pair : freqVec)
        {
            if(pair.second >= thres) {
                sigNodes.emplace_back(treeNodeOf(pair.first));
                sigPaths.emplace_back(pair.first);
            }

        }

        // OLD (cutk was always 0): if(cutk > 0){ sigNodes.resize(cutk); sigPaths.resize(cutk); }

        if(sigNodes.empty()){
            // [FIX 11] This fallback used to turn EVERY path that was the unique best hit of at least one read into a source, and
            // the loop below runs the MCMC for every k from 1 to that number (e.g. 15 paths with a few reads each -> k = 1..15,
            // each with all chains). Only the maxFallbackSources paths with the most unique best hits are kept now (freqVec is
            // sorted by that count): they are the best-supported candidates, and the per-k runs still let the user compare k.
            cerr << "No signature node-sets could be identified. Rerunning with no minimum threshold..." << endl;
            if (freqVec.size() > maxFallbackSources) {
                cerr << "[soibean] Warning: " << freqVec.size() << " paths are the unique best hit of at least one read; only the "
                     << maxFallbackSources << " with the most reads are used as starting sources (see --max-fallback-sources)." << endl;
            }
            for (size_t f = 0; f < freqVec.size() && f < maxFallbackSources; ++f)
            {
                sigNodes.emplace_back(treeNodeOf(freqVec[f].first));
                sigPaths.emplace_back(freqVec[f].first);
            }
            if (sigNodes.empty()){
                k = 3;
                specifiedk = true;
                randStart = true;
                cerr << "Still, no signature node-sets could be identified. Initiating the MCMC with k = 3 and random starting nodes." << endl;
            }
        }else{
            for (int sig = 0; sig < sigPaths.size(); ++sig){
                cerr << "Identified signature paths: "<< sigPaths[sig] << " with tree node: " << sigNodes[sig] << endl;
            }
        }

            cerr << "... done! The Identified signature paths are used as input for the MCMC. " << endl;

    
        if (randStart){
            if(sigPaths.empty()){
                sigNodes = soibean::generateRandomNumbers(probMatrix[0].size(), 3);
                for(int i = 0; i < sigNodes.size(); ++i) {
                    sigPaths.emplace_back(taxatree.nodes[sigNodes[i]]->longname);
                 }
            }else{
                 sigNodes = soibean::generateRandomNumbers(probMatrix[0].size(), sigPaths.size());
                 // keep sigPaths in step with the new random sigNodes (they were left at the signature paths)
                 for(size_t i = 0; i < sigNodes.size(); ++i) {
                     sigPaths[i] = taxatree.nodes[sigNodes[i]]->longname;
                 }
            }
            cerr << "Random starting nodes: ";
            
            for(int i = 0; i < sigNodes.size(); ++i) {
                cerr << sigNodes[i] << " ";
               
            }
            cerr << endl;

        }
    }


    string num = outputfilename;
    
    for (size_t i = 0; i < sigNodes.size(); ++i) {

        
        std::vector<int> subVector(sigNodes.begin(), sigNodes.begin() + i + 1);

        double logLike = 0.0L;
        // equal proportions over the sources of THIS run (subVector), not over all signature nodes; .at() so a missing name
        // throws instead of inserting 0. (Only the printed starting value: the MCMC recomputes the likelihood at iteration 0.)
        // OLD: double freq = log(1.0/sigNodes.size());   if (sigPaths.size() == 1){ ... read->pathMap[sigPaths[i]] ... }
        double freq = log(1.0/subVector.size());
        if (subVector.size() == 1){


            for (const auto &read :*(gam))
            {
                logLike += read->pathMap.at(sigPaths[0]);
            }
            cerr << "Initial log-likelihood: " << logLike << endl;

        }else{

            for (const auto &read :*(gam))
            {

                double inter = freq + read->pathMap.at(sigPaths[0]);
                for (int j = 1; j<subVector.size(); ++j)
                {
                    inter = oplusInitnatl(inter, (freq + read->pathMap.at(sigPaths[j])));
                
                }
                logLike += inter;
            }
            cerr << "Initial log-likelihood: " << logLike << endl;

        }
        

        spidir::Tree* taxatreePtr = &taxatree;
        RunTreeProportionParams params(taxatreePtr);
        params.probMatrix = probMatrix;
        params.sources = subVector;
        params.align = gam;
        params.burn = burnin;
        params.maxIter = iter;
        params.chains = chains;
        params.logLike = logLike;
        params.freqs = freqs;

        // Define the number of chains.
        std::vector<std::vector<MCMCiteration>> MCMCiterationsVec(chains);
        
        if (run_mcmc)
        {

            std::ofstream diagnostics;
            // [FIX 13] Statistics are stored per (branch, chain index). The old code kept a vector per branch with one entry per chain
            // in which the branch occurred, took the number of chains from whichever branch came first in the map and then
            // indexed every branch's vector with 0..numChains-1: out of bounds (and written to) as soon as chains visited
            // different branches, which is the normal case since chains 1.. start at random nodes. processMCMCiterations also
            // inserted an empty entry for every branch visited, which got made-up statistics (all 1.0). Now R-hat is computed
            // over the chains in which the branch is a source's placement; with fewer than two such chains it is reported as NA.
            std::map<string, std::map<unsigned int, vector<double>>> branchStatsMap;   // branch -> chain -> {meanProp, varProp, meanPos, varPos}
            unsigned int chainIndex = 0;
            vector<double> chainLogLikes; 
            // OLD: diagnostics.open(num + "Diagnostics" + to_string(subVector.size()) + to_string(chainIndex) + ".txt");   (always ...0.txt)
            diagnostics.open(num + "Diagnostics" + to_string(subVector.size()) + ".txt");
            diagnostics << "Source\tHighest log-likelihood\tfor chain\tRhat for the proportion estimate\tRhat for the branch position estimate\tChains with this placement" << endl;
            // Iterate over each chain
            for (auto& chainVec : MCMCiterationsVec) {
                

                // Set random sources if not the first chain
                if (chainIndex != 0){
                    params.sources = soibean::generateRandomNumbers(probMatrix[0].size(), subVector.size());
                }
                
                std::cerr << "Running chain number: " << chainIndex << std::endl;
                // Run the MCMC process for this chain
                std::vector<MCMCiteration> chainiter = mcmc.run_tree_proportion(params, chainVec, graph, nodepaths, num, n_threads, probMatrix[0].size(), chainIndex, con);

                

                // Process the MCMC iterations to get the statistics map for this chain
                pair<unordered_map<string, vector<vector<double>>>, double> intermStatsMapPair = mcmc.processMCMCiterations(chainiter, subVector.size(), num, chainIndex, taxatreePtr, leafcounter);

                const unordered_map<string, vector<vector<double>>> &intermStatsMap = intermStatsMapPair.first;
                chainLogLikes.emplace_back(intermStatsMapPair.second);
                for (const auto& branchStat : intermStatsMap) {
                    const auto& branchName = branchStat.first;
                    const auto& statsForCurrentChain = branchStat.second;   // one entry per source slot placed on this branch
                    if (statsForCurrentChain.empty() || statsForCurrentChain[0].size() < 4) {
                        continue;
                    }
                    if (statsForCurrentChain.size() > 1) {
                        std::cerr << "Warning: " << statsForCurrentChain.size() << " sources of chain " << chainIndex << " have their main placement on branch "
                                  << branchName << "; the R-hat for this branch uses the first of them." << std::endl;
                    }
                    branchStatsMap[branchName].emplace(chainIndex, statsForCurrentChain[0]);
                }

                chainIndex++;
            }
        

                // Now, calculate R-hat statistics for each branch across the chains that placed a source on it
                const int chainLength = static_cast<int>(iter) - static_cast<int>(burnin);

                if (chainLength <= 0) {
                    std::cerr << "Warning: Chain length is zero or negative. Ensure iter is greater than burnin." << std::endl;
                }

                // Highest log-likelihood over all chains, and the chain it came from
                double maxLogLike = chainLogLikes.empty() ? -std::numeric_limits<double>::infinity() : chainLogLikes[0];
                int maxIndex = 0;
                for (int h = 0; h < (int)chainLogLikes.size(); ++h) {
                    if (chainLogLikes[h] > maxLogLike) {
                        maxLogLike = chainLogLikes[h];
                        maxIndex = h;
                    }
                }

                for (const auto& branchStat : branchStatsMap) {
                    const auto& branchName = branchStat.first;
                    const auto& perChain = branchStat.second;

                    std::vector<double> Propmeans, Propvariances, Posmeans, Posvariances;
                    for (const auto& chainStat : perChain) {
                        Propmeans.push_back(chainStat.second[0]);
                        Propvariances.push_back(chainStat.second[1]);
                        Posmeans.push_back(chainStat.second[2]);
                        Posvariances.push_back(chainStat.second[3]);
                    }

                    string PropRhatStr = "NA";
                    string PosRhatStr = "NA";
                    if (perChain.size() < 2) {
                        std::cerr << "Warning: branch " << branchName << " is a source placement in " << perChain.size() << " of " << chains
                                  << " chain(s); R-hat needs at least two chains and is reported as NA." << std::endl;
                    } else {
                        // Calculate R-hat for proportions
                        double PropRhat = soibean::calculateRhat(Propmeans, Propvariances, chainLength);
                        if (isnan(PropRhat)) {
                            std::cerr << "Warning: R-hat for the proportion estimate is NaN for branch " << branchName 
                                      << " due to handling a single source." << std::endl;
                        } else if (PropRhat > 1.05) {
                            std::cerr << "Warning: R-hat for proportion of branch " << branchName 
                                      << " is above 1.05, indicating that the chains have not converged for the parameter." << std::endl;
                        }

                        // Calculate R-hat for positions
                        double PosRhat = soibean::calculateRhat(Posmeans, Posvariances, chainLength);
                        if (isnan(PosRhat)) {
                            std::cerr << "Warning: R-hat cannot be computed for branch " << branchName 
                                      << ". The value for the parameter is identical in every iteration." << std::endl;
                        } else if (PosRhat > 1.05) {
                            std::cerr << "Warning: R-hat for position of branch " << branchName 
                                      << " is above 1.05, indicating that the chains have not converged for the parameter." << std::endl;
                        }
                        PropRhatStr = to_string(PropRhat);
                        PosRhatStr = to_string(PosRhat);
                    }

                    // Write the R-hat statistics for this branch to the diagnostics file
                    diagnostics << branchName << '\t' << maxLogLike << '\t' << maxIndex << '\t' << PropRhatStr << '\t' << PosRhatStr << '\t'
                                << perChain.size() << '/' << chains << std::endl;
            }
        }

    }

    remove(fifo_A);

return 0;
}


