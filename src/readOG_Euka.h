#include "dbcheck.h"
#pragma once
#include <gbwtgraph/gbwtgraph.h>
#include <gbwt/metadata.h>
#include <gbwtgraph/path_cover.h>
#include <vg/io/vpkg.hpp>
#include <vg/vg.pb.h>
#include <vg.hpp>
#include <handlegraph/handle_graph.hpp>
#include "handlegraph/path_handle_graph.hpp"
#include "bdsg/hash_graph.hpp"
#include "algorithms/distance_to_head.hpp"
#include "algorithms/distance_to_tail.hpp"
#include "handle.hpp"
#include "io/save_handle_graph.hpp"
#include "NodeInfo.h"
#include "HaploCart.h"
#include "Euka.h"
#include "soibean.h"
#include "progress_bar.hpp"
#include <iostream>
#include <thread>
#include <chrono>
using namespace std::chrono;
using namespace vg;
using namespace vg::algorithms;
using namespace google::protobuf;


tuple<vector<NodeInfo *>, int, bdsg::HashGraph,vector<vector<bool>>, vector<string>> Euka::readPathHandleGraph (string & ogfilename, int n_threads, string &gbtwfilename, string &db_prefix,  vector<Clade *> * & clade_vec, bool build_node_path_matrix) {

    require_database_files({ogfilename, gbtwfilename}, "euka/soibean/assembly", "Check the database folder and the prefix given with --dbprefix (the files are <prefix>.og and <prefix>.gbwt).");
    bdsg::HashGraph graph;
    graph.deserialize(ogfilename);
    const int minid = graph.min_node_id();
    const int maxid = graph.max_node_id();
    // create path support file 
    size_t N_nodes = graph.get_node_count();

    vector<string> pathNames;
    unsigned int p_index = 0;
    graph.for_each_path_handle([&](const handlegraph::path_handle_t &path_handle) {
        string path_name = graph.get_path_name(path_handle);
        //cerr << p_index << '\t' << path_name << endl;
        pathNames.emplace_back(path_name);
        p_index++;
    });

    size_t N_paths = pathNames.size();




    // [EUKA FIX] Only built when asked for (soibean checks that it is non-empty; nothing reads its contents). euka skips it:
    // N_nodes x N_paths bits is ~5 GB for euka_db, and the GBWT is only loaded for it.
    // NOTE (not changed, soibean/keelime behaviour kept): extract(path_id) returns GBWT node encodings (2*id+orientation)
    // of GBWT sequence path_id, so this matrix does not hold real node x path memberships.
    vector<vector<bool>> node_path_matrix;
    if (build_node_path_matrix) {
    // load gbwt graph file
    auto gbwt_graph = vg::io::VPKG::load_one<gbwt::GBWT>(gbtwfilename);
    node_path_matrix.assign(N_nodes, vector<bool>(N_paths, false));

    for (size_t path_id = 0; path_id < N_paths; ++path_id) {
        // Get the nodes in the path
        gbwt::vector_type path_nodes = gbwt_graph->extract(path_id);
        for (const auto& node_id : path_nodes) {
            //cout << node_id << " "; 
            // Convert the GBWT node ID to the node handle in the graph
            bdsg::handle_t handle = graph.get_handle(node_id);
            // Determine the index in the node_path_matrix
            int64_t index = graph.get_id(handle) - 1;
            //cout << index << endl;
            if (index >= 0 && index < N_nodes) {
                node_path_matrix[index][path_id] = true;
                //cout << "I get positive too " << endl; 
            }
            
        }
        //cout << endl;
    
    }
    } // end if build_node_path_matrix

    
    vector<NodeInfo *> nodevector;
    const int cladeid=0;
    // [EUKA FIX] nbpaths was left uninitialised when db_prefix was neither soibean_db/euka_db nor a clade name, and
    // NodeInfo allocates nbpaths bools per node (pathsgo) that euka/soibean/keelime never read (~40 GB for euka_db:
    // ~6.9M nodes x ~5800 paths). No per-node path flags are allocated any more.
    // OLD: int nbpaths; if (db_prefix == "soibean_db" || db_prefix == "euka_db"){nbpaths = pathNames.size();} else {nbpaths = clade noPaths;}
    const int nbpaths = 0;

    ProgressBar p(maxid-minid);
    p.SetFrequencyUpdate(200);

    auto start = high_resolution_clock::now();

    for(int64 i=minid;i<=maxid;++i){

        NodeInfo * nodetoadd = new NodeInfo(i,nbpaths,cladeid);
        if (graph.has_node(i)) {
            const auto nodehandle = graph.get_handle(i);
            nodetoadd->seq = graph.get_sequence(nodehandle);
        }
        nodevector.emplace_back(move(nodetoadd));

        p.Progressed(i-minid);

        //std::this_thread::sleep_for (std::chrono::milliseconds(10));
    }

    auto stop = high_resolution_clock::now();

    cerr << "Reading graph takes " << duration_cast<seconds>(stop - start).count() << " seconds" << endl;

    assert(nodevector.size() != 0);
    assert(minid != 0);
    // Check if at least one true value exists
    bool hasTrueValue = false;
    for (const auto& row : node_path_matrix) {
        for (bool value : row) {
            if (value) {
                hasTrueValue = true;
                break;
            }
        }
        if (hasTrueValue) {
            break;
        }
    }

    //assert(hasTrueValue);
    assert(pathNames.size() != 0);

    


   // moved, not copied: the HashGraph and the matrix can be large
   return make_tuple(std::move(nodevector), minid, std::move(graph), std::move(node_path_matrix), std::move(pathNames));
}
