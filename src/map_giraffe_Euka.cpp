#include "Euka.h"
#include "giraffe_cache.h"
#include "index_registry.hpp"
#include <random>
#include <filesystem>


//#define DEBUGGIRAFFE
using namespace vg;

// Read k and w from a gbwtgraph minimizer index header (MinimizerHeader: uint32 tag, uint32 version, uint64 k,
// uint64 w_or_s, ..., uint64 flags). Same layout in the vg v1.44 (version 8) and v1.76 (version 11) files.
// Returns false (k/w untouched) if the file is missing, not a minimizer index, built with syncmers, or implausible.
static bool read_minimizer_kw(const string &path, size_t &k, size_t &w) {
    ifstream in(path, ios::binary);
    if (!in) { return false; }
    std::uint32_t tag = 0, version = 0;
    std::uint64_t hk = 0, hw = 0, skip[5], flags = 0;
    in.read(reinterpret_cast<char*>(&tag), sizeof(tag));
    in.read(reinterpret_cast<char*>(&version), sizeof(version));
    in.read(reinterpret_cast<char*>(&hk), sizeof(hk));
    in.read(reinterpret_cast<char*>(&hw), sizeof(hw));
    in.read(reinterpret_cast<char*>(skip), sizeof(skip));   // keys, unused, capacity, values, unique
    in.read(reinterpret_cast<char*>(&flags), sizeof(flags));
    if (!in || tag != 0x31513151) { return false; }
    if (flags & 0x0100) { return false; }                     // FLAG_SYNCMERS: w_or_s is s, not w
    if (hk < 1 || hk > 31 || hw < 1 || hw > 255) { return false; }
    k = hk; w = hw;
    return true;
}

const char get_dummy_qual_score(double &background_error_prob)             {
    // Given a background error probability, return a dummy quality score for the artificial FASTQ reads
    string illumina_encodings = "!\"#$%&'()*+,-./0123456789:;<=>?@ABCDEFGHI";
    const int Q = -10 * log10(background_error_prob);
    return illumina_encodings[Q];
                                                                           }


void Euka::map_giraffe(string fastq1filename, string fastq2filename, const int n_threads, bool interleaved,
		       const char * fifo_A, const vg::subcommand::Subcommand* sc,
		       const string &tmpdir, const string &cwdProg, const string &prefix, const string &minprefix){
    cerr << "Mapping reads..." << endl;

    int retcode;
    vector<string> arguments;
    arguments.emplace_back("vg");
    arguments.emplace_back("giraffe");

    auto normal_cout = cout.rdbuf();
    ofstream cout(fifo_A);
    std::cout.rdbuf(cout.rdbuf());

    // Map with VG Giraffe to generate a GAM file
    string minimizer_to_use= minprefix + ".min";

    // giraffe's zipcode-based seed clustering (new in this vg version) always
    // needs a zipcode-annotated minimizer index. Whenever the plain `-m`
    // file given above lacks a matching "<prefix>.shortread.zipcodes" file
    // next to it (true for euka_db.min/Ursidae.min/etc, which predate
    // zipcodes), giraffe silently DISCARDS it and rebuilds a fresh
    // minimizer+zipcode pair from the graph itself using
    // IndexingParameters::short_read_minimizer_k/w -- hardcoded to 29/11
    // (vg's generic default) with NO command-line flag to override it. This
    // means whatever k/w the on-disk .min file was actually built with is
    // irrelevant at runtime. The original production euka_db.min (confirmed
    // by reading its on-disk header before the v1.75 migration) was built
    // with k=20/w=10, matching this project's own short-read/ancient-DNA
    // convention used elsewhere (soibean's make_graph_files.sh, HaploCart's
    // k17_w18.min) -- vg's 29/11 default requires reads of at least 39bp to
    // find even one minimizer, silently dropping shorter/more-degraded
    // fragments that are exactly euka/soibean's signal of interest. Setting
    // these here (IndexingParameters is a plain public static struct, safe
    // to set before any in-process giraffe invocation) restores that
    // sensitivity without needing a CLI flag vg doesn't provide.
    //
    // [KEELIME FIX] The k/w now come from the header of the minimizer file actually given (-M <prefix> ->
    // <prefix>.min), so the old sensitive/recommended/conservative files (<db>.sen/.rec/.con.min, k10w3 / k17w8 /
    // k20w10) select their own parameters again. The default <dbprefix>.min files of euka/soibean are k20/w10, so
    // their behaviour is unchanged; 20/10 also remains the fallback if the header cannot be read.
    size_t mk = 20, mw = 10;
    if (!read_minimizer_kw(minimizer_to_use, mk, mw)) {
        cerr << "[vgan] Warning: could not read k/w from " << minimizer_to_use << "; using k=20, w=10" << endl;
    }
    IndexingParameters::short_read_minimizer_k = mk;
    IndexingParameters::short_read_minimizer_w = mw;
    cerr << "Minimizer parameters for giraffe: k=" << mk << ", w=" << mw << " (from " << minimizer_to_use << ")" << endl;

    // [EUKA FIX] giraffe caches the rebuilt minimizer/zipcode index next to the graph as
    // <prefix>.shortread.withzip.min / <prefix>.shortread.zipcodes. Re-loading that cache in a later run trips
    // `SnarlDistanceIndex::get_node_from_sentinel: Assertion is_chain(parent_chain)` (see CLAUDE.md "Giraffe index cache
    // gotcha"), so remove it before every mapping run.
    {
        namespace stdfs = std::filesystem;
        const stdfs::path prefix_path(prefix);
        const stdfs::path dir = prefix_path.has_parent_path() ? prefix_path.parent_path() : stdfs::path(".");
        const string base = prefix_path.filename().string() + ".";
        std::error_code ec;
        vector<stdfs::path> stale_cache;
        for (stdfs::directory_iterator it(dir, ec), end; !ec && it != end; it.increment(ec)) {
            const string fname = it->path().filename().string();
            if (fname.rfind(base, 0) == 0 && fname.find(".shortread.") != string::npos) {
                stale_cache.emplace_back(it->path());
            }
        }
        for (const auto &cache_file : stale_cache) {
            std::error_code rec;
            stdfs::remove(cache_file, rec);
            if (rec) {
                cerr << "[euka] Warning: could not remove stale giraffe cache " << cache_file.string() << " (" << rec.message()
                     << "); giraffe may crash re-loading it. Delete it by hand." << endl;
            }
        }
        if (ec) {
            cerr << "[euka] Warning: could not scan " << dir.string() << " for stale giraffe cache files (" << ec.message() << ")" << endl;
        }
    }

    if (fastq1filename == "") {
        std::cout.rdbuf(normal_cout);
        throw std::runtime_error("[euka] Error, no input reads: give -fq1 (and optionally -fq2) or a GAM file with -g");
    }

    // [EUKA FIX] -t was parsed but never passed to giraffe, which then used its default thread count
    const string n_threads_str = to_string(n_threads);
    int giraffe_ret = 0;

    if (fastq1filename != "" && fastq2filename != "")
	{

	    arguments.emplace_back("-f");
	    arguments.emplace_back(fastq1filename);
	    arguments.emplace_back("-f");
	    arguments.emplace_back(fastq2filename);
	    arguments.emplace_back("-Z");
	    arguments.emplace_back(prefix + ".giraffe.gbz");
	    arguments.emplace_back("-d");
	    arguments.emplace_back(prefix + ".dist");
	    // the stale shortread caches were removed above, so this passes minimizer_to_use (keelime -M .sen/.rec)
	    add_giraffe_minimizer_args(arguments, prefix + ".giraffe.gbz", minimizer_to_use);
	    arguments.emplace_back("-t");
	    arguments.emplace_back(n_threads_str);
	    char** argvtopass = new char*[arguments.size()];
	    for (int i=0;i<arguments.size();i++) {
		argvtopass[i] = const_cast<char*>(arguments[i].c_str());
	    }

	    auto* sc = vg::subcommand::Subcommand::get(arguments.size(), argvtopass);	    
	    auto normal_cerr = cerr.rdbuf();
	    //std::cerr.rdbuf(NULL);
	    giraffe_ret = (*sc)(arguments.size(), argvtopass);
	    delete[] argvtopass;
	    //std::cerr.rdbuf(normal_cerr);

	}

    else if (fastq1filename != "" && fastq2filename == "")
	{
	    arguments.emplace_back("-f");
	    arguments.emplace_back(fastq1filename);
	    arguments.emplace_back("-Z");
	    arguments.emplace_back(prefix + ".giraffe.gbz");
	    arguments.emplace_back("-d");
	    arguments.emplace_back(prefix + ".dist");
	    // the stale shortread caches were removed above, so this passes minimizer_to_use (keelime -M .sen/.rec)
	    add_giraffe_minimizer_args(arguments, prefix + ".giraffe.gbz", minimizer_to_use);
	    arguments.emplace_back("-t");
	    arguments.emplace_back(n_threads_str);

	    if (interleaved) {
		arguments.emplace_back("-i");
	    }

	    char** argvtopass = new char*[arguments.size()];
	    for (int i=0;i<arguments.size();i++) {
		argvtopass[i] = const_cast<char*>(arguments[i].c_str());
#ifdef DEBUGGIRAFFE		
		cerr<<"argvtopass["<<i<<"] = "<<argvtopass[i] <<endl;
#endif
	    }

	    auto* sc = vg::subcommand::Subcommand::get(arguments.size(), argvtopass);
	    auto normal_cerr = cerr.rdbuf();
	    //std::cerr.rdbuf(NULL);
	    giraffe_ret = (*sc)(arguments.size(), argvtopass);
	    //std::cerr.rdbuf(normal_cerr);
	    delete[] argvtopass;

	}

    std::cout.rdbuf(normal_cout);
    // [EUKA FIX] a giraffe failure used to be silent (the reader just saw an empty GAM)
    if (giraffe_ret != 0) {
        throw std::runtime_error("[euka] Error, vg giraffe failed with exit code " + to_string(giraffe_ret));
    }
    std::cerr << "Reads mapped" << endl;
}




