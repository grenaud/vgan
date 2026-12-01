#ifndef GIRAFFE_CACHE_H
#define GIRAFFE_CACHE_H
// Helper for the in-process `vg giraffe` calls of HaploCart, euka and soibean.
//
// With the vg version used here (v1.75), giraffe needs a minimizer index that carries zipcodes. The `-m <name>.min`
// files shipped with the databases do not have them, so on the first run giraffe ignores that file, builds a new
// minimizer + zipcode pair and writes it next to the graph as <name>.shortread.withzip.min and <name>.shortread.zipcodes.
// On a later run giraffe takes the `-m` file as the minimizer index again, but guesses the zipcodes file from disk.
// The zipcodes then belong to another minimizer index, and giraffe fails (out_of_range / no reads mapped, signal 6).
//
// add_giraffe_minimizer_args() adds the `-m` arguments so that the two always belong together:
//  - both cache files exist: pass both, `-m <name>.shortread.withzip.min -z <name>.shortread.zipcodes`;
//  - only one exists (interrupted run, partial copy): it cannot be trusted, so it is removed and giraffe rebuilds both;
//  - none exists: pass the database's `-m` file as before and let giraffe build (and write) the pair.
#include <string>
#include <vector>
#include <iostream>
#include <filesystem>
#include <system_error>

inline void add_giraffe_minimizer_args(std::vector<std::string> &arguments, const std::string &gbz_path,
                                       const std::string &minimizer_file) {
    namespace fs = std::filesystem;
    std::string prefix = gbz_path;
    for (const std::string suffix : {".giraffe.gbz", ".gbz"}) {
        if (prefix.size() > suffix.size() && prefix.compare(prefix.size() - suffix.size(), suffix.size(), suffix) == 0) {
            prefix.erase(prefix.size() - suffix.size());
            break;
        }
    }
    const std::string min_cache = prefix + ".shortread.withzip.min";
    const std::string zip_cache = prefix + ".shortread.zipcodes";
    std::error_code ec;
    const bool has_min = fs::is_regular_file(min_cache, ec);
    const bool has_zip = fs::is_regular_file(zip_cache, ec);
    if (has_min && has_zip) {
        arguments.emplace_back("-m");
        arguments.emplace_back(min_cache);
        arguments.emplace_back("-z");
        arguments.emplace_back(zip_cache);
        return;
    }
    for (const std::string &f : {min_cache, zip_cache}) {
        if ((has_min || has_zip) && fs::exists(f, ec)) {
            std::error_code rec;
            fs::remove(f, rec);
            if (rec) {
                std::cerr << "Warning: " << f << " is incomplete and cannot be removed (" << rec.message()
                          << "); giraffe may fail. Delete it by hand." << std::endl;
            } else {
                std::cerr << "Removed " << f << " (its partner file is missing); it is rebuilt now." << std::endl;
            }
        }
    }
    arguments.emplace_back("-m");
    arguments.emplace_back(minimizer_file);
}
#endif
