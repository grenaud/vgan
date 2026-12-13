#ifndef DBCHECK_H
#define DBCHECK_H

#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

// A missing database file otherwise ends in a confusing message from the graph library
// ("Error rewinding to load non-magic-prefixed SerializableHandleGraph"), or in a crash.
// Call this before loading, with every file the tool needs. It throws one error that
// lists all the files that are missing and says where to look.
inline void require_database_files(const std::vector<std::string> &files, const std::string &tool, const std::string &hint) {
    std::string missing;
    std::string folder_missing;
    for (const std::string &f : files) {
        std::error_code ec;
        if (!std::filesystem::is_regular_file(f, ec)) {
            missing += "\n  " + f;
            const std::filesystem::path dir = std::filesystem::path(f).parent_path();
            if (folder_missing.empty() && !dir.empty() && !std::filesystem::is_directory(dir, ec)) {
                folder_missing = dir.string();
            }
        }
    }
    if (missing.empty()) { return; }
    std::string msg = "[" + tool + "] Database file(s) not found:" + missing + "\n";
    if (!folder_missing.empty()) {
        msg += "The folder " + folder_missing + " does not exist. ";
    }
    msg += hint + " The databases and their download links are described in the README, section 'Database files'.";
    throw std::runtime_error(msg);
}

#endif
