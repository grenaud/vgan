#pragma once
// conscons: consensus of consensuses.
//
// Reads the replicate file written by 'vgan ajvar' (many independent endogenous-genome inferences, each with its own draw of the
// contamination rate and the deamination profile) and merges them into ONE posterior per alignment column and per insertion:
//     P(allele a at column x) = mean over replicates of the replicate's posterior for a
// This marginalises over the uncertainty in contamination and damage, so a base that is only called under optimistic draws gets a
// low quality, and every base and indel carries an explicit uncertainty (PHRED of the probability that the call is wrong).
#include <string>
#include <vector>

using namespace std;

namespace ajvar_ {

struct ConsConsOptions {
    string out = "conscons";                 // output prefix
    string name = "endogenous";              // FASTA record name stem
    vector<double> thresholds = {0, 30, 50}; // one FASTA per PHRED threshold (bases below it become N)
    double insertion_min_p = 0.5;            // an insertion is part of the consensus when its posterior is at least this
};

struct ConsConsSummary {
    int ncols = 0, replicates = 0;
    int covered_columns = 0;
    vector<int> called_bases;                // per threshold: bases emitted (not N)
    vector<int> masked_bases;                // per threshold: N's
    vector<string> fasta_paths;
    string table_path, insertion_path;
};

// Returns false (and sets err) on malformed input.
bool run_conscons(const string &replicates_path, const ConsConsOptions &opt, ConsConsSummary &summary, string &err);

} // namespace ajvar_

class ConsCons {
public:
    ConsCons();
    ~ConsCons();
    string usage() const;
    const int run(int argc, char *argv[], const string &cwdProg);
};
