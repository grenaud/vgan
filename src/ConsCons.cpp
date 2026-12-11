#include "ConsCons.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <gzstream.h>

namespace ajvar_ {

static const char ALLELE_CHAR[6] = {'A', 'C', 'G', 'T', '-', 'N'};
static int allele_index(char c) {
    switch (c) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; case '-': return 4; default: return 5; }
}
// inverse of the writer's phred_char: error probability from the quality character (capped at 93)
static double perr_of(char c) { return std::pow(10.0, -(double) (c - 33) / 10.0); }
static double phred_of(double perr) { return perr <= 1e-30 ? 300.0 : -10.0 * std::log10(perr); }

static vector<string> split(const string &s, char d) {
    vector<string> out; size_t a = 0;
    for (;;) { size_t b = s.find(d, a); out.push_back(s.substr(a, b == string::npos ? string::npos : b - a)); if (b == string::npos) break; a = b + 1; }
    return out;
}

bool run_conscons(const string &path, const ConsConsOptions &opt, ConsConsSummary &S, string &err) {
    igzstream in;
    in.open(path.c_str(), ios::in);
    if (!in.good()) { err = "cannot open " + path; return false; }
    string line;
    int ncols = 0;
    string refseq, gappy;
    while (getline(in, line)) {
        if (line.rfind("#ajvar_replicates", 0) == 0) {
            for (auto &f : split(line, '\t')) if (f.rfind("ncols=", 0) == 0) ncols = stoi(f.substr(6));
        } else if (line.rfind("#gappy\t", 0) == 0) gappy = line.substr(7);
        else if (line.rfind("#refseq\t", 0) == 0) refseq = line.substr(8);
        else if (line.empty()) continue;
        else if (line[0] == '>') break;
        else if (line[0] != '#') { err = "unexpected line before the first replicate"; return false; }
    }
    if (ncols <= 0 || (int) gappy.size() != ncols) { err = "header lacks ncols / #gappy (not an ajvar replicate file?)"; return false; }

    vector<array<double, 5>> post(ncols, array<double, 5>{0, 0, 0, 0, 0});
    vector<array<int, 5>> votes(ncols, array<int, 5>{0, 0, 0, 0, 0});     // how many replicates call each allele best
    vector<int> nrep_cov(ncols, 0);
    struct InsAgg { double sum = 0; int n = 0; };
    vector<map<string, InsAgg>> ins(ncols);
    int reps = 0;

    bool have_header = (line.size() > 0 && line[0] == '>');
    while (have_header) {
        string best, bq, sec, sq, insl;
        if (!getline(in, best) || !getline(in, bq) || !getline(in, sec) || !getline(in, sq) || !getline(in, insl)) { err = "truncated replicate " + to_string(reps); return false; }
        if ((int) best.size() != ncols || (int) bq.size() != ncols || (int) sec.size() != ncols || (int) sq.size() != ncols) { err = "replicate " + to_string(reps) + " has the wrong length"; return false; }
        for (int x = 0; x < ncols; ++x) {
            const int b1 = allele_index(best[x]);
            if (b1 == 5) continue;                                  // no coverage in this replicate
            int b2 = allele_index(sec[x]);
            if (b2 == b1) b2 = 5;                                   // a second allele identical to the best one carries no information
            const double err1 = perr_of(bq[x]);
            const double p2 = b2 == 5 ? 0.0 : std::min(err1, 1.0 - perr_of(sq[x]));
            double q[5] = {0, 0, 0, 0, 0};
            q[b1] = 1.0 - err1;
            if (b2 < 5) q[b2] = p2;
            const double rest = max(0.0, err1 - p2);
            const int n_other = 5 - 1 - (b2 < 5 ? 1 : 0);
            for (int a = 0; a < 5; ++a) if (a != b1 && a != b2) q[a] = n_other > 0 ? rest / n_other : 0.0;
            for (int a = 0; a < 5; ++a) post[x][a] += q[a];
            ++votes[x][b1];
            ++nrep_cov[x];
        }
        if (insl != ".") {
            for (auto &item : split(insl, ';')) {
                auto f = split(item, ':');
                if (f.size() != 3) continue;
                const int col = stoi(f[0]);
                if (col < 0 || col >= ncols) continue;
                auto &a = ins[col][f[1]];
                a.sum += stod(f[2]); ++a.n;
            }
        }
        ++reps;
        // next header
        if (!getline(in, line)) break;
        have_header = line.size() > 0 && line[0] == '>';
    }
    if (reps == 0) { err = "no replicates in " + path; return false; }

    S.ncols = ncols; S.replicates = reps;

    // consensus allele and confidence per column
    vector<int> cons(ncols, 5);
    vector<double> conf(ncols, 0);
    vector<array<double, 5>> prob(ncols, array<double, 5>{0, 0, 0, 0, 0});
    for (int x = 0; x < ncols; ++x) {
        if (nrep_cov[x] == 0) continue;
        double tot = 0;
        for (int a = 0; a < 5; ++a) { prob[x][a] = post[x][a] / nrep_cov[x]; tot += prob[x][a]; }
        for (int a = 0; a < 5; ++a) prob[x][a] /= tot;
        int b = 0; for (int a = 1; a < 5; ++a) if (prob[x][a] > prob[x][b]) b = a;
        // near-ties (an almost flat merged posterior) are resolved by how many replicates called each allele best
        for (int a = 0; a < 5; ++a) if (a != b && prob[x][b] - prob[x][a] < 0.02 && votes[x][a] > votes[x][b]) b = a;
        double others = 0; for (int a = 0; a < 5; ++a) if (a != b) others += prob[x][a];
        cons[x] = b; conf[x] = min(93.0, phred_of(others));
        ++S.covered_columns;
    }

    // insertions: posterior = mean over ALL replicates (a replicate that does not report the insertion contributes 0)
    ofstream itab(opt.out + "_insertions.tsv");
    S.insertion_path = opt.out + "_insertions.tsv";
    itab << "after_column\tsequence\tposterior\tphred\treplicates_reporting\n" << setprecision(6);
    vector<vector<pair<string, double>>> called_ins(ncols);
    for (int x = 0; x < ncols; ++x)
        for (auto &kv : ins[x]) {
            const double p = kv.second.sum / reps;
            itab << x + 1 << '\t' << kv.first << '\t' << p << '\t' << (p > 0.5 ? min(93.0, phred_of(1.0 - p)) : 0.0) << '\t' << kv.second.n << '\n';
            if (p >= opt.insertion_min_p) called_ins[x].push_back({kv.first, p});
        }

    // FASTA outputs; the output position of every column is recorded for the first (least filtered) threshold
    S.called_bases.assign(opt.thresholds.size(), 0);
    S.masked_bases.assign(opt.thresholds.size(), 0);
    vector<int> outpos(ncols, 0);
    for (size_t t = 0; t < opt.thresholds.size(); ++t) {
        const double thr = opt.thresholds[t];
        string seq;
        for (int x = 0; x < ncols; ++x) {
            const size_t before = seq.size();
            if (cons[x] == 5) { if (gappy[x] == '0') { seq += 'N'; ++S.masked_bases[t]; } }
            else if (cons[x] == 4) { if (conf[x] < thr && gappy[x] == '0') { seq += 'N'; ++S.masked_bases[t]; } }
            else if (conf[x] >= thr) { seq += ALLELE_CHAR[cons[x]]; ++S.called_bases[t]; }
            else { seq += 'N'; ++S.masked_bases[t]; }
            if (t == 0 && seq.size() > before) outpos[x] = (int) seq.size();
            for (auto &ic : called_ins[x]) if (min(93.0, phred_of(1.0 - ic.second)) >= thr) { seq += ic.first; S.called_bases[t] += (int) ic.first.size(); }
        }
        ostringstream fn;
        if (thr == 0) fn << opt.out << ".fa"; else fn << opt.out << ".q" << (int) thr << ".fa";
        ofstream f(fn.str());
        f << '>' << opt.name << (thr == 0 ? "" : "_q" + to_string((int) thr)) << " replicates=" << reps << " phred>=" << thr << "\n";
        for (size_t i = 0; i < seq.size(); i += 80) f << seq.substr(i, 80) << '\n';
        S.fasta_paths.push_back(fn.str());
    }

    // per-column table
    ofstream tab(opt.out + "_positions.tsv");
    S.table_path = opt.out + "_positions.tsv";
    tab << "column\treference\tconsensus\tphred\tp_A\tp_C\tp_G\tp_T\tp_gap\treplicates_with_coverage\treplicate_agreement\talignment_only_column\tposition_in_unfiltered_fasta\n" << setprecision(6);
    for (int x = 0; x < ncols; ++x) {
        const char ref = x < (int) refseq.size() ? refseq[x] : 'N';
        if (nrep_cov[x] == 0) { tab << x + 1 << '\t' << ref << "\tN\t0\t.\t.\t.\t.\t.\t0\t.\t" << gappy[x] << '\t' << (outpos[x] ? to_string(outpos[x]) : ".") << '\n'; continue; }
        tab << x + 1 << '\t' << ref << '\t' << ALLELE_CHAR[cons[x]] << '\t' << conf[x];
        for (int a = 0; a < 5; ++a) tab << '\t' << prob[x][a];
        tab << '\t' << nrep_cov[x] << '\t' << (double) votes[x][cons[x]] / nrep_cov[x] << '\t' << gappy[x] << '\t' << (outpos[x] ? to_string(outpos[x]) : ".") << '\n';
    }
    return true;
}

} // namespace ajvar_

// ------------------------------------------------------------------------------------------------ subcommand
ConsCons::ConsCons() {}
ConsCons::~ConsCons() {}

string ConsCons::usage() const {
    stringstream u;
    u << "Usage: vgan conscons -r [replicates.gz] -o [prefix] [options]\n\n"
      << "Consensus of consensuses: merges the independent endogenous-genome inferences written by 'vgan ajvar'\n"
      << "(<prefix>_replicates.txt.gz) into one posterior per alignment column and per insertion.\n\n"
      << "Options:\n"
      << "\t-r [STR]\t\treplicate file written by ajvar\n"
      << "\t-o [STR]\t\toutput prefix (default: conscons)\n"
      << "\t--name [STR]\t\tFASTA record name (default: endogenous)\n"
      << "\t--phred [LIST]\t\tcomma-separated PHRED thresholds, one FASTA each (default: 0,30,50)\n"
      << "\t--insertion-min-p [FLOAT]\tposterior needed to include an insertion (default: 0.5)\n\n"
      << "Outputs: <prefix>.fa, <prefix>.q30.fa, ... ; <prefix>_positions.tsv (per-column posterior and PHRED);\n"
      << "         <prefix>_insertions.tsv (per-insertion posterior).\n";
    return u.str();
}

const int ConsCons::run(int argc, char *argv[], const string &cwdProg) {
    (void) cwdProg;
    ajvar_::ConsConsOptions opt;
    string rep;
    for (int i = 1; i < argc; ++i) {
        const string a = argv[i];
        auto need = [&]() -> string { if (i + 1 >= argc) throw runtime_error("[conscons] option " + a + " needs a value"); return argv[++i]; };
        if (a == "-r") rep = need();
        else if (a == "-o") opt.out = need();
        else if (a == "--name") opt.name = need();
        else if (a == "--insertion-min-p") opt.insertion_min_p = stod(need());
        else if (a == "--phred") {
            opt.thresholds.clear();
            stringstream ss(need()); string t;
            while (getline(ss, t, ',')) opt.thresholds.push_back(stod(t));
        } else throw runtime_error("[conscons] unknown option " + a);
    }
    if (rep.empty()) throw runtime_error("[conscons] no replicate file: use -r");
    ajvar_::ConsConsSummary S; string err;
    if (!ajvar_::run_conscons(rep, opt, S, err)) { cerr << "[conscons] error: " << err << endl; return 1; }
    cerr << "[conscons] " << S.replicates << " replicates, " << S.covered_columns << "/" << S.ncols << " columns covered\n";
    for (size_t t = 0; t < opt.thresholds.size(); ++t)
        cerr << "[conscons]   PHRED>=" << opt.thresholds[t] << ": " << S.called_bases[t] << " bases called, " << S.masked_bases[t] << " masked -> " << S.fasta_paths[t] << "\n";
    return 0;
}
