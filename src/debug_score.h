#pragma once
// Verification harness for the TrailMix sampler likelihood (ajvar MCMC mode and `vgan trailmix`).
//
//   AJVAR_DEBUG_SCORE_STATES=<file>   states to score after each precompute (lines below)
//   AJVAR_DEBUG_SCORE_OUT=<prefix>    output prefix (default: the run's output prefix)
//
// State file lines ('#' = comment):
//   gen <seed> <n>                    n pseudo-random states (fixed generator, see dbg_gen_states)
//   state <k> <node> <bp> <theta> ... explicit state, k sources (node = spidir node index; bp/theta accept hex floats)
//   trace <file.mcmc.gz> <stride>     every stride-th row of a chain trace (Node_<i>, proportion_<i>, branch_position_derived_<i>)
// Output <prefix>.scores (one block per state, all doubles as %a):
//   S <i> <k> {<node> <bp> <theta>}x k <total logL>
//   R <i> <per-read value of the sampler (the term added to logL)>...
// This header is shared verbatim by the reference copy and the optimized tree; only the evaluator behind
// MCMC::debug_state_loglik differs (reference: a verbatim copy of the chain's likelihood block).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <string>
#include <vector>
#include <set>
#include <random>
#include <fstream>
#include <sstream>
#include <algorithm>
#include "gzstream.h"

struct DbgState {
    std::vector<int> node;
    std::vector<double> bp, theta;
};

static inline double dbg_u01(std::mt19937_64 &g) { return (double) (g() >> 11) * (1.0 / 9007199254740992.0); }

// Deterministic pseudo-random states: nodes inside the pruned search space (70 %), just outside it (20 %: parents/children of
// pruned nodes that are not pruned themselves, and the root), anywhere in the tree (10 %); branch positions incl. the edge
// values 0, 1, 0.9999999, 0.999999, 1e-9, 1e-4; every other state is a "chain move" of the previous one (one source changed).
static std::vector<DbgState> dbg_gen_states(Trailmix_struct &d, uint64_t seed, size_t n, size_t kmax) {
    std::vector<int> inside, outside;
    std::set<int> in_set;
    for (const auto &nm : d.in_pruned_set) {
        auto it = d.path_node_map.find(nm);
        if (it != d.path_node_map.end()) in_set.insert((int) it->second);
    }
    inside.assign(in_set.begin(), in_set.end());
    std::set<int> out_set;
    for (int id : inside) {
        spidir::Node *p = d.tree->nodes[id];
        if (p->parent && !in_set.count(p->parent->name)) out_set.insert(p->parent->name);
        for (int c = 0; c < p->nchildren; ++c)
            if (p->children[c] && !in_set.count(p->children[c]->name)) out_set.insert(p->children[c]->name);
    }
    if (d.tree->root) out_set.insert(d.tree->root->name);
    outside.assign(out_set.begin(), out_set.end());
    const int nnodes = d.tree->nodes.size();
    std::mt19937_64 g(seed);
    auto pick_node = [&]() -> int {
        const uint64_t r = g() % 10;
        if (r < 7 && !inside.empty()) return inside[g() % inside.size()];
        if (r < 9 && !outside.empty()) return outside[g() % outside.size()];
        return (int) (g() % (uint64_t) nnodes);
    };
    auto pick_bp = [&]() -> double {
        switch (g() % 12) {
            case 0: return 0.0;
            case 1: return 1.0;
            case 2: return 0.9999999;
            case 3: return 0.999999;
            case 4: return 1e-9;
            case 5: return 0.0001;
            default: return dbg_u01(g);
        }
    };
    std::vector<DbgState> out;
    for (size_t i = 0; i < n; ++i) {
        DbgState s;
        const bool move = !out.empty() && (g() % 2 == 0);
        if (move) {
            s = out.back();
            const size_t y = g() % s.node.size();
            if (g() % 3 == 0) s.node[y] = pick_node();
            s.bp[y] = (g() % 4 == 0) ? pick_bp() : std::min(1.0, std::max(0.0, s.bp[y] + 0.1 * (dbg_u01(g) - 0.5)));
        } else {
            const size_t k = (kmax >= 2 && g() % 3 != 0) ? 2 : 1;
            for (size_t y = 0; y < k; ++y) { s.node.push_back(pick_node()); s.bp.push_back(pick_bp()); }
        }
        const size_t k = s.node.size();
        s.theta.assign(k, 1.0);
        if (k == 2) { const double u = 0.001 + 0.998 * dbg_u01(g); s.theta[0] = u; s.theta[1] = 1.0 - u; }
        out.push_back(s);
    }
    return out;
}

static std::vector<DbgState> dbg_load_states(const std::string &file, Trailmix_struct &d, size_t kmax) {
    std::vector<DbgState> all;
    std::ifstream in(file);
    if (!in) throw std::runtime_error("AJVAR_DEBUG_SCORE_STATES: cannot open " + file);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        std::string kw;
        ss >> kw;
        if (kw == "gen") {
            unsigned long long seed = 0, n = 0;
            ss >> seed >> n;
            auto v = dbg_gen_states(d, seed, n, kmax);
            all.insert(all.end(), v.begin(), v.end());
        } else if (kw == "state") {
            size_t k = 0;
            ss >> k;
            DbgState s;
            for (size_t y = 0; y < k; ++y) {
                std::string a, b, c;
                ss >> a >> b >> c;
                s.node.push_back(std::stoi(a));
                s.bp.push_back(std::strtod(b.c_str(), nullptr));
                s.theta.push_back(std::strtod(c.c_str(), nullptr));
            }
            if (k >= 1 && k <= kmax) all.push_back(s);
        } else if (kw == "trace") {
            std::string tf;
            size_t stride = 1;
            ss >> tf >> stride;
            if (stride == 0) stride = 1;
            igzstream f;
            f.open(tf.c_str(), std::ios::in);
            if (!f.good()) throw std::runtime_error("AJVAR_DEBUG_SCORE_STATES: cannot open trace " + tf);
            std::string row;
            std::getline(f, row);
            size_t r = 0;
            while (std::getline(f, row)) {
                if (r++ % stride) continue;
                std::vector<std::string> tok;
                size_t s0 = 0;
                for (;;) { size_t e = row.find('\t', s0); tok.push_back(row.substr(s0, e == std::string::npos ? std::string::npos : e - s0)); if (e == std::string::npos) break; s0 = e + 1; }
                const size_t k = tok.size() / 5;
                if (k < 1 || k > kmax) continue;
                DbgState s;
                for (size_t y = 0; y < k; ++y) {
                    s.node.push_back(std::stoi(tok[5 * y + 1]));
                    s.theta.push_back(std::strtod(tok[5 * y + 3].c_str(), nullptr));
                    s.bp.push_back(std::strtod(tok[5 * y + 4].c_str(), nullptr));
                }
                all.push_back(s);
            }
        }
    }
    // drop states this run cannot evaluate (more sources than the run's is_ancient vector)
    std::vector<DbgState> ok;
    for (auto &s : all) if (s.node.size() >= 1 && s.node.size() <= kmax) ok.push_back(s);
    return ok;
}

static MCMCiteration dbg_state_to_iteration(Trailmix_struct &d, const DbgState &s) {
    MCMCiteration it;
    it.n_components = s.node.size();
    for (size_t y = 0; y < s.node.size(); ++y) {
        PosTree p;
        p.pos = d.tree->nodes[s.node[y]];
        p.pos_branch = s.bp[y];
        p.theta = s.theta[y];
        p.branch_place_anc = 0.5;
        p.branch_place_der = 0.5;
        it.positions_tree.push_back(p);
        it.proportions.push_back(s.theta[y]);
        it.max_branch_lens.push_back(p.pos->dist);
    }
    it.logLike = 0.0;
    return it;
}

// Scores every state with the sampler's own likelihood (MCMC::debug_state_loglik) and writes <prefix>.scores.
// extra(i, state, out) may append further lines for state i (ajvar: source_loglik).
template <class Extra>
static void dbg_score_states(std::shared_ptr<Trailmix_struct> &dta, RunTreeProportionParams &params, const std::string &prefix, Extra extra) {
    const char *sf = std::getenv("AJVAR_DEBUG_SCORE_STATES");
    if (!sf) return;
    Trailmix_struct &d = *dta;
    const size_t kmax = std::min<size_t>(2, d.is_ancient_vec.size());
    std::vector<DbgState> states = dbg_load_states(sf, d, kmax);
    FILE *out = std::fopen((prefix + ".scores").c_str(), "w");
    if (!out) throw std::runtime_error("AJVAR_DEBUG_SCORE_OUT: cannot write " + prefix + ".scores");
    MCMC mc;
    std::vector<double> per_read;
    for (size_t i = 0; i < states.size(); ++i) {
        const DbgState &s = states[i];
        MCMCiteration it = dbg_state_to_iteration(d, s);
        const double total = mc.debug_state_loglik(params, it, dta, per_read);
        std::fprintf(out, "S %zu %zu", i, s.node.size());
        for (size_t y = 0; y < s.node.size(); ++y) std::fprintf(out, " %d %a %a", s.node[y], s.bp[y], s.theta[y]);
        std::fprintf(out, " %a\nR %zu", total, i);
        for (double v : per_read) std::fprintf(out, " %a", v);
        std::fprintf(out, "\n");
        extra(i, s, out);
    }
    std::fclose(out);
    std::cerr << "[debug-score] " << states.size() << " states scored -> " << prefix << ".scores" << std::endl;
}
