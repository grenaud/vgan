#include "AjvarDamage.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include "vg/vg.pb.h"
#include "vg/io/basic_stream.hpp"
#include "vg/io/stream.hpp"

namespace ajvar_ {

static int base_index(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

// ------------------------------------------------------------------------------------------------ counting
EndCounts count_end_substitutions(const std::string &gam_file, const bdsg::HashGraph &graph, int L, unsigned min_mapq, unsigned min_len) {
    EndCounts ec;
    ec.L = L;
    ec.end5.assign(L, SubCounts{});
    ec.end3.assign(L, SubCounts{});

    std::ifstream in(gam_file, std::ios::binary);
    if (!in) throw std::runtime_error("[ajvar] cannot open GAM " + gam_file);

    std::function<void(vg::Alignment &)> visit = [&](vg::Alignment &a) {
        if (a.identity() == 0 || a.path().mapping_size() == 0) return;
        if ((unsigned) a.mapping_quality() < min_mapq) return;
        const std::string &seq = a.sequence();
        const long len = (long) seq.size();
        if (len < (long) min_len) return;
        ++ec.n_reads;

        long ri = 0;   // index into the read (sequencing orientation)
        for (const auto &m : a.path().mapping()) {
            const auto &pos = m.position();
            const std::string nodeseq = graph.get_sequence(graph.get_handle(pos.node_id(), pos.is_reverse()));
            long off = pos.offset();
            for (const auto &e : m.edit()) {
                const long fl = e.from_length(), tl = e.to_length();
                if (fl == tl) {                                   // match or substitution block (aligned columns)
                    for (long j = 0; j < fl; ++j) {
                        const long node_i = off + j, read_i = ri + j;
                        if (node_i < 0 || node_i >= (long) nodeseq.size() || read_i < 0 || read_i >= len) continue;
                        const int g = base_index(nodeseq[node_i]);
                        const char rc = e.sequence().empty() ? seq[read_i] : (j < (long) e.sequence().size() ? e.sequence()[j] : seq[read_i]);
                        const int r = base_index(rc);
                        if (g < 0 || r < 0) continue;
                        const long d5 = read_i, d3 = len - 1 - read_i;
                        ++ec.n_bases;
                        if (d5 < L) ++ec.end5[d5][g][r];
                        if (d3 < L) ++ec.end3[d3][g][r];
                        if (d5 >= L && d3 >= L) ++ec.interior[g][r];
                    }
                }
                off += fl;
                ri += tl;
            }
        }
    };
    vg::io::for_each(in, visit);
    return ec;
}

// ------------------------------------------------------------------------------------------------ curve fitting
static double clampp(double p) { return std::min(1.0 - 1e-9, std::max(1e-9, p)); }
static const double CAP = 0.999;

struct Fit {
    double A1 = 0, t1 = 3.0, A2 = 0, t2 = 10.0, ll = -1e300;
};

// exp(-d / tau) for d = 0 .. L-1: the factor model_p multiplied the amplitude with (the same expression, evaluated once per tau instead of per call)
static std::vector<double> decay_table(double tau, size_t L) {
    std::vector<double> e(L);
    for (size_t d = 0; d < L; ++d) e[d] = std::exp(-(double) (int) d / tau);
    return e;
}

// binomial log-likelihood of the counts under p(d) = b + A1 exp(-d/t1) [+ A2 exp(-d/t2) if A2 > 0], with e1 / e2 = decay_table(t1 / t2)
static double binom_ll(const std::vector<double> &n, const std::vector<double> &k, double b, double A1, const std::vector<double> &e1, double A2, const std::vector<double> &e2) {
    double ll = 0;
    for (size_t d = 0; d < n.size(); ++d) {
        if (n[d] <= 0) continue;
        double p = b + A1 * e1[d];
        if (A2 > 0) p += A2 * e2[d];
        p = clampp(p);
        ll += k[d] * std::log(p) + (n[d] - k[d]) * std::log1p(-p);
    }
    return ll;
}

// golden-section maximisation of a concave function of one amplitude
template <typename F> static double golden(F f, double lo, double hi) {
    const double gr = 0.6180339887498949;
    double x1 = hi - gr * (hi - lo), x2 = lo + gr * (hi - lo);
    double f1 = f(x1), f2 = f(x2);
    for (int it = 0; it < 40; ++it) {
        if (f1 < f2) { lo = x1; x1 = x2; f1 = f2; x2 = lo + gr * (hi - lo); f2 = f(x2); }
        else { hi = x2; x2 = x1; f2 = f1; x1 = hi - gr * (hi - lo); f1 = f(x1); }
    }
    return 0.5 * (lo + hi);
}

static Fit fit_one(const std::vector<double> &n, const std::vector<double> &k, double b) {
    Fit best;
    const int NT = 40;
    const double lo = std::log(0.4), hi = std::log(60.0);
    const std::vector<double> none;
    for (int j = 0; j < NT; ++j) {
        Fit f; f.t1 = std::exp(lo + (hi - lo) * j / (NT - 1)); f.A2 = 0;
        const std::vector<double> e1 = decay_table(f.t1, n.size());
        const double ahi = std::min(CAP, 1.0 - b - 1e-6);
        f.A1 = golden([&](double a) { return binom_ll(n, k, b, a, e1, f.A2, none); }, 0.0, ahi);
        if (binom_ll(n, k, b, 0.0, e1, f.A2, none) >= binom_ll(n, k, b, f.A1, e1, f.A2, none)) f.A1 = 0.0;
        f.ll = binom_ll(n, k, b, f.A1, e1, f.A2, none);
        if (f.ll > best.ll) best = f;
    }
    return best;
}

static Fit fit_two(const std::vector<double> &n, const std::vector<double> &k, double b, const Fit &seed) {
    static const double T1[] = {0.5, 0.8, 1.2, 1.8, 2.7, 4.0};
    static const double T2[] = {6, 9, 13, 19, 28, 42, 60};
    Fit best = seed;
    const double room = std::min(CAP, 1.0 - b - 1e-6);
    std::vector<double> E2[7];
    for (int i = 0; i < 7; ++i) E2[i] = decay_table(T2[i], n.size());
    for (double t1 : T1) {
        const std::vector<double> e1 = decay_table(t1, n.size());
        for (int i2 = 0; i2 < 7; ++i2) {
            const double t2 = T2[i2];
            const std::vector<double> &e2 = E2[i2];
            Fit f; f.t1 = t1; f.t2 = t2; f.A1 = std::max(1e-3, 0.7 * seed.A1); f.A2 = std::max(1e-3, 0.3 * seed.A1);
            for (int sweep = 0; sweep < 6; ++sweep) {
                f.A1 = golden([&](double a) { return binom_ll(n, k, b, a, e1, f.A2, e2); }, 0.0, std::max(1e-6, room - f.A2));
                f.A2 = golden([&](double a) { return binom_ll(n, k, b, f.A1, e1, a, e2); }, 0.0, std::max(1e-6, room - f.A1));
            }
            f.ll = binom_ll(n, k, b, f.A1, e1, f.A2, e2);
            if (f.ll > best.ll) best = f;
        }
    }
    return best;
}

// choose between one and two components (two only when the likelihood gain justifies the two extra parameters)
static Fit fit_curve(const std::vector<double> &n, const std::vector<double> &k, double b) {
    double total = 0; for (double v : n) total += v;
    Fit one = fit_one(n, k, b);
    if (total <= 0 || one.A1 < 1e-4) { Fit z; z.A1 = 0; z.ll = one.ll; return z; }
    Fit two = fit_two(n, k, b, one);
    if (two.ll - one.ll > 3.0 && two.A2 > 1e-3 && two.A1 > 1e-3) return two;
    return one;
}

double EndCurve::excess(int d) const {
    double e = A1 * std::exp(-(double) d / tau1);
    if (two_component) e += A2 * std::exp(-(double) d / tau2);
    return e;
}

static void set_summary(EndCurve &c, const Fit &f) {
    c.A1 = f.A1; c.tau1 = f.t1; c.A2 = f.A2; c.tau2 = f.t2;
    c.two_component = f.A2 > 0;
    c.A = f.A1 + f.A2;
    c.tau = c.A > 0 ? (f.A1 * f.t1 + f.A2 * f.t2) / c.A : f.t1;
}

// counts, baseline and point fit of one curve
static EndCurve make_curve_point(const std::string &name, const EndCounts &ec, bool five, int from, int to) {
    EndCurve c;
    c.name = name;
    const auto &tab = five ? ec.end5 : ec.end3;
    c.n.assign(ec.L, 0.0); c.k.assign(ec.L, 0.0);
    for (int d = 0; d < ec.L; ++d) {
        double n = 0; for (int r = 0; r < 4; ++r) n += tab[d][from][r];
        c.n[d] = n; c.k[d] = (double) tab[d][from][to];
    }
    double in = 0; for (int r = 0; r < 4; ++r) in += ec.interior[from][r];
    c.base_n = in;
    c.base = in > 0 ? (double) ec.interior[from][to] / in : 0.0;
    const Fit point = fit_curve(c.n, c.k, c.base);
    set_summary(c, point);
    return c;
}
// parametric bootstrap around the fitted model (counts and the baseline are resampled): the random draws of every replicate, in the original order
struct BootDraw { std::vector<double> kk; double bb; };
static std::vector<BootDraw> draw_boot(const EndCurve &c, int L, std::mt19937_64 &rng, unsigned n_boot) {
    std::vector<BootDraw> out(n_boot);
    for (unsigned b = 0; b < n_boot; ++b) {
        std::vector<double> kk(L, 0.0);
        for (int d = 0; d < L; ++d) {
            if (c.n[d] <= 0) continue;
            const double p = clampp(c.base + c.excess(d));
            std::binomial_distribution<long long> bin((long long) c.n[d], p);
            kk[d] = (double) bin(rng);
        }
        double bb = c.base;
        if (c.base_n > 0) { std::binomial_distribution<long long> bi((long long) c.base_n, clampp(c.base)); bb = (double) bi(rng) / c.base_n; }
        out[b].kk = std::move(kk); out[b].bb = bb;
    }
    return out;
}
static void finish_curve(EndCurve &c, const std::vector<Fit> &fits) {
    c.draws.reserve(fits.size());
    std::vector<double> As, ts;
    for (const Fit &f : fits) {
        c.draws.push_back({f.A1, f.t1, f.A2, f.t2});
        As.push_back(f.A1 + f.A2);
        ts.push_back((f.A1 + f.A2) > 0 ? (f.A1 * f.t1 + f.A2 * f.t2) / (f.A1 + f.A2) : f.t1);
    }
    if (!As.empty()) {
        std::sort(As.begin(), As.end()); std::sort(ts.begin(), ts.end());
        auto q = [](const std::vector<double> &v, double fr) { return v[std::min(v.size() - 1, (size_t) std::floor(fr * v.size()))]; };
        c.A_lo = q(As, 0.025); c.A_hi = q(As, 0.975); c.tau_lo = q(ts, 0.025); c.tau_hi = q(ts, 0.975);
    } else { c.A_lo = c.A_hi = c.A; c.tau_lo = c.tau_hi = c.tau; }
}

DamageData estimate_damage(const EndCounts &ec, const std::string &library, unsigned n_boot, std::mt19937_64 &rng, int threads) {
    DamageData d;
    d.L = ec.L;
    d.n_reads = ec.n_reads;
    d.n_bases = ec.n_bases;
    const int C = 1, G = 2, A = 0, T = 3;
    // the three point fits (independent), then the bootstrap draws serially in the original order (5p C>T, 3p G>A, 3p C>T; the fits use no
    // random numbers), then all bootstrap fits in parallel (each a deterministic function of its draws)
    EndCurve cv[3];
    const char *names[3] = {"5p_CT", "3p_GA", "3p_CT"};
    const bool five[3] = {true, false, false};
    const int from[3] = {C, G, C}, to[3] = {T, A, T};
    #pragma omp parallel for schedule(static, 1) num_threads(std::max(1, std::min(3, threads)))
    for (int i = 0; i < 3; ++i) cv[i] = make_curve_point(names[i], ec, five[i], from[i], to[i]);
    std::vector<BootDraw> dr[3];
    for (int i = 0; i < 3; ++i) dr[i] = draw_boot(cv[i], ec.L, rng, n_boot);
    std::vector<Fit> fits[3];
    for (int i = 0; i < 3; ++i) fits[i].resize(n_boot);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, threads))
    for (long q = 0; q < 3L * (long) n_boot; ++q) {
        const int i = (int) (q / n_boot); const unsigned b = (unsigned) (q % n_boot);
        fits[i][b] = fit_curve(cv[i].n, dr[i][b].kk, dr[i][b].bb);
    }
    for (int i = 0; i < 3; ++i) finish_curve(cv[i], fits[i]);
    d.ct5 = cv[0]; d.ga3 = cv[1]; d.ct3 = cv[2];
    if (library == "auto") {
        d.library_auto = true;
        d.library = (d.ct3.A > d.ga3.A) ? "single" : "double";
    } else {
        d.library_auto = false;
        d.library = library;
    }
    const EndCurve &t3 = d.three();
    d.detected = (d.ct5.A > 0.01 && d.ct5.A_lo > 0.002) || (t3.A > 0.01 && t3.A_lo > 0.002);
    return d;
}

// ------------------------------------------------------------------------------------------------ profiles
static double curve_value(const EndCurve &c, int d, int draw) {
    if (draw < 0 || c.draws.empty()) return c.excess(d);
    const auto &dr = c.draws[(size_t) draw % c.draws.size()];
    double v = dr.A1 * std::exp(-(double) d / dr.tau1);
    if (dr.A2 > 0) v += dr.A2 * std::exp(-(double) d / dr.tau2);
    return v;
}

Profile overall_profile(const DamageData &dd, int draw) {
    Profile p;
    p.three_is_ga = dd.library != "single";
    p.five.resize(dd.L); p.three.resize(dd.L);
    for (int d = 0; d < dd.L; ++d) {
        p.five[d] = curve_value(dd.ct5, d, draw);
        p.three[d] = curve_value(dd.three(), d, draw);
    }
    p.base_five = dd.ct5.base; p.base_three = dd.three().base;
    return p;
}

Profile scaled_profile(const Profile &p, double factor) {
    Profile q = p;
    for (auto &v : q.five) v = std::min(0.95, std::max(0.0, v * factor));
    for (auto &v : q.three) v = std::min(0.95, std::max(0.0, v * factor));
    return q;
}

Profile endogenous_profile(const DamageData &dd, double pi_e, double kappa, int draw) {
    const double denom = std::max(1e-3, pi_e + (1.0 - pi_e) * kappa);
    return scaled_profile(overall_profile(dd, draw), 1.0 / denom);
}

void write_prof_files(const Profile &p, const std::string &path5p, const std::string &path3p, int rows) {
    const char *hdr = "A>C\tA>G\tA>T\tC>A\tC>G\tC>T\tG>A\tG>C\tG>T\tT>A\tT>C\tT>G\n";
    auto write = [&](const std::string &path, const std::vector<double> &v, int col, double base) {
        std::ofstream f(path);
        if (!f) throw std::runtime_error("[ajvar] cannot write " + path);
        f << hdr << std::setprecision(7);
        for (int r = 0; r < rows; ++r) {
            // the last row is the plateau that Damage replicates to the maximum fragment length: it holds the interior baseline only
            const double val = std::min(0.95, (r < rows - 1 && r < (int) v.size() ? v[r] : 0.0) + base);
            for (int c = 0; c < 12; ++c) { f << (c == col ? val : 0.0); f << (c == 11 ? '\n' : '\t'); }
        }
    };
    write(path5p, p.five, 5, p.base_five);                          // C>T
    write(path3p, p.three, p.three_is_ga ? 6 : 5, p.base_three);    // G>A (double-stranded) or C>T (single-stranded)
}

void write_damage_table(const DamageData &dd, const std::string &path) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("[ajvar] cannot write " + path);
    f << "# library=" << dd.library << (dd.library_auto ? " (auto)" : "") << " detected=" << (dd.detected ? "yes" : "no")
      << " reads=" << dd.n_reads << " aligned_bases=" << dd.n_bases << "\n";
    f << "# curve\tbaseline\tA_terminal\tA_lo95\tA_hi95\tmean_decay\tA1\ttau1\tA2\ttau2\n" << std::setprecision(5);
    for (const EndCurve *c : {&dd.ct5, &dd.ga3, &dd.ct3})
        f << "# " << c->name << '\t' << c->base << '\t' << c->A << '\t' << c->A_lo << '\t' << c->A_hi << '\t' << c->tau << '\t' << c->A1 << '\t' << c->tau1 << '\t' << c->A2 << '\t' << c->tau2 << '\n';
    f << "curve\tdistance\tn_ref\tn_sub\trate\tfitted\n";
    for (const EndCurve *c : {&dd.ct5, &dd.ga3, &dd.ct3})
        for (int d = 0; d < dd.L; ++d)
            f << c->name << '\t' << d << '\t' << (long long) c->n[d] << '\t' << (long long) c->k[d] << '\t' << c->raw_rate(d) << '\t' << (c->base + c->excess(d)) << '\n';
}

} // namespace ajvar_
