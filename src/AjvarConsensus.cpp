#include "AjvarConsensus.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <gzstream.h>
#include "vg/vg.pb.h"
#include "vg/io/basic_stream.hpp"
#include "vg/io/stream.hpp"

namespace ajvar_ {

static int bidx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}
static const char ALLELE_CHAR[6] = {'A', 'C', 'G', 'T', '-', 'N'};
static char comp_char(char c) {
    switch (c) {
        case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A';
        case 'a': return 't'; case 'c': return 'g'; case 'g': return 'c'; case 't': return 'a';
        default: return c;
    }
}
static std::string revcomp(const std::string &s) {
    std::string r(s.rbegin(), s.rend());
    for (auto &c : r) c = comp_char(c);
    return r;
}

std::vector<double> contaminant_prior_from_sequence(const std::string &seq, double eps) {
    std::vector<double> p(seq.size() * 5, eps / 4.0);
    for (size_t x = 0; x < seq.size(); ++x) {
        const int b = bidx(seq[x]);
        const int a = b >= 0 ? b : 4;
        p[x * 5 + a] = 1.0 - eps;
    }
    return p;
}
std::vector<double> flat_prior(int ncols) { return std::vector<double>((size_t) ncols * 5, 0.2); }

// ------------------------------------------------------------------------------------------------ read-level endogenous probability
static double len_lp(const ReplicateModel &m, bool endo, double len);
static double lognormal_logpdf(double x, double mu, double sd) {
    x = std::max(1.0, x);
    const double z = (std::log(x) - mu) / sd;
    return -0.5 * z * z - std::log(x * sd * 2.5066282746310002);
}
static double len_lp(const ReplicateModel &m, bool endo, double len) {
    const auto &t = endo ? m.len_lp_e : m.len_lp_c;
    if (!t.empty()) return t[std::min<size_t>(t.size() - 1, (size_t) std::max(0.0, len))];
    return endo ? lognormal_logpdf(len, m.len_mu_e, m.len_sd_e) : lognormal_logpdf(len, m.len_mu_c, m.len_sd_c);
}

struct Profiles {
    std::vector<double> e5, e3, m5, m3;       // endogenous / modern deamination by distance from each end
    bool single = false;
    double b5 = 0, b3 = 0;                    // non-damage substitution baselines
    double get(const std::vector<double> &v, int d) const { return d >= 0 && d < (int) v.size() ? v[d] : 0.0; }
};

static Profiles make_profiles(const ReplicateModel &m, double pi_e, int draw) {
    Profiles P;
    const DamageData &dd = *m.damage;
    const Profile endo = endogenous_profile(dd, pi_e, m.kappa, draw);
    const Profile modern = scaled_profile(endo, m.kappa);
    P.e5 = endo.five; P.e3 = endo.three; P.m5 = modern.five; P.m3 = modern.three;
    P.single = dd.library == "single";
    P.b5 = dd.ct5.base;
    P.b3 = dd.three().base;
    return P;
}

// Per-event log-likelihood ratio of a damage-informative template position: it depends only on the distance and the outcome, so it is
// tabulated (the same expression, evaluated once per distance; distances beyond the table are evaluated directly).
namespace {
struct EventTab {
    static const int N = 64;
    double v[N][2];
    const std::vector<double> *pe, *pm; double b;
    double eval(int d, int hit) const {
        const double de = d >= 0 && d < (int) pe->size() ? (*pe)[d] : 0.0, dc = d >= 0 && d < (int) pm->size() ? (*pm)[d] : 0.0;
        if (hit) return std::log((b + (1 - b) * de) / (b + (1 - b) * dc));
        return std::log((1 - de) / (1 - dc));
    }
    EventTab(const std::vector<double> &e, const std::vector<double> &m, double base) : pe(&e), pm(&m), b(base) {
        for (int d = 0; d < N; ++d) { v[d][0] = eval(d, 0); v[d][1] = eval(d, 1); }
    }
    double operator()(const std::array<uint16_t, 2> &ev) const { return ev[0] < N ? v[ev[0]][ev[1] ? 1 : 0] : eval(ev[0], ev[1]); }
};
}
static void read_llr(const ReplicateModel &m, const Profiles &P, std::vector<double> &llr) {
    const auto &reads = m.pileup->reads;
    llr.assign(reads.size(), 0.0);
    const EventTab T5(P.e5, P.m5, P.b5), T3(P.e3, P.m3, P.b3);
    for (size_t j = 0; j < reads.size(); ++j) {
        const ReadInfo &r = reads[j];
        double s = 0;
        for (const auto &ev : r.ev5c) s += T5(ev);                           // 5' C -> T
        if (P.single) { for (const auto &ev : r.ev3c) s += T3(ev); }         // 3' C -> T (single-stranded libraries)
        else { for (const auto &ev : r.ev3g) s += T3(ev); }                  // 3' G -> A (double-stranded libraries)
        llr[j] = s;
    }
}

std::vector<float> read_endogenous_prob(const ReplicateModel &m, double pi_e, int draw) {
    const Profiles P = make_profiles(m, pi_e, draw);
    std::vector<double> llr;
    read_llr(m, P, llr);
    const double prior = std::log(pi_e / (1.0 - pi_e));
    std::vector<float> w(llr.size());
    std::vector<double> lt;                                                   // length term per read length (the same value for every read of a length)
    std::vector<char> have;
    for (size_t j = 0; j < llr.size(); ++j) {
        double l = prior + llr[j];
        if (m.use_length) {
            const uint16_t L = m.pileup->reads[j].length;
            if (L >= lt.size()) { lt.resize((size_t) L + 1); have.resize((size_t) L + 1, 0); }
            if (!have[L]) { const double len = L; lt[L] = len_lp(m, true, len) - len_lp(m, false, len); have[L] = 1; }
            l += lt[L];
        }
        double p = 1.0 / (1.0 + std::exp(-std::max(-40.0, std::min(40.0, l))));
        w[j] = (float) std::min(1.0 - 1e-4, std::max(1e-4, p));
    }
    return w;
}

bool fit_length_models(ReplicateModel &m, double pi_e, int damage_draw) {
    const Profiles P = make_profiles(m, pi_e, damage_draw);
    std::vector<double> llr;
    read_llr(m, P, llr);
    const size_t n = llr.size();
    if (n < 40) return false;
    double mue = m.len_mu_e, sde = m.len_sd_e, muc = m.len_mu_c, sdc = m.len_sd_c;
    const double prior = std::log(pi_e / (1.0 - pi_e));
    std::vector<double> lx(n);
    for (size_t j = 0; j < n; ++j) lx[j] = std::log(std::max(1.0, (double) m.pileup->reads[j].length));
    for (int it = 0; it < 60; ++it) {
        double se = 0, sc = 0, me = 0, mc = 0, ve = 0, vc = 0;
        std::vector<double> w(n);
        for (size_t j = 0; j < n; ++j) {
            const double l = prior + llr[j] + lognormal_logpdf(m.pileup->reads[j].length, mue, sde) - lognormal_logpdf(m.pileup->reads[j].length, muc, sdc);
            w[j] = 1.0 / (1.0 + std::exp(-std::max(-40.0, std::min(40.0, l))));
            se += w[j]; sc += 1 - w[j];
            me += w[j] * lx[j]; mc += (1 - w[j]) * lx[j];
        }
        if (se < 8 || sc < 8) return false;
        me /= se; mc /= sc;
        for (size_t j = 0; j < n; ++j) { ve += w[j] * (lx[j] - me) * (lx[j] - me); vc += (1 - w[j]) * (lx[j] - mc) * (lx[j] - mc); }
        const double nsde = std::max(0.12, std::sqrt(ve / se)), nsdc = std::max(0.12, std::sqrt(vc / sc));
        const double delta = std::fabs(me - mue) + std::fabs(mc - muc);
        mue = me; muc = mc; sde = nsde; sdc = nsdc;
        if (delta < 1e-5) break;
    }
    // the sources must separate, with the endogenous (ancient) fragments the shorter ones
    if (!(muc - mue > 0.12)) return false;
    m.len_mu_e = mue; m.len_sd_e = sde; m.len_mu_c = muc; m.len_sd_c = sdc;
    return true;
}

// ------------------------------------------------------------------------------------------------ site model
namespace {
struct ErrTab {
    double e[94];
    ErrTab() { for (int q = 0; q < 94; ++q) e[q] = std::pow(10.0, -std::max(2, q) / 10.0); }
};
const ErrTab ERR;
// Alignment artifacts make indel observations far less reliable than base qualities suggest: a read showing a gap (or
// not) is wrong about the genome with probability EPS_GAP / EPS_INS, and true indels are rare a priori.
const double EPS_GAP = 1e-2;
const double EPS_INS = 5e-3;
const double PRIOR_GAP = 1e-4;          // endogenous genome lacks a column that most haplotypes have
const double PRIOR_INS = 1e-4;          // endogenous genome carries an insertion at a junction
const int MIN_END_DIST = 5;             // gap observations this close to a read end are ignored
}
// mismapping probability per mapping quality: std::max(floor, pow(10, -mapq / 10)), exactly the per-observation expression
struct MismapTab {
    double v[256];
    explicit MismapTab(double floor) { for (int q = 0; q < 256; ++q) v[q] = std::max(floor, std::pow(10.0, -(double) q / 10.0)); }
};
// the per-type tables reproduce the per-observation values only if the observation index is present and the damage profiles fit the key's distance range
static bool have_types(const Pileup &PU) {
    return !PU.ooff.empty() && PU.ooff.size() == PU.cols.size() + 1 && PU.otype.size() == PU.ooff.back();
}
static bool profiles_fit(const std::vector<double> &d5v, const std::vector<double> &d3v) {
    return d5v.size() <= (size_t) OBS_DCLAMP && d3v.size() <= (size_t) OBS_DCLAMP;
}

struct SiteProfiles {
    const std::vector<double> *e5, *e3, *m5, *m3;
    bool single;
};

// P(observed read base | forward-oriented true allele a), for a source with the given deamination profiles. b5 / b3 are the interior
// (non-terminal) C>T / G>A (or C>T) rates of the source: deamination is not confined to the read ends and sequencing errors are not uniform, so a
// source whose reads show a C>T mismatch in the middle must not be punished with the nominal base-quality error (1e-6).
static inline void emission(const Obs &o, const std::vector<double> &d5v, const std::vector<double> &d3v, bool single, double b5, double b3, double mm, double out[5]) {
    for (int a = 0; a < 5; ++a) {
        double p;
        if (a == 4) {
            p = (o.base == 4) ? 1.0 - EPS_GAP : EPS_GAP / 4.0;
        } else if (o.base == 4) {
            p = EPS_GAP;
        } else {
            const int t = o.rev ? 3 - a : a;                                  // template base in read orientation
            const double e = ERR.e[std::min<int>(o.qual, 93)];
            const int r = o.base;
            double delta = 0; int dmg_to = -1;
            if (t == 1) {                                                     // C -> T
                const double d5 = b5 + (1.0 - b5) * (o.d5 < d5v.size() ? d5v[o.d5] : 0.0);
                const double d3 = single ? b3 + (1.0 - b3) * (o.d3 < d3v.size() ? d3v[o.d3] : 0.0) : 0.0;
                delta = std::max(d5, d3); dmg_to = 3;
            } else if (t == 2 && !single) {                                   // G -> A at the 3' end
                delta = b3 + (1.0 - b3) * (o.d3 < d3v.size() ? d3v[o.d3] : 0.0); dmg_to = 0;
            }
            if (delta <= 0) p = (r == t) ? 1.0 - e : e / 3.0;
            else p = (1.0 - delta) * ((r == t) ? 1.0 - e : e / 3.0) + delta * ((r == dmg_to) ? 1.0 - e : e / 3.0);
        }
        out[a] = (1.0 - mm) * p + mm * 0.25;
    }
}

// emission() of every observation type for one source: out[t * 5 + a] (the value of every observation of type t)
static void type_emissions(const Pileup &PU, const std::vector<double> &d5v, const std::vector<double> &d3v, bool single, double b5, double b3, const MismapTab &MM,
                           std::vector<double> &out, int threads) {
    const size_t nt = PU.tkey.size();
    out.resize(nt * 5);
    #pragma omp parallel for schedule(static) num_threads(std::max(1, threads))
    for (long t = 0; t < (long) nt; ++t) {
        const Obs o = obs_of_key(PU.tkey[t]);
        emission(o, d5v, d3v, single, b5, b3, MM.v[o.mapq], &out[(size_t) t * 5]);
    }
}

// Columns where two sequences differ (both A/C/G/T) and that are not in a dense run of differences: true divergence between two mtDNAs is a few
// percent, so a window of 21 columns with more than 6 differences is a misaligned or hypervariable stretch of the multiple-sequence alignment,
// where reads of one genome can look like perfect matches to the other (observed at the end of the alignment, columns > 16370).
void damage_read_loglik(const ReplicateModel &m, double pi_anc, int damage_draw, std::vector<double> &lanc, std::vector<double> &lmod) {
    const Profiles P = make_profiles(m, pi_anc, damage_draw);
    const auto &reads = m.pileup->reads;
    lanc.assign(reads.size(), 0.0); lmod.assign(reads.size(), 0.0);
    const double kb = m.kappa;
    auto prob = [](const std::vector<double> &prof, double base, int d) {          // P(read shows the substitution) at distance d
        const double dv = d >= 0 && d < (int) prof.size() ? prof[d] : 0.0;
        return std::min(0.999, std::max(1e-6, base + (1.0 - base) * dv));
    };
    // log P(outcome) per distance and outcome for each source (the same expressions as per event, tabulated; distances beyond the table directly)
    const int N = 64;
    struct Tab { double a[N][2], m[N][2]; };
    auto lg = [&](const std::vector<double> &prof, double base, int d, int hit) { const double q = prob(prof, base, d); return hit ? std::log(q) : std::log(1.0 - q); };
    auto make = [&](Tab &T, const std::vector<double> &pa, double ba, const std::vector<double> &pm, double bm) {
        for (int d = 0; d < N; ++d) for (int h = 0; h < 2; ++h) { T.a[d][h] = lg(pa, ba, d, h); T.m[d][h] = lg(pm, bm, d, h); }
    };
    Tab T5, T3;
    make(T5, P.e5, P.b5, P.m5, P.b5 * kb);
    make(T3, P.e3, P.b3, P.m3, P.b3 * kb);
    auto add = [&](const std::vector<std::array<uint16_t, 2>> &ev, const Tab &T, const std::vector<double> &pa, double ba, const std::vector<double> &pm, double bm, double &sa, double &sm) {
        for (const auto &e : ev) {
            const int h = e[1] ? 1 : 0;
            if (e[0] < N) { sa += T.a[e[0]][h]; sm += T.m[e[0]][h]; }
            else { sa += lg(pa, ba, e[0], h); sm += lg(pm, bm, e[0], h); }
        }
    };
    for (size_t j = 0; j < reads.size(); ++j) {
        const ReadInfo &r = reads[j];
        double sa = 0, sm = 0;
        add(r.ev5c, T5, P.e5, P.b5, P.m5, P.b5 * kb, sa, sm);                                 // 5' C -> T
        add(P.single ? r.ev3c : r.ev3g, T3, P.e3, P.b3, P.m3, P.b3 * kb, sa, sm);             // 3' G -> A (double-stranded) or C -> T (single-stranded)
        lanc[j] = sa; lmod[j] = sm;
    }
}

std::vector<char> diagnostic_columns(const std::string &a, const std::string &b) {
    const int n = (int) std::min(a.size(), b.size());
    auto ok = [](char c) { return c == 'A' || c == 'C' || c == 'G' || c == 'T'; };
    std::vector<int> pre(n + 1, 0);
    for (int x = 0; x < n; ++x) pre[x + 1] = pre[x] + ((ok(a[x]) && ok(b[x]) && a[x] != b[x]) ? 1 : 0);
    // Indels are where the multiple-sequence-alignment frame is unreliable (poly-C tracts, AC repeats, length polymorphisms shift the register of
    // reads relative to the genomes): a column within 12 of a column where either sequence has no base (N / gap, i.e. the haplotype lacks the column or
    // carries an alternative chain there) is not used.
    std::vector<int> nonbase(n + 1, 0);
    for (int x = 0; x < n; ++x) nonbase[x + 1] = nonbase[x] + ((ok(a[x]) && ok(b[x])) ? 0 : 1);
    std::vector<char> d(n, 0);
    // The ends of the linearised alignment (the circular molecule is cut there; reads that span the cut are placed inconsistently, and the last
    // ~200 columns hold the hypervariable end of the control region) are not used either.
    const int head = 40, tail = 220;
    for (int x = head; x < n - tail; ++x)
        if (ok(a[x]) && ok(b[x]) && a[x] != b[x] && pre[std::min(n, x + 11)] - pre[std::max(0, x - 10)] <= 6 && nonbase[std::min(n, x + 13)] - nonbase[std::max(0, x - 12)] == 0) d[x] = 1;
    return d;
}

// Per-read log-likelihoods at the columns where two haplotype sequences differ. Reads with no observation there are NaN (uninformative).
// e_is_endogenous: the first haplotype is the ancient (deaminated) source and the second the modern one, or the other way round.
void diagnostic_read_loglik(const ReplicateModel &m, double pi_e, int damage_draw, const std::string &e_seq, const std::string &c_seq, bool e_is_endogenous,
                            std::vector<double> &le, std::vector<double> &lc) {
    const Profiles P = make_profiles(m, pi_e, damage_draw);
    const Pileup &PU = *m.pileup;
    le.assign(PU.reads.size(), 0.0); lc.assign(PU.reads.size(), 0.0);
    auto idx = [](char ch) { switch (ch) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return -1; } };
    const double kb = m.kappa;
    const int ncols = PU.frame.ncols;
    const std::vector<char> diag = diagnostic_columns(e_seq, c_seq);
    const MismapTab MM(m.mismap_floor);
    for (int x = 0; x < ncols; ++x) {
        if (!diag[x]) continue;
        const int ae = idx(e_seq[x]), ac = idx(c_seq[x]);
        for (const Obs &o : PU.cols[x]) {
            if (o.base == 4) continue;
            const double mm = MM.v[o.mapq];
            double pa[5], pm[5];
            emission(o, P.e5, P.e3, P.single, P.b5, P.b3, mm, pa);                 // ancient source
            emission(o, P.m5, P.m3, P.single, P.b5 * kb, P.b3 * kb, mm, pm);       // modern source
            const double ve = std::log(e_is_endogenous ? pa[ae] : pm[ae]);
            const double vc = std::log(e_is_endogenous ? pm[ac] : pa[ac]);
            le[o.read] += ve; lc[o.read] += vc;
        }
    }
}

void diagnostic_read_loglik_both(const ReplicateModel &m, double pi_e, int damage_draw, const std::string &e_seq, const std::string &c_seq,
                                 std::vector<double> &le1, std::vector<double> &lc1, std::vector<double> &le2, std::vector<double> &lc2) {
    const Profiles P = make_profiles(m, pi_e, damage_draw);
    const Pileup &PU = *m.pileup;
    le1.assign(PU.reads.size(), 0.0); lc1.assign(PU.reads.size(), 0.0); le2.assign(PU.reads.size(), 0.0); lc2.assign(PU.reads.size(), 0.0);
    auto idx = [](char ch) { switch (ch) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return -1; } };
    const double kb = m.kappa;
    const int ncols = PU.frame.ncols;
    const std::vector<char> diag = diagnostic_columns(e_seq, c_seq);
    const MismapTab MM(m.mismap_floor);
    for (int x = 0; x < ncols; ++x) {
        if (!diag[x]) continue;
        const int ae = idx(e_seq[x]), ac = idx(c_seq[x]);
        for (const Obs &o : PU.cols[x]) {
            if (o.base == 4) continue;
            const double mm = MM.v[o.mapq];
            double pa[5], pm[5];
            emission(o, P.e5, P.e3, P.single, P.b5, P.b3, mm, pa);
            emission(o, P.m5, P.m3, P.single, P.b5 * kb, P.b3 * kb, mm, pm);
            le1[o.read] += std::log(pa[ae]); lc1[o.read] += std::log(pm[ac]);      // e ancient, c modern
            le2[o.read] += std::log(pm[ae]); lc2[o.read] += std::log(pa[ac]);      // e modern, c ancient
        }
    }
}

DiagLogTable diagnostic_log_table(const ReplicateModel &m, double pi_e, int damage_draw, int threads) {
    DiagLogTable T;
    T.pi_e = pi_e; T.draw = damage_draw;
    const Pileup &PU = *m.pileup;
    const Profiles P = make_profiles(m, pi_e, damage_draw);
    if (!have_types(PU) || !profiles_fit(P.e5, P.e3) || !profiles_fit(P.m5, P.m3)) return T;
    const size_t nt = PU.tkey.size();
    T.la.assign(nt * 4, NAN); T.lm.assign(nt * 4, NAN);
    const MismapTab MM(m.mismap_floor);
    const double kb = m.kappa;
    #pragma omp parallel for schedule(static) num_threads(std::max(1, threads))
    for (long t = 0; t < (long) nt; ++t) {
        const Obs o = obs_of_key(PU.tkey[t]);
        if (o.base == 4) continue;
        const double mm = MM.v[o.mapq];
        double pa[5], pm[5];
        emission(o, P.e5, P.e3, P.single, P.b5, P.b3, mm, pa);
        emission(o, P.m5, P.m3, P.single, P.b5 * kb, P.b3 * kb, mm, pm);
        for (int a = 0; a < 4; ++a) { T.la[(size_t) t * 4 + a] = std::log(pa[a]); T.lm[(size_t) t * 4 + a] = std::log(pm[a]); }
    }
    T.ok = true;
    return T;
}

void diagnostic_read_loglik(const ReplicateModel &m, const DiagLogTable &T, const std::string &e_seq, const std::string &c_seq, bool e_is_endogenous,
                            std::vector<double> &le, std::vector<double> &lc) {
    if (!T.ok) { diagnostic_read_loglik(m, T.pi_e, T.draw, e_seq, c_seq, e_is_endogenous, le, lc); return; }
    const Pileup &PU = *m.pileup;
    le.assign(PU.reads.size(), 0.0); lc.assign(PU.reads.size(), 0.0);
    auto idx = [](char ch) { switch (ch) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return -1; } };
    const int ncols = PU.frame.ncols;
    const std::vector<char> diag = diagnostic_columns(e_seq, c_seq);
    const std::vector<double> &TE = e_is_endogenous ? T.la : T.lm, &TC = e_is_endogenous ? T.lm : T.la;
    for (int x = 0; x < ncols; ++x) {
        if (!diag[x]) continue;
        const int ae = idx(e_seq[x]), ac = idx(c_seq[x]);
        size_t k = PU.ooff[x];
        for (const Obs &o : PU.cols[x]) {
            const size_t t = PU.otype[k++];
            if (o.base == 4) continue;
            le[o.read] += TE[t * 4 + ae]; lc[o.read] += TC[t * 4 + ac];
        }
    }
}

void diagnostic_read_loglik_add(const ReplicateModel &m, const DiagLogTable &T, const std::string &e_seq, const std::string &c_seq, bool e_is_endogenous,
                                std::vector<double> &le, std::vector<double> &lc, std::vector<char> &mark, std::vector<uint32_t> &touched) {
    const Pileup &PU = *m.pileup;
    auto idx = [](char ch) { switch (ch) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return -1; } };
    const int ncols = PU.frame.ncols;
    const std::vector<char> diag = diagnostic_columns(e_seq, c_seq);
    const MismapTab MM(m.mismap_floor);
    const Profiles P = T.ok ? Profiles() : make_profiles(m, T.pi_e, T.draw);
    const double kb = m.kappa;
    for (int x = 0; x < ncols; ++x) {
        if (!diag[x]) continue;
        const int ae = idx(e_seq[x]), ac = idx(c_seq[x]);
        size_t k = T.ok ? PU.ooff[x] : 0;
        for (const Obs &o : PU.cols[x]) {
            const size_t t = T.ok ? PU.otype[k++] : 0;
            if (o.base == 4) continue;
            double ve, vc;
            if (T.ok) { ve = (e_is_endogenous ? T.la : T.lm)[t * 4 + ae]; vc = (e_is_endogenous ? T.lm : T.la)[t * 4 + ac]; }
            else {
                const double mm = MM.v[o.mapq];
                double pa[5], pm[5];
                emission(o, P.e5, P.e3, P.single, P.b5, P.b3, mm, pa);
                emission(o, P.m5, P.m3, P.single, P.b5 * kb, P.b3 * kb, mm, pm);
                ve = std::log(e_is_endogenous ? pa[ae] : pm[ae]);
                vc = std::log(e_is_endogenous ? pm[ac] : pa[ac]);
            }
            if (!mark[o.read]) { mark[o.read] = 1; touched.push_back(o.read); }
            le[o.read] += ve; lc[o.read] += vc;
        }
    }
}

// ------------------------------------------------------------------------------------------------ whole-pile likelihoods (k = 1 / k = 2 report)
int full_allele(char c) {
    const int b = bidx(c);
    if (b >= 0) return b;
    return c == '-' ? 4 : 5;                                                   // '-': the genome lacks the column; N / other: unknown base
}

// log emission of one observation for the six k-model alleles: A, C, G, T, gap, unknown base (log of the mean of the four base emissions)
static inline void kmodel_allele_logs(const double e[5], double out[K_ALLELES]) {
    for (int a = 0; a < 5; ++a) out[a] = std::log(e[a]);
    out[5] = std::log(0.25 * (e[0] + e[1] + e[2] + e[3]));
}

std::vector<char> full_mask(const ColumnFrame &frame, const std::vector<int> &nonacgt_count, size_t n_seq, double min_frac) {
    const int n = frame.ncols;
    // same ends and the same +-12 column distance to an unreliable column as diagnostic_columns, but defined by the database alone (columns where
    // >= min_frac of the tree's sequences are not A/C/G/T, and alignment-only columns of the frame), so that the mask is identical for every genome hypothesis
    std::vector<int> pre(n + 1, 0);
    for (int x = 0; x < n; ++x) {
        const bool gappy = x < (int) frame.col_gappy.size() && frame.col_gappy[x];
        const bool indel = x < (int) nonacgt_count.size() && n_seq > 0 && (double) nonacgt_count[x] >= min_frac * (double) n_seq;
        pre[x + 1] = pre[x] + ((gappy || indel) ? 1 : 0);
    }
    std::vector<char> mk(n, 0);
    const int head = 40, tail = 220, pad = 12;
    for (int x = head; x < n - tail; ++x)
        if (pre[std::min(n, x + pad + 1)] - pre[std::max(0, x - pad)] == 0) mk[x] = 1;
    return mk;
}

// damage profile and interior baselines of one source, exactly as diagnostic_read_loglik / call_replicate use them
struct SourceProfile { const std::vector<double> *d5, *d3; double b5, b3; };
static SourceProfile source_profile(const Profiles &P, bool ancient, double kappa) {
    if (ancient) return SourceProfile{&P.e5, &P.e3, P.b5, P.b3};
    return SourceProfile{&P.m5, &P.m3, P.b5 * kappa, P.b3 * kappa};
}

// per-observation log emission of allele a (0..5): the same expressions as kmodel_allele_logs(e)[a], without the other logarithms
static inline double allele_log(const double e[5], int a) {
    return a < 5 ? std::log(e[a]) : std::log(0.25 * (e[0] + e[1] + e[2] + e[3]));
}
// sum of the per-observation values per read, serially in column order (deterministic); NaN for reads without a masked-in observation
static void sum_per_read(const Pileup &PU, const std::vector<char> &mask, const std::vector<size_t> &off, const std::vector<double> &val, std::vector<double> &ll) {
    const int ncols = PU.frame.ncols;
    ll.assign(PU.reads.size(), 0.0);
    std::vector<char> seen(PU.reads.size(), 0);
    for (int x = 0; x < ncols; ++x) {
        if (!mask[x]) continue;
        size_t k = off[x];
        for (const Obs &o : PU.cols[x]) { ll[o.read] += val[k++]; seen[o.read] = 1; }
    }
    for (size_t j = 0; j < ll.size(); ++j) if (!seen[j]) ll[j] = NAN;
}

// Per observation type, the log emissions (allele_log) of the (type, allele) pairs flagged in need[t * K_ALLELES + a]; out[t * K_ALLELES + a].
static void type_allele_logs(const Pileup &PU, const SourceProfile &S, bool single, const MismapTab &MM, const std::vector<uint8_t> &need, std::vector<double> &out, int threads) {
    const size_t nt = PU.tkey.size();
    out.resize(nt * K_ALLELES);
    #pragma omp parallel for schedule(dynamic, 1024) num_threads(std::max(1, threads))
    for (long t = 0; t < (long) nt; ++t) {
        const uint8_t *nd = &need[(size_t) t * K_ALLELES];
        bool any = false;
        for (int a = 0; a < K_ALLELES; ++a) any = any || nd[a];
        if (!any) continue;
        const Obs o = obs_of_key(PU.tkey[t]);
        double e[5];
        emission(o, *S.d5, *S.d3, single, S.b5, S.b3, MM.v[o.mapq], e);
        for (int a = 0; a < K_ALLELES; ++a) if (nd[a]) out[(size_t) t * K_ALLELES + a] = allele_log(e, a);
    }
}
// Use the per-type tables when they reproduce the per-observation values and there are enough observations to pay for them (either way the values are identical).
static bool use_type_tables(const Pileup &PU, const Profiles &P, size_t n_obs) {
    return have_types(PU) && profiles_fit(P.e5, P.e3) && profiles_fit(P.m5, P.m3) && n_obs >= PU.tkey.size() / 4;
}

void full_read_loglik(const ReplicateModel &m, double pi_anc, int damage_draw, const std::string &seq, bool ancient, const std::vector<char> &mask,
                      std::vector<double> &ll, int threads) {
    const Profiles P = make_profiles(m, pi_anc, damage_draw);
    const SourceProfile S = source_profile(P, ancient, m.kappa);
    const Pileup &PU = *m.pileup;
    const int ncols = PU.frame.ncols;
    // one slot per masked-in observation: computed in parallel over columns, then summed per read serially in column order (deterministic)
    std::vector<size_t> off(ncols + 1, 0);
    for (int x = 0; x < ncols; ++x) off[x + 1] = off[x] + (mask[x] ? PU.cols[x].size() : 0);
    std::vector<double> val(off[ncols]);
    const MismapTab MM(m.mismap_floor);
    if (use_type_tables(PU, P, off[ncols])) {
        std::vector<uint8_t> need(PU.tkey.size() * K_ALLELES, 0);
        for (int x = 0; x < ncols; ++x) {
            if (!mask[x]) continue;
            const int a = full_allele(seq[x]);
            for (size_t k = PU.ooff[x]; k < PU.ooff[x + 1]; ++k) need[(size_t) PU.otype[k] * K_ALLELES + a] = 1;
        }
        std::vector<double> tab;
        type_allele_logs(PU, S, P.single, MM, need, tab, threads);
        #pragma omp parallel for schedule(dynamic, 64) num_threads(std::max(1, threads))
        for (long x = 0; x < (long) ncols; ++x) {
            if (!mask[x]) continue;
            const int a = full_allele(seq[x]);
            size_t k = off[x];
            for (size_t q = PU.ooff[x]; q < PU.ooff[x + 1]; ++q) val[k++] = tab[(size_t) PU.otype[q] * K_ALLELES + a];
        }
    } else {
        #pragma omp parallel for schedule(dynamic, 64) num_threads(std::max(1, threads))
        for (long x = 0; x < (long) ncols; ++x) {
            if (!mask[x]) continue;
            const int a = full_allele(seq[x]);
            size_t k = off[x];
            for (const Obs &o : PU.cols[x]) {
                double e[5];
                emission(o, *S.d5, *S.d3, P.single, S.b5, S.b3, MM.v[o.mapq], e);
                val[k++] = allele_log(e, a);
            }
        }
    }
    sum_per_read(PU, mask, off, val, ll);
}

void full_read_loglik_both(const ReplicateModel &m, double pi_anc, int damage_draw, const std::string &seq, const std::vector<char> &mask,
                           std::vector<double> &ll_anc, std::vector<double> &ll_mod, int threads) {
    const Profiles P = make_profiles(m, pi_anc, damage_draw);
    const SourceProfile SA = source_profile(P, true, m.kappa), SM = source_profile(P, false, m.kappa);
    const Pileup &PU = *m.pileup;
    const int ncols = PU.frame.ncols;
    std::vector<size_t> off(ncols + 1, 0);
    for (int x = 0; x < ncols; ++x) off[x + 1] = off[x] + (mask[x] ? PU.cols[x].size() : 0);
    std::vector<double> va(off[ncols]), vm(off[ncols]);
    const MismapTab MM(m.mismap_floor);
    if (use_type_tables(PU, P, off[ncols])) {
        std::vector<uint8_t> need(PU.tkey.size() * K_ALLELES, 0);
        for (int x = 0; x < ncols; ++x) {
            if (!mask[x]) continue;
            const int a = full_allele(seq[x]);
            for (size_t k = PU.ooff[x]; k < PU.ooff[x + 1]; ++k) need[(size_t) PU.otype[k] * K_ALLELES + a] = 1;
        }
        std::vector<double> ta, tm;
        type_allele_logs(PU, SA, P.single, MM, need, ta, threads);
        type_allele_logs(PU, SM, P.single, MM, need, tm, threads);
        #pragma omp parallel for schedule(dynamic, 64) num_threads(std::max(1, threads))
        for (long x = 0; x < (long) ncols; ++x) {
            if (!mask[x]) continue;
            const int a = full_allele(seq[x]);
            size_t k = off[x];
            for (size_t q = PU.ooff[x]; q < PU.ooff[x + 1]; ++q) { const size_t i = (size_t) PU.otype[q] * K_ALLELES + a; va[k] = ta[i]; vm[k] = tm[i]; ++k; }
        }
    } else {
        #pragma omp parallel for schedule(dynamic, 64) num_threads(std::max(1, threads))
        for (long x = 0; x < (long) ncols; ++x) {
            if (!mask[x]) continue;
            const int a = full_allele(seq[x]);
            size_t k = off[x];
            for (const Obs &o : PU.cols[x]) {
                const double mm = MM.v[o.mapq];
                double e[5];
                emission(o, *SA.d5, *SA.d3, P.single, SA.b5, SA.b3, mm, e);
                va[k] = allele_log(e, a);
                emission(o, *SM.d5, *SM.d3, P.single, SM.b5, SM.b3, mm, e);
                vm[k] = allele_log(e, a);
                ++k;
            }
        }
    }
    // the two per-read sums are independent: one thread each (each is serial in column order, so the result does not depend on the thread count)
    if (threads >= 2) {
        #pragma omp parallel sections num_threads(2)
        {
            #pragma omp section
            sum_per_read(PU, mask, off, va, ll_anc);
            #pragma omp section
            sum_per_read(PU, mask, off, vm, ll_mod);
        }
    } else { sum_per_read(PU, mask, off, va, ll_anc); sum_per_read(PU, mask, off, vm, ll_mod); }
}

// Reduced key of (observation, allele a) for the log emission of a: the fields emission() reads for that allele (see emission): the gap allele only
// whether the read shows a gap and the mapping quality; a base allele against a read gap only the mapping quality; a template base that cannot be
// deaminated (A, T, and G in single-stranded libraries) match / mismatch, base quality, mapping quality; C (C>T) also whether the read shows T and the
// distance from the 5' end (and from the 3' end in single-stranded libraries); G in double-stranded libraries (G>A) whether the read shows A and the
// distance from the 3' end. The unknown base (a = 5, mean of the four base emissions) uses the full observation key.
static uint64_t kmodel_obs_key(const Obs &o, int a, bool single) {
    const uint64_t q = o.qual, mq = o.mapq, d5 = (uint64_t) std::min<int>(o.d5, OBS_DCLAMP), d3 = (uint64_t) std::min<int>(o.d3, OBS_DCLAMP);
    if (a == 5) return (5ull << 60) | (uint64_t) obs_key(o);
    if (a == 4) return (0ull << 60) | ((uint64_t) (o.base == 4) << 8) | mq;
    if (o.base == 4) return (1ull << 60) | mq;
    const int t = o.rev ? 3 - a : a, r = o.base;
    const uint64_t match = (uint64_t) (r == t);
    if (t == 1) return (3ull << 60) | (match << 50) | ((uint64_t) (r == 3) << 51) | (q << 32) | (mq << 24) | (d5 << 12) | (single ? d3 : 0);
    if (t == 2 && !single) return (4ull << 60) | (match << 50) | ((uint64_t) (r == 0) << 51) | (q << 32) | (mq << 24) | d3;
    return (2ull << 60) | (match << 50) | (q << 32) | (mq << 24);
}
static void build_kallele_cache(const Pileup &PU, const std::string &seq, const std::vector<char> &mask, bool single, KAlleleCache &K) {
    K = KAlleleCache();
    K.seq = seq; K.mask = mask; K.single = single;
    std::unordered_map<uint64_t, uint32_t> id;
    const size_t nr = PU.reads.size();
    K.rofs.assign(nr + 1, 0);
    for (int x = 0; x < PU.frame.ncols; ++x) if (mask[x]) for (const Obs &o : PU.cols[x]) ++K.rofs[o.read + 1];
    for (size_t j = 0; j < nr; ++j) K.rofs[j + 1] += K.rofs[j];
    K.rk.resize(K.rofs[nr]);
    std::vector<size_t> fill(K.rofs.begin(), K.rofs.end() - 1);
    for (int x = 0; x < PU.frame.ncols; ++x) {                                // columns in order: each read's entries end up in column order
        if (!mask[x]) continue;
        const int a = full_allele(seq[x]);
        for (const Obs &o : PU.cols[x]) {
            const uint64_t key = kmodel_obs_key(o, a, single);
            auto it = id.find(key);
            if (it == id.end()) { it = id.emplace(key, (uint32_t) K.rep.size()).first; K.rep.push_back(o); K.rep_allele.push_back((uint8_t) a); }
            K.rk[fill[o.read]++] = it->second;
        }
    }
    K.built = true;
}

void full_read_loglik_both(const ReplicateModel &m, double pi_anc, int damage_draw, const std::string &seq, const std::vector<char> &mask,
                           std::vector<double> &ll_anc, std::vector<double> &ll_mod, int threads, KAlleleCache *cache) {
    const Profiles P = make_profiles(m, pi_anc, damage_draw);
    if (!cache || !profiles_fit(P.e5, P.e3) || !profiles_fit(P.m5, P.m3)) { full_read_loglik_both(m, pi_anc, damage_draw, seq, mask, ll_anc, ll_mod, threads); return; }
    const Pileup &PU = *m.pileup;
    if (!cache->built || cache->single != P.single || cache->seq != seq || cache->mask != mask) build_kallele_cache(PU, seq, mask, P.single, *cache);
    const SourceProfile SA = source_profile(P, true, m.kappa), SM = source_profile(P, false, m.kappa);
    const int ncols = PU.frame.ncols;
    std::vector<size_t> off(ncols + 1, 0);
    for (int x = 0; x < ncols; ++x) off[x + 1] = off[x] + (mask[x] ? PU.cols[x].size() : 0);
    const MismapTab MM(m.mismap_floor);
    const size_t nk = cache->rep.size();
    std::vector<double> ta(nk), tm(nk);
    #pragma omp parallel for schedule(dynamic, 256) num_threads(std::max(1, threads))
    for (long i = 0; i < (long) nk; ++i) {
        const Obs &o = cache->rep[i];
        const int a = cache->rep_allele[i];
        const double mm = MM.v[o.mapq];
        double e[5];
        emission(o, *SA.d5, *SA.d3, P.single, SA.b5, SA.b3, mm, e);
        ta[i] = allele_log(e, a);
        emission(o, *SM.d5, *SM.d3, P.single, SM.b5, SM.b3, mm, e);
        tm[i] = allele_log(e, a);
    }
    // per read: 0 + its terms in column order (exactly sum_per_read's per-read sequence of additions), the reads in parallel; NaN without a masked-in observation
    const size_t nr = PU.reads.size();
    ll_anc.assign(nr, 0.0); ll_mod.assign(nr, 0.0);
    const uint32_t *rk = cache->rk.data();
    const size_t *ro = cache->rofs.data();
    #pragma omp parallel for schedule(static, 1024) num_threads(std::max(1, threads))
    for (long j = 0; j < (long) nr; ++j) {
        if (ro[j] == ro[j + 1]) { ll_anc[j] = NAN; ll_mod[j] = NAN; continue; }
        double sa = 0.0, sm = 0.0;
        for (size_t i = ro[j]; i < ro[j + 1]; ++i) { sa += ta[rk[i]]; sm += tm[rk[i]]; }
        ll_anc[j] = sa; ll_mod[j] = sm;
    }
}

// all six log emissions of every type that occurs at a masked-in column (empty if the tables are not used)
static bool all_allele_table(const ReplicateModel &m, const Profiles &P, const SourceProfile &S, const std::vector<char> &mask, std::vector<double> &tab, int threads) {
    const Pileup &PU = *m.pileup;
    const int ncols = PU.frame.ncols;
    size_t nobs = 0;
    for (int x = 0; x < ncols; ++x) if (mask[x]) nobs += PU.cols[x].size();
    if (!use_type_tables(PU, P, nobs)) return false;
    std::vector<uint8_t> need(PU.tkey.size() * K_ALLELES, 0);
    for (int x = 0; x < ncols; ++x) {
        if (!mask[x]) continue;
        for (size_t k = PU.ooff[x]; k < PU.ooff[x + 1]; ++k) std::fill_n(&need[(size_t) PU.otype[k] * K_ALLELES], K_ALLELES, (uint8_t) 1);
    }
    type_allele_logs(PU, S, P.single, MismapTab(m.mismap_floor), need, tab, threads);
    return true;
}

std::vector<double> column_allele_loglik(const ReplicateModel &m, double pi_anc, int damage_draw, bool ancient, const std::vector<char> &mask, int threads) {
    const Profiles P = make_profiles(m, pi_anc, damage_draw);
    const SourceProfile S = source_profile(P, ancient, m.kappa);
    const Pileup &PU = *m.pileup;
    const int ncols = PU.frame.ncols;
    std::vector<double> out((size_t) ncols * K_ALLELES, 0.0);
    const MismapTab MM(m.mismap_floor);
    std::vector<double> tab;
    const bool tb = all_allele_table(m, P, S, mask, tab, threads);
    #pragma omp parallel for schedule(dynamic, 64) num_threads(std::max(1, threads))
    for (long x = 0; x < (long) ncols; ++x) {
        if (!mask[x]) continue;
        double s[K_ALLELES] = {0, 0, 0, 0, 0, 0};
        size_t q = tb ? PU.ooff[x] : 0;
        for (const Obs &o : PU.cols[x]) {
            double l[K_ALLELES];
            const double *lp = l;
            if (tb) lp = &tab[(size_t) PU.otype[q++] * K_ALLELES];
            else {
                double e[5];
                emission(o, *S.d5, *S.d3, P.single, S.b5, S.b3, MM.v[o.mapq], e);
                kmodel_allele_logs(e, l);
            }
            for (int a = 0; a < K_ALLELES; ++a) s[a] += lp[a];
        }
        for (int a = 0; a < K_ALLELES; ++a) out[(size_t) x * K_ALLELES + a] = s[a];
    }
    return out;
}

ObsAlleleTable observation_allele_loglik(const ReplicateModel &m, double pi_anc, int damage_draw, bool ancient, const std::vector<char> &mask, int threads) {
    const Profiles P = make_profiles(m, pi_anc, damage_draw);
    const SourceProfile S = source_profile(P, ancient, m.kappa);
    const Pileup &PU = *m.pileup;
    const int ncols = PU.frame.ncols;
    ObsAlleleTable T;
    T.off.assign(ncols + 1, 0);
    for (int x = 0; x < ncols; ++x) T.off[x + 1] = T.off[x] + (mask[x] ? PU.cols[x].size() : 0);
    T.v.assign(T.off[ncols] * K_ALLELES, 0.0);
    const MismapTab MM(m.mismap_floor);
    std::vector<double> tab;
    const bool tb = all_allele_table(m, P, S, mask, tab, threads);
    #pragma omp parallel for schedule(dynamic, 64) num_threads(std::max(1, threads))
    for (long x = 0; x < (long) ncols; ++x) {
        if (!mask[x]) continue;
        size_t k = T.off[x];
        if (tb) {
            for (size_t q = PU.ooff[x]; q < PU.ooff[x + 1]; ++q, ++k) std::copy_n(&tab[(size_t) PU.otype[q] * K_ALLELES], K_ALLELES, &T.v[k * K_ALLELES]);
        } else {
            for (const Obs &o : PU.cols[x]) {
                double e[5];
                emission(o, *S.d5, *S.d3, P.single, S.b5, S.b3, MM.v[o.mapq], e);
                kmodel_allele_logs(e, &T.v[k * K_ALLELES]);
                ++k;
            }
        }
    }
    return T;
}

std::string kmodel_majority_sequence(const Pileup &PU, const std::string &fallback, int min_depth, double min_frac) {
    std::string out = fallback;
    for (int x = 0; x < PU.frame.ncols && x < (int) out.size(); ++x) {
        if (out[x] == '-') continue;                                          // never replace a gap allele (a true deletion of the genome)
        int cnt[4] = {0, 0, 0, 0}, depth = 0;
        for (const Obs &o : PU.cols[x]) { ++depth; if (o.base < 4) ++cnt[o.rev ? 3 - o.base : o.base]; }
        if (depth < min_depth) continue;
        int b = 0; for (int a = 1; a < 4; ++a) if (cnt[a] > cnt[b]) b = a;
        if (cnt[b] >= min_frac * depth) out[x] = "ACGT"[b];
    }
    return out;
}

// Consensus of the pile itself: the most common forward-strand base per column where it is clear (>= min_frac of >= min_depth reads),
// the fallback sequence's base elsewhere.
std::string majority_sequence(const Pileup &PU, const std::string &fallback, int min_depth, double min_frac) {
    std::string out = fallback;
    for (int x = 0; x < PU.frame.ncols; ++x) {
        int cnt[4] = {0, 0, 0, 0}, depth = 0;
        for (const Obs &o : PU.cols[x]) { if (o.base == 4) continue; ++cnt[o.rev ? 3 - o.base : o.base]; ++depth; }
        if (depth < min_depth) continue;
        int b = 0; for (int a = 1; a < 4; ++a) if (cnt[a] > cnt[b]) b = a;
        if (cnt[b] >= min_frac * depth) out[x] = "ACGT"[b];
    }
    return out;
}

ReplicateCall call_replicate(const ReplicateModel &m, double pi_e, int damage_draw, std::mt19937_64 &rng, const ReplicatePrep *prep) {
    (void) rng;
    const Pileup &PU = *m.pileup;
    const int ncols = PU.frame.ncols;
    ReplicateCall R;
    R.cols.assign(ncols, ColumnCall{});
    R.ins.assign(ncols, {});
    R.contamination = 1.0 - pi_e;

    const Profiles P = make_profiles(m, pi_e, damage_draw);
    const std::vector<float> w = read_endogenous_prob(m, pi_e, damage_draw);
    {
        double s = 0; for (float v : w) s += v;
        R.mean_w = w.empty() ? 0.0 : s / w.size();
    }
    // emissions of every observation type under both sources (the per-observation values, evaluated once per type)
    const MismapTab MM(m.mismap_floor);
    const bool tb = have_types(PU) && profiles_fit(P.e5, P.e3) && profiles_fit(P.m5, P.m3);
    std::vector<double> EE, EC;
    if (tb) {
        type_emissions(PU, P.e5, P.e3, P.single, P.b5, P.b3, MM, EE, 1);
        type_emissions(PU, P.m5, P.m3, P.single, P.b5 * m.kappa, P.b3 * m.kappa, MM, EC, 1);
    }

    for (int x = 0; x < ncols; ++x) {
        const auto &obs = PU.cols[x];
        ColumnCall &cc = R.cols[x];
        cc.cov = (uint16_t) std::min<size_t>(obs.size(), 65535);
        if (obs.empty()) continue;

        // priors: endogenous allele (gap-aware), contaminant allele (haplotype prior)
        double pe[5], pcprior[5];
        const double pgap = PU.frame.col_gappy[x] ? 0.9 : PRIOR_GAP;
        for (int a = 0; a < 4; ++a) pe[a] = (1.0 - pgap) / 4.0;
        pe[4] = pgap;
        if (!m.endo_prior_seq.empty() && m.endo_prior_odds != 1.0) {            // mild preference for the placed endogenous haplotype's base
            const char pc = m.endo_prior_seq[x];
            const int pa = pc == 'A' ? 0 : pc == 'C' ? 1 : pc == 'G' ? 2 : pc == 'T' ? 3 : -1;
            if (pa >= 0) {
                double z = 0;
                pe[pa] *= m.endo_prior_odds;
                for (int a = 0; a < 4; ++a) z += pe[a];
                for (int a = 0; a < 4; ++a) pe[a] *= (1.0 - pgap) / z;
            }
        }
        for (int a = 0; a < 5; ++a) pcprior[a] = m.cont_prior[(size_t) x * 5 + a];

        double L[5][5];
        for (int be = 0; be < 5; ++be) for (int bc = 0; bc < 5; ++bc) L[be][bc] = pe[be] * pcprior[bc];

        int count = 0;
        double supp[5] = {0, 0, 0, 0, 0};                       // read support per forward allele (tie-breaker only)
        size_t q = tb ? PU.ooff[x] : 0;
        for (const Obs &o : obs) {
            const size_t ty = tb ? PU.otype[q++] : 0;
            if (o.base == 4 && std::min<int>(o.d5, o.d3) < MIN_END_DIST) continue;   // gaps next to a read end are unreliable
            supp[o.base == 4 ? 4 : (o.rev ? 3 - o.base : o.base)] += 1.0;
            double eb[5], cb[5];
            const double *ee = eb, *ec = cb;
            if (tb) { ee = &EE[ty * 5]; ec = &EC[ty * 5]; }
            else {
                const double mm = MM.v[o.mapq];
                emission(o, P.e5, P.e3, P.single, P.b5, P.b3, mm, eb);
                emission(o, P.m5, P.m3, P.single, P.b5 * m.kappa, P.b3 * m.kappa, mm, cb);
            }
            const double wj = w[o.read], wc = 1.0 - wj;
            // factor matrix F[be][bc] = w_j P_endo(obs | b_e) + (1 - w_j) P_cont(obs | b_c) (the same sums as before), then one flat elementwise
            // product (vectorizable; every element gets exactly the same operations)
            double cw[5], aw[5], F[25];
            for (int bc = 0; bc < 5; ++bc) cw[bc] = wc * ec[bc];
            for (int be = 0; be < 5; ++be) aw[be] = wj * ee[be];
            for (int be = 0; be < 5; ++be) for (int bc = 0; bc < 5; ++bc) F[be * 5 + bc] = aw[be] + cw[bc];
            double *Lf = &L[0][0];
            for (int i = 0; i < 25; ++i) Lf[i] *= F[i];
            if (++count % 8 == 0) {
                double mx = 0; for (int i = 0; i < 25; ++i) mx = std::max(mx, Lf[i]);
                if (mx > 0) for (int i = 0; i < 25; ++i) Lf[i] /= mx;
            }
        }
        double marg[5] = {0, 0, 0, 0, 0}, tot = 0;
        for (int be = 0; be < 5; ++be) { for (int bc = 0; bc < 5; ++bc) marg[be] += L[be][bc]; tot += marg[be]; }
        if (!(tot > 0)) continue;
        for (int a = 0; a < 5; ++a) marg[a] /= tot;
        int b1 = 0; for (int a = 1; a < 5; ++a) if (marg[a] > marg[b1]) b1 = a;
        // a flat posterior (almost no information) must not resolve to an arbitrary allele: take the best-supported one
        for (int a = 0; a < 5; ++a) if (a != b1 && marg[b1] - marg[a] < 1e-3 && supp[a] > supp[b1]) b1 = a;
        int b2 = -1; for (int a = 0; a < 5; ++a) if (a != b1 && (b2 < 0 || marg[a] > marg[b2])) b2 = a;
        double others = 0; for (int a = 0; a < 5; ++a) if (a != b1) others += marg[a];
        cc.best = (uint8_t) b1;
        cc.second = (uint8_t) b2;
        cc.err = (float) others;
        cc.p_second = (float) marg[b2];
    }

    // insertions: hypotheses are the distinct inserted strings seen after the column plus "no insertion" (replicate-independent parts in prep)
    const double eps = EPS_INS;
    (void) eps;
    for (const InsColumn &ic : prep->ins) {
        const int nh = (int) ic.H.size();
        std::vector<double> prior(nh, PRIOR_INS / std::max(1, nh - 1));
        prior[0] = 1.0 - PRIOR_INS;
        double L[InsColumn::MAXH * InsColumn::MAXH];
        for (int ae = 0; ae < nh; ++ae) for (int ac = 0; ac < nh; ++ac) L[ae * nh + ac] = prior[ae] * prior[ac];
        int cnt = 0;
        for (size_t i = 0; i < ic.read.size(); ++i) {
            const double wj = (double) w[ic.read[i]];
            const double *po = &ic.po[i * nh];                               // P(observation | allele h), as pobs(h)
            for (int ae = 0; ae < nh; ++ae) {
                const double pe_ = wj * po[ae];
                for (int ac = 0; ac < nh; ++ac) L[ae * nh + ac] *= pe_ + (1.0 - wj) * po[ac];
            }
            if (++cnt % 8 == 0) {
                double mx = 0; for (int k = 0; k < nh * nh; ++k) mx = std::max(mx, L[k]);
                if (mx > 0) for (int k = 0; k < nh * nh; ++k) L[k] /= mx;
            }
        }
        std::vector<double> marg(nh, 0.0); double tot = 0;
        for (int ae = 0; ae < nh; ++ae) { for (int ac = 0; ac < nh; ++ac) marg[ae] += L[ae * nh + ac]; tot += marg[ae]; }
        if (!(tot > 0)) continue;
        int top = 1; for (int h = 2; h < nh; ++h) if (marg[h] > marg[top]) top = h;
        const double p = marg[top] / tot;
        if (p >= 1e-3) R.ins[ic.x].push_back(InsertionCall{ic.H[top], (float) p});
    }
    return R;
}

ReplicateCall call_replicate(const ReplicateModel &m, double pi_e, int damage_draw, std::mt19937_64 &rng) {
    const ReplicatePrep prep = prepare_replicates(m);
    return call_replicate(m, pi_e, damage_draw, rng, &prep);
}

ReplicatePrep prepare_replicates(const ReplicateModel &m) {
    ReplicatePrep P;
    const Pileup &PU = *m.pileup;
    const int ncols = PU.frame.ncols;
    const MismapTab MM(m.mismap_floor);
    const double eps = EPS_INS;
    for (int x = 0; x + 1 < ncols; ++x) {
        const auto &ins = PU.ins[x];
        if (ins.empty()) continue;
        std::map<std::string, int> freq;
        for (const auto &i : ins) ++freq[i.seq];
        std::vector<std::pair<int, std::string>> cand;
        for (auto &kv : freq) cand.push_back({kv.second, kv.first});
        std::sort(cand.begin(), cand.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
        if (cand.size() > 5) cand.resize(5);
        InsColumn ic;
        ic.x = x;
        ic.H = {""};
        for (auto &c : cand) ic.H.push_back(c.second);
        const int nh = (int) ic.H.size();
        // observations: reads showing an insertion, plus reads spanning the junction x|x+1 without one
        std::vector<int> allele; std::vector<double> mmv;
        std::unordered_set<uint32_t> with_ins;
        for (const auto &i : ins) {
            with_ins.insert(i.read);
            int ai = 0;
            for (int h = 1; h < nh; ++h) if (ic.H[h] == i.seq) ai = h;
            ic.read.push_back(i.read); allele.push_back(ai); mmv.push_back(MM.v[i.mapq]);
        }
        {
            const auto &A = PU.cols[x], &B = PU.cols[x + 1];
            size_t ia = 0, ib = 0;
            while (ia < A.size() && ib < B.size()) {
                if (A[ia].read < B[ib].read) ++ia;
                else if (A[ia].read > B[ib].read) ++ib;
                else {
                    if (!with_ins.count(A[ia].read) && A[ia].base != 4 && B[ib].base != 4) { ic.read.push_back(A[ia].read); allele.push_back(0); mmv.push_back(MM.v[A[ia].mapq]); }
                    ++ia; ++ib;
                }
            }
        }
        ic.po.resize(ic.read.size() * nh);
        for (size_t i = 0; i < ic.read.size(); ++i) {
            const double mm = mmv[i];
            for (int a = 0; a < nh; ++a) ic.po[i * nh + a] = (1.0 - mm) * (allele[i] == a ? 1.0 - eps : eps / std::max(1, nh - 1)) + mm / nh;
        }
        P.ins.push_back(std::move(ic));
    }
    return P;
}

// ------------------------------------------------------------------------------------------------ replicate file
static char phred_char(double perr, double cap = 93.0) {
    const double q = perr <= 0 ? cap : std::min(cap, -10.0 * std::log10(std::max(perr, 1e-30)));
    return (char) (33 + (int) std::floor(q + 0.5));
}

void write_replicates(const std::string &path, const ColumnFrame &frame, const std::vector<ReplicateCall> &reps) {
    ogzstream f;
    f.open(path.c_str(), std::ios::out);
    if (!f.good()) throw std::runtime_error("[ajvar] cannot write " + path);
    f << "#ajvar_replicates\tv1\tncols=" << frame.ncols << "\treps=" << reps.size() << "\treference=" << frame.reference_name << "\n";
    // alignment-only columns (most haplotypes lack them) are listed once so a consumer can treat them correctly
    f << "#gappy\t";
    for (int x = 0; x < frame.ncols; ++x) f << (frame.col_gappy[x] ? '1' : '0');
    f << "\n#refseq\t" << frame.reference_seq << "\n";
    for (size_t i = 0; i < reps.size(); ++i) {
        const ReplicateCall &r = reps[i];
        f << ">rep" << i << "\tcontamination=" << std::setprecision(6) << r.contamination << "\tmean_w=" << r.mean_w << "\n";
        std::string best(frame.ncols, 'N'), bq(frame.ncols, '!'), sec(frame.ncols, 'N'), sq(frame.ncols, '!'), cov;
        for (int x = 0; x < frame.ncols; ++x) {
            const ColumnCall &c = r.cols[x];
            best[x] = ALLELE_CHAR[std::min<int>(c.best, 5)];
            bq[x] = phred_char(c.err);
            sec[x] = ALLELE_CHAR[std::min<int>(c.second, 5)];
            sq[x] = phred_char(1.0 - c.p_second);          // high character = second allele improbable
        }
        f << best << "\n" << bq << "\n" << sec << "\n" << sq << "\n";
        bool first = true;
        for (int x = 0; x < frame.ncols; ++x)
            for (const auto &ic : r.ins[x]) { if (!first) f << ';'; first = false; f << x << ':' << ic.seq << ':' << std::setprecision(5) << ic.p; }
        if (first) f << '.';
        f << "\n";
    }
}

} // namespace ajvar_
