#!/usr/bin/env python3
"""Damage and insert-size plots of an ajvar run: all reads and the reads that belong to the most likely endogenous genome.

usage: plot_ajvar_profiles.py --prefix OUT [--out FIGURE_PREFIX] [--formats pdf,png] [--title TEXT] [--width-mm 183] [--max-distance 25]

Reads PREFIX_damage_by_group.tsv and PREFIX_fragment_lengths.tsv (written by `vgan ajvar`; each read is compared with the genome it belongs to, responsibility >= 0.5 =
endogenous) and PREFIX_damage.tsv (library type). Four panels:
  a  damage of all reads                      b  damage of the reads on the endogenous genome (the contaminant reads dashed, for reference)
  c  insert sizes of all reads                d  insert sizes of the endogenous reads (the contaminant reads as an outline)
Damage = fraction of C sites (G sites for the 3' G>A curve) that read T (A) at the given distance from the read end; error bars are 95 % Wilson intervals.
"""
import argparse
import math
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

C_ENDO, C_CONT, C_ALL, C_TEXT = "#D55E00", "#0072B2", "#555555", "#222222"       # Okabe-Ito orange / blue, gray

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"],
    "font.size": 6.5, "axes.labelsize": 6.5, "axes.titlesize": 7, "xtick.labelsize": 5.8, "ytick.labelsize": 5.8, "legend.fontsize": 5.8,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2,
    "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
})


def wilson(k, n, z=1.96):
    if n <= 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def library_of(prefix):
    try:
        with open(prefix + "_damage.tsv") as f:
            m = re.search(r"library=(\w+)", f.readline())
            return m.group(1) if m else "double"
    except OSError:
        return "double"


def damage_panel(ax, dm, group, curves, title, color, maxd, extra=None):
    for curve, marker, label in curves:
        g = dm[(dm.group == group) & (dm.curve == curve) & (dm.distance <= maxd)]
        if not len(g):
            continue
        ci = np.array([wilson(k, n) for k, n in zip(g.substitutions, g.sites)])
        ok = g.sites.values > 0
        ls = "-" if curve.startswith("5p") else "--"
        ax.errorbar(g.distance.values[ok], g.rate.values[ok], yerr=[(g.rate.values - ci[:, 0])[ok], (ci[:, 1] - g.rate.values)[ok]], color=color, lw=0.9, ls=ls, marker=marker,
                    ms=2.6, elinewidth=0.4, capsize=0, label=f"{label} (n = {int(g.sites.sum())} sites)")
    if extra is not None:
        eg, ecurve = extra
        g_all = dm[(dm.group == eg) & (dm.curve == ecurve) & (dm.distance <= maxd)]
        g = g_all[g_all.sites >= 10]                                     # a rate from fewer than 10 sites is not drawn
        if len(g):
            ax.plot(g.distance, g.rate, color=C_CONT, lw=0.8, ls=":", label=f"contaminant reads, 5' C>T (n = {int(g_all.sites.sum())} sites)")
    ax.set_title(title, loc="left", fontweight="bold")
    ax.set_xlabel("distance from the read end (bp)")
    ax.set_ylabel("substitution rate")
    ax.set_xlim(-0.5, maxd + 0.5)
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, loc="upper right")


def length_panel(ax, ln, col, color, title, other=None, legend_loc="upper left"):
    x = ln.length.values
    y = ln[col].values
    ax.fill_between(x, 0, y, step="mid", color=color, alpha=0.55, lw=0, label=f"{col.split('_')[0].replace('all', 'all reads')} (n = {int(y.sum())})")
    ax.step(x, y, where="mid", color=color, lw=0.6)
    if other is not None:
        ax.step(x, ln[other].values, where="mid", color=C_CONT, lw=0.9, label=f"contaminant reads (n = {int(ln[other].sum())})")
    ax.set_title(title, loc="left", fontweight="bold")
    ax.set_xlabel("insert size (bp)")
    ax.set_ylabel("reads")
    ax.set_xlim(left=max(0, x.min() - 2) if len(x) else 0)
    ax.set_ylim(bottom=0)
    if legend_loc == "upper center":                                  # right of the median label, above the contaminant tail
        ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.43, 1.0))
    else:
        ax.legend(frameon=False, loc=legend_loc)
    if len(x) and y.sum() > 0:
        med = np.repeat(x, y.astype(int))
        m = np.median(med)
        ax.axvline(m, color=C_TEXT, lw=0.5, ls=":")
        right = m > x.min() + 0.6 * (x.max() - x.min())              # label on the side of the line that has room (legends are at the top left / top center)
        ax.text(m, 0.97, f"median {m:.0f} bp " if right else f" median {m:.0f} bp", transform=ax.get_xaxis_transform(), fontsize=5.6, va="top", ha="right" if right else "left", color=C_TEXT)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", required=True, help="ajvar output prefix (-o)")
    ap.add_argument("--out", default=None, help="figure prefix (default: <prefix>_profiles)")
    ap.add_argument("--formats", default="pdf,png")
    ap.add_argument("--title", default=None)
    ap.add_argument("--width-mm", type=float, default=183.0)
    ap.add_argument("--max-distance", type=int, default=25)
    a = ap.parse_args()
    P = a.prefix
    dm = pd.read_csv(P + "_damage_by_group.tsv", sep="\t", comment="#")
    ln = pd.read_csv(P + "_fragment_lengths.tsv", sep="\t", comment="#")
    lib = library_of(P)
    curves = [("5p_CT", "o", "5' C>T"), ("3p_GA", "s", "3' G>A")] if lib != "single" else [("5p_CT", "o", "5' C>T"), ("3p_CT", "s", "3' C>T")]
    w = a.width_mm / 25.4
    fig, axes = plt.subplots(2, 2, figsize=(w, w * 0.62), dpi=300)
    damage_panel(axes[0, 0], dm, "all_reads", curves, "a  Damage, all reads", C_ALL, a.max_distance)
    damage_panel(axes[0, 1], dm, "endogenous_reads", curves, "b  Damage, reads on the endogenous genome", C_ENDO, a.max_distance, extra=("contaminant_reads", "5p_CT"))
    length_panel(axes[1, 0], ln, "all_reads", C_ALL, "c  Insert sizes, all reads", legend_loc="upper left")
    length_panel(axes[1, 1], ln, "endogenous_reads", C_ENDO, "d  Insert sizes, reads on the endogenous genome", other="contaminant_reads", legend_loc="upper center")
    ymax = max(axes[0, 0].get_ylim()[1], axes[0, 1].get_ylim()[1])
    axes[0, 0].set_ylim(0, ymax); axes[0, 1].set_ylim(0, ymax)
    xmax = max(axes[1, 0].get_xlim()[1], axes[1, 1].get_xlim()[1])
    axes[1, 0].set_xlim(right=xmax); axes[1, 1].set_xlim(right=xmax)
    fig.suptitle(a.title or os.path.basename(P), x=0.012, y=0.995, ha="left", fontsize=7.5, fontweight="bold", color=C_TEXT)
    fig.tight_layout(rect=(0, 0, 1, 0.965), h_pad=1.2, w_pad=1.0)
    out = a.out or (P + "_profiles")
    for ext in [e.strip() for e in a.formats.split(",") if e.strip()]:
        fig.savefig(f"{out}.{ext}", dpi=300)
    print("wrote " + out + "." + a.formats.replace(",", " ."))


if __name__ == "__main__":
    main()
