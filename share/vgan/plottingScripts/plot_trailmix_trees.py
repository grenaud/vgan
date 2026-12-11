#!/usr/bin/env python3
"""
plot_trailmix_trees.py  —  plot MCMC dwell density on a phylogenetic tree,
and (optionally) RPVG's initial per-haplotype abundance estimates.

Usage (single chain, original behaviour):
    plot_trailmix_trees.py <tree.nwk> <mcmc.tsv[.gz]> [prefix] [--intern]
        [--rpvg-prefix RPVG_PREFIX]

Usage (multi-chain mode — auto-discovers chains from a run prefix):
    plot_trailmix_trees.py <tree.nwk> --multi --run-prefix RUN_PREFIX \
        [--out-prefix OUT_PREFIX] [--intern] [--rpvg-prefix RPVG_PREFIX]

    RUN_PREFIX is the shared filename prefix for a run set, e.g.:
        M5450_mergedreads_QCpassed_rCRS_rmdup_l35_k3_tmix_dbl_sm

    The script then expects to find:
        {RUN_PREFIX}Diagnostics.txt
        {RUN_PREFIX}Result3_chain0.mcmc.gz  ...  chainN.mcmc.gz

    It selects the best chain (highest Pi_ESS, tie-broken by lowest
    Pi_Autocorrelation), produces per-chain PDFs, and copies the best
    chain's PDFs to chainBest outputs.

RPVG plots (new):
    vgan trailmix writes RPVG's own raw per-run results next to its usual
    output files, using the -o prefix: {prefix}RPVGHaplotypeTranscripts.txt
    (per-haplotype ReadCount/TPM, one row per path in the graph) and
    {prefix}RPVGHaplotypes.txt (haplotype-combination probabilities). These
    are RPVG's INITIAL estimate, computed once before the MCMC refines
    branch placement/proportions, so they're a useful sanity check against
    the final MCMC result.

    --rpvg-prefix defaults to --run-prefix in --multi mode (the common
    case: same vgan run produced both), or can be given explicitly in
    either mode to point at a different run's RPVG output. If the
    expected files aren't found, RPVG plotting is silently skipped — it's
    an optional extra, not required for the MCMC tree plots above.

    Produces, when found:
        {out_prefix}_rpvg_transcripts_tree.pdf   (per-haplotype TPM overlaid
                                                   on the tree, one marker
                                                   per matching tip)
        {out_prefix}_rpvg_transcripts_bar.pdf    (top haplotypes by TPM,
                                                   bar chart)
        {out_prefix}_rpvg_combos_bar.pdf         (top haplotype combinations
                                                   by HaplotypingProbability,
                                                   only meaningful for k>1)
"""

import sys
import os
import glob
import re
import shutil
import argparse
import pandas as pd
from Bio import Phylo
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde
import numpy as np


SOURCE_COLORS = {
    1: "#d97706",   # warm amber
    2: "#1f5fa8",   # deep blue
    3: "#2e8b57",   # forest green
}

# Distinct from SOURCE_COLORS on purpose: RPVG's estimate is a single,
# pre-MCMC, un-deconvolved quantity, not tied to any one source.
RPVG_COLOR = "#8e44ad"   # plum


def setup_style():
    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.titleweight": "regular",
        "axes.labelsize": 9.5,
        "axes.linewidth": 0.8,
        "axes.edgecolor": "#444444",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "xtick.color": "#444444",
        "ytick.color": "#444444",
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "savefig.dpi": 220,
        "figure.dpi": 110,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def patch_missing_labels(display_tree, orig_tree_path):
    """
    MCMC placements reference internal-node names from the original
    (pre-rerooting) tree. Rerooting can drop or shift a handful of
    internal labels (the node that absorbs the new root split loses
    its name), which silently orphans any placements on that node.
    Recover them by matching clades on their descendant tip set
    (topology-based) rather than by name, and stamp the missing
    names back onto the display tree.
    """
    orig_tree = Phylo.read(orig_tree_path, "newick")

    def tipset(clade):
        return frozenset(t.name for t in clade.get_terminals())

    display_by_tipset = {}
    display_names = set()
    for c in display_tree.find_clades():
        display_by_tipset[tipset(c)] = c
        if c.name:
            display_names.add(c.name)

    recovered = []
    for clade in orig_tree.find_clades():
        name = clade.name
        if not name or name in display_names:
            continue
        target = display_by_tipset.get(tipset(clade))
        if target is not None and not target.name:
            target.name = name
            recovered.append(name)

    if recovered:
        print(f"Recovered {len(recovered)} internal label(s) lost during "
              f"rerooting: {', '.join(sorted(recovered))}", file=sys.stderr)
    else:
        print("No missing internal labels recovered (orig tree matched "
              "display tree names).", file=sys.stderr)

    return display_tree


def compute_layout(tree):
    y_coords = {}
    x_coords = {}
    label_to_clade = {}
    parent_of = {}

    for i, tip in enumerate(tree.get_terminals()):
        y_coords[tip] = float(i)

    def assign_x(clade, x_acc=0.0, parent=None):
        x_new = x_acc + (clade.branch_length or 0.0)
        x_coords[clade] = x_new
        if clade.name:
            label_to_clade[str(clade.name).strip()] = clade
        if parent:
            parent_of[clade] = parent
        for child in clade.clades:
            assign_x(child, x_new, clade)

    assign_x(tree.root)

    def assign_y(clade):
        if clade in y_coords:
            return y_coords[clade]
        ys = [assign_y(c) for c in clade.clades]
        y_coords[clade] = sum(ys) / len(ys)
        return y_coords[clade]

    assign_y(tree.root)
    return x_coords, y_coords, label_to_clade, parent_of


def draw_tree_skeleton(ax, tree, x_coords, y_coords, parent_of, label_to_clade, internal_print):
    for clade in tree.find_clades(order="preorder"):
        parent = parent_of.get(clade)
        if parent:
            ax.plot([x_coords[parent], x_coords[clade]],
                    [y_coords[parent], y_coords[clade]],
                    color="#9aa0a6", linewidth=0.7, zorder=1, solid_capstyle="round")

    max_x = max(x_coords.values())
    dx = 0.005 * max_x
    for clade in tree.find_clades(order="preorder"):
        if not clade.name:
            continue
        x, y = x_coords[clade], y_coords[clade]
        if clade.is_terminal():
            ax.text(x + dx, y, clade.name, fontsize=6, va="center", color="#222222")
        elif internal_print:
            ax.text(x - dx, y, clade.name, fontsize=6, va="center",
                    ha="right", color="#882222")


def draw_branch_density(ax, dots_df, x_coords, y_coords, parent_of, label_to_clade,
                        state_filter=None, n_bins=60, linewidth=3.8):
    sub = dots_df
    if state_filter is not None:
        sub = sub[sub["state_idx"] == state_filter]
    if sub.empty:
        return

    for (label, state_idx), grp in sub.groupby(["Source", "state_idx"]):
        clade = label_to_clade.get(label)
        parent = parent_of.get(clade) if clade else None
        if not clade or not parent:
            continue
        x0, y0 = x_coords[parent], y_coords[parent]
        x1, y1 = x_coords[clade], y_coords[clade]
        t_vals = grp["t"].to_numpy()
        if t_vals.size == 0:
            continue

        bin_edges = np.linspace(0.0, 1.0, n_bins + 1)
        counts, _ = np.histogram(t_vals, bins=bin_edges)
        cmax = counts.max()
        if cmax == 0:
            continue

        color = SOURCE_COLORS.get(int(state_idx), "#555555")
        for j in range(n_bins):
            c = counts[j]
            if c == 0:
                continue
            t_a, t_b = bin_edges[j], bin_edges[j + 1]
            xa = x0 + (x1 - x0) * t_a
            ya = y0 + (y1 - y0) * t_a
            xb = x0 + (x1 - x0) * t_b
            yb = y0 + (y1 - y0) * t_b
            alpha = 0.12 + 0.83 * (c / cmax)
            ax.plot([xa, xb], [ya, yb],
                    color=color, alpha=alpha, linewidth=linewidth,
                    solid_capstyle="butt", zorder=2)


def finish_tree_axes(ax, title):
    ax.set_title(title)
    ax.set_xlabel("Branch length", labelpad=4)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.invert_yaxis()


def plot_proportions(mcmc, output_path, chain_label=""):
    fig, ax = plt.subplots(figsize=(7.2, 4.6))

    grid = np.linspace(0.0, 1.0, 512)
    any_plotted = False
    legend_handles = []
    summary_lines = []

    for state_idx, color in SOURCE_COLORS.items():
        prop_col = f"proportion_{state_idx}"
        if prop_col not in mcmc.columns:
            continue
        vals = mcmc[prop_col].dropna().to_numpy()
        if vals.size < 2 or np.std(vals) == 0:
            continue

        mu = float(vals.mean())
        lo, hi = np.quantile(vals, [0.025, 0.975])

        try:
            kde = gaussian_kde(vals, bw_method="scott")
            dens = kde(grid)
        except Exception:
            dens = None

        if dens is not None:
            ax.fill_between(grid, dens, color=color, alpha=0.18, linewidth=0)
            ax.plot(grid, dens, color=color, linewidth=1.6)
            mask = (grid >= lo) & (grid <= hi)
            ax.fill_between(grid[mask], dens[mask], color=color, alpha=0.18, linewidth=0)
            y_mu = float(kde(mu)[0])
            ax.plot([mu, mu], [0, y_mu], color=color, linewidth=1.4, linestyle="-")

        ax.plot(vals, np.full_like(vals, -0.012, dtype=float),
                "|", color=color, alpha=0.35, markersize=4, markeredgewidth=0.7)

        legend_handles.append(
            Line2D([0], [0], color=color, lw=2.2,
                   label=f"Source {state_idx}   mean={mu:.3f}  [95% CI {lo:.3f}, {hi:.3f}]")
        )
        summary_lines.append(
            f"{prop_col}: mean={mu:.6f}, 95% CI=[{lo:.6f}, {hi:.6f}], "
            f"min={vals.min():.6f}, max={vals.max():.6f}, n={len(vals)}"
        )
        any_plotted = True

    if not any_plotted:
        plt.close(fig)
        return  # single-source or missing proportion columns — silently skip

    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(bottom=-0.03)
    ax.margins(y=0.02)
    ax.set_xlabel("Proportion")
    ax.set_ylabel("Posterior density")
    title = "Posterior distribution of source proportions"
    if chain_label:
        title += f"  [{chain_label}]"
    ax.set_title(title)
    ax.grid(axis="y", linestyle=":", color="#cccccc", linewidth=0.6, alpha=0.7)
    ax.set_axisbelow(True)
    ax.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        ncol=min(len(legend_handles), 3),
        handlelength=2.0,
        borderpad=0.4,
        labelspacing=0.5,
        columnspacing=1.6,
    )

    plt.tight_layout()
    fig.savefig(output_path, bbox_inches="tight")
    plt.close(fig)

    for line in summary_lines:
        print(line)
    print(f"Saved: {output_path}")


def load_mcmc(path):
    compression = "gzip" if str(path).endswith(".gz") else None
    return pd.read_csv(path, sep="\t", compression=compression)


def build_dots_df(mcmc, x_coords, y_coords, label_to_clade, parent_of):
    frames = []
    for i in (1, 2, 3):
        s_col = f"Source_{i}"
        p_col = f"branch_position_derived_{i}"
        if s_col in mcmc.columns and p_col in mcmc.columns:
            df = mcmc[[s_col, p_col]].rename(columns={s_col: "Source", p_col: "pos"})
            df["state_idx"] = i
            frames.append(df)
    if not frames:
        return pd.DataFrame()

    dots = pd.concat(frames, ignore_index=True).dropna()
    dots["Source"] = dots["Source"].astype(str).str.strip()

    coords = []
    for _, row in dots.iterrows():
        label, t, state_idx = row["Source"], float(row["pos"]), row["state_idx"]
        clade = label_to_clade.get(label)
        parent = parent_of.get(clade) if clade else None
        if parent and clade:
            x0, y0 = x_coords[parent], y_coords[parent]
            x1, y1 = x_coords[clade], y_coords[clade]
            coords.append({
                "Source": label,
                "t": t,
                "x_plot": x0 + (x1 - x0) * t,
                "y_plot": y0 + (y1 - y0) * t,
                "state_idx": int(state_idx),
            })

    return pd.DataFrame(coords)


# --------------------------------------------------------------------------- #
#  RPVG (initial, pre-MCMC) estimates
# --------------------------------------------------------------------------- #

# GBWT path names come back wrapped as "_gbwt_ref_<name>_<phase>_<fragment>"
# (e.g. "_gbwt_ref_HV4b_0_0") — strip that wrapper to match tree tip labels
# ("HV4b"). Falls back to the raw name (so it just won't match any tip,
# rather than crashing) if the wrapper isn't present.
_GBWT_NAME_RE = re.compile(r"^_gbwt_ref_(.+)_\d+_\d+$")


def strip_gbwt_wrapper(name):
    m = _GBWT_NAME_RE.match(name)
    return m.group(1) if m else name


def load_rpvg_haplotype_transcripts(path):
    """
    Load an RPVGHaplotypeTranscripts.txt (rpvg's "haplotype-transcripts"
    -i mode output): one row per path/haplotype in the graph, with its
    initial ReadCount/TPM from RPVG's own EM, before MCMC refinement.
    Non-haplotype rows (e.g. "Unknown", the noise/unaligned bucket) have no
    tree position and are kept but won't match any tip.
    """
    df = pd.read_csv(path, sep="\t")
    df["Name_stripped"] = df["Name"].astype(str).map(strip_gbwt_wrapper)
    for col in ("ReadCount", "TPM", "HaplotypeProbability"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def load_rpvg_haplotype_combos(path):
    """
    Load an RPVGHaplotypes.txt (rpvg's "haplotypes" -i mode output): one
    row per sampled k-haplotype COMBINATION with its joint
    HaplotypingProbability (and, for k>1, per-slot ReadCount_i/TPM_i).
    Only meaningful to look at for k>1 -- for k=1 there's exactly one
    "combination" (the single chosen haplotype) with probability 1.

    Returns a DataFrame with one row per combo: Combo (display string,
    stripped names joined by " + "), HaplotypingProbability, ClusterID.
    """
    df = pd.read_csv(path, sep="\t")
    name_cols = sorted(
        (c for c in df.columns if re.match(r"^Name_\d+$", c)),
        key=lambda c: int(c.split("_")[1]),
    )
    if not name_cols:
        return pd.DataFrame()

    def combo_label(row):
        names = [strip_gbwt_wrapper(str(row[c])) for c in name_cols if pd.notna(row[c])]
        return " + ".join(names)

    out = pd.DataFrame({
        "Combo": df.apply(combo_label, axis=1),
        "HaplotypingProbability": pd.to_numeric(
            df.get("HaplotypingProbability", pd.Series(dtype=float)), errors="coerce"
        ),
        "ClusterID": df.get("ClusterID"),
    })
    return out


def plot_rpvg_on_tree(tree, x_coords, y_coords, label_to_clade, parent_of,
                      rpvg_df, output_path, value_col="TPM", internal_print=False,
                      title_suffix=""):
    """
    Tree plot with a marker at each tip whose RPVG estimate (value_col,
    typically TPM or ReadCount) is > 0 -- marker area and color intensity
    scale with the value, so the dominant initial haplotype call(s) stand
    out at a glance, directly comparable to the MCMC dwell-density plots.
    """
    sub = rpvg_df[pd.to_numeric(rpvg_df[value_col], errors="coerce").fillna(0) > 0].copy()
    if sub.empty:
        print(f"  No nonzero RPVG {value_col} values to plot on the tree; skipping.",
              file=sys.stderr)
        return None

    xs, ys, sizes, labels = [], [], [], []
    vmax = sub[value_col].max()
    for _, row in sub.iterrows():
        clade = label_to_clade.get(row["Name_stripped"])
        if clade is None:
            continue  # e.g. "Unknown"/noise rows have no tree position
        xs.append(x_coords[clade])
        ys.append(y_coords[clade])
        sizes.append(18.0 + 260.0 * np.sqrt(row[value_col] / vmax))
        labels.append(row["Name_stripped"])

    if not xs:
        print(f"  None of the nonzero RPVG {value_col} haplotypes matched a tree tip; "
              f"skipping tree overlay.", file=sys.stderr)
        return None

    fig, ax = plt.subplots(figsize=(7.5, 8.0))
    draw_tree_skeleton(ax, tree, x_coords, y_coords, parent_of, label_to_clade, internal_print)
    ax.scatter(xs, ys, s=sizes, color=RPVG_COLOR, alpha=0.75,
               edgecolors="white", linewidths=0.6, zorder=3)
    ax.legend(
        handles=[Line2D([0], [0], marker="o", color="none", markerfacecolor=RPVG_COLOR,
                        markersize=9, alpha=0.75, label=f"RPVG initial {value_col} (marker area ∝ value)")],
        loc="lower left",
    )
    title = f"RPVG initial estimate — {value_col}"
    if title_suffix:
        title += f"  [{title_suffix}]"
    finish_tree_axes(ax, title)
    plt.tight_layout()
    fig.savefig(output_path)
    plt.close(fig)
    print(f"  Saved: {output_path}")
    return output_path


def plot_rpvg_bar(rpvg_df, output_path, value_col="TPM", title_suffix="", top_n=30):
    """Horizontal bar chart of the top haplotypes by RPVG's initial estimate."""
    sub = rpvg_df[pd.to_numeric(rpvg_df[value_col], errors="coerce").fillna(0) > 0].copy()
    if sub.empty:
        print(f"  No nonzero RPVG {value_col} values to bar-plot; skipping.", file=sys.stderr)
        return None

    sub = sub.sort_values(value_col, ascending=False).head(top_n)
    labels = sub["Name_stripped"].tolist()[::-1]
    values = sub[value_col].tolist()[::-1]

    fig, ax = plt.subplots(figsize=(7.2, max(2.5, 0.28 * len(labels) + 1.0)))
    ax.barh(labels, values, color=RPVG_COLOR, alpha=0.85)
    ax.set_xlabel(f"RPVG initial {value_col}")
    title = f"RPVG initial per-haplotype {value_col} (top {len(labels)})"
    if title_suffix:
        title += f"  [{title_suffix}]"
    ax.set_title(title)
    ax.tick_params(axis="y", labelsize=7)
    ax.grid(axis="x", linestyle=":", color="#cccccc", linewidth=0.6, alpha=0.7)
    ax.set_axisbelow(True)
    plt.tight_layout()
    fig.savefig(output_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {output_path}")
    return output_path


def plot_rpvg_combo_bar(combo_df, output_path, title_suffix="", top_n=20):
    """
    Horizontal bar chart of the top haplotype COMBINATIONS by joint
    HaplotypingProbability. Only informative for k>1 (multi-source); for
    k=1 there's trivially one combo at probability 1.
    """
    if combo_df.empty:
        print("  No haplotype combinations to bar-plot; skipping.", file=sys.stderr)
        return None

    sub = combo_df.dropna(subset=["HaplotypingProbability"])
    sub = sub.sort_values("HaplotypingProbability", ascending=False).head(top_n)
    if sub.empty:
        print("  No combos with a valid HaplotypingProbability; skipping.", file=sys.stderr)
        return None

    labels = sub["Combo"].tolist()[::-1]
    values = sub["HaplotypingProbability"].tolist()[::-1]

    fig, ax = plt.subplots(figsize=(7.5, max(2.5, 0.32 * len(labels) + 1.0)))
    ax.barh(labels, values, color=RPVG_COLOR, alpha=0.85)
    ax.set_xlabel("Haplotyping probability")
    title = f"RPVG initial haplotype combinations (top {len(labels)})"
    if title_suffix:
        title += f"  [{title_suffix}]"
    ax.set_title(title)
    ax.tick_params(axis="y", labelsize=7)
    ax.grid(axis="x", linestyle=":", color="#cccccc", linewidth=0.6, alpha=0.7)
    ax.set_axisbelow(True)
    plt.tight_layout()
    fig.savefig(output_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {output_path}")
    return output_path


def run_rpvg_plots(tree, x_coords, y_coords, label_to_clade, parent_of,
                   rpvg_prefix, out_prefix, internal_print, title_suffix=""):
    """
    Auto-discover {rpvg_prefix}RPVGHaplotypeTranscripts.txt / RPVGHaplotypes.txt
    and produce whichever plots their presence allows. Silently skips
    anything not found -- RPVG plotting is an optional extra on top of the
    MCMC tree plots, not a requirement.
    """
    if not rpvg_prefix:
        return {}

    out_paths = {}
    ht_path = f"{rpvg_prefix}RPVGHaplotypeTranscripts.txt"
    hap_path = f"{rpvg_prefix}RPVGHaplotypes.txt"

    print(f"\n--- RPVG initial estimates (prefix: {rpvg_prefix}) ---")

    if os.path.isfile(ht_path):
        rpvg_df = load_rpvg_haplotype_transcripts(ht_path)
        for value_col in ("TPM", "ReadCount"):
            if value_col not in rpvg_df.columns:
                continue
            tree_out = plot_rpvg_on_tree(
                tree, x_coords, y_coords, label_to_clade, parent_of, rpvg_df,
                f"{out_prefix}_rpvg_transcripts_tree_{value_col}.pdf",
                value_col=value_col, internal_print=internal_print,
                title_suffix=title_suffix,
            )
            if tree_out:
                out_paths[f"rpvg_tree_{value_col}"] = tree_out

            bar_out = plot_rpvg_bar(
                rpvg_df, f"{out_prefix}_rpvg_transcripts_bar_{value_col}.pdf",
                value_col=value_col, title_suffix=title_suffix,
            )
            if bar_out:
                out_paths[f"rpvg_bar_{value_col}"] = bar_out
    else:
        print(f"  Not found: {ht_path}  (skipping per-haplotype RPVG plots)", file=sys.stderr)

    if os.path.isfile(hap_path):
        combo_df = load_rpvg_haplotype_combos(hap_path)
        combo_out = plot_rpvg_combo_bar(
            combo_df, f"{out_prefix}_rpvg_combos_bar.pdf", title_suffix=title_suffix,
        )
        if combo_out:
            out_paths["rpvg_combos"] = combo_out
    else:
        print(f"  Not found: {hap_path}  (skipping haplotype-combination RPVG plot)",
              file=sys.stderr)

    return out_paths


def run_single_chain(tree, x_coords, y_coords, label_to_clade, parent_of,
                     mcmc_path, out_prefix, chain_label, internal_print):
    """Produce all PDFs for one chain. Returns dict of {key: output_path}."""
    print(f"\n--- Processing {chain_label}  ({mcmc_path}) ---")
    mcmc = load_mcmc(mcmc_path)
    dots_df = build_dots_df(mcmc, x_coords, y_coords, label_to_clade, parent_of)

    out_paths = {}

    prop_path = f"{out_prefix}_proportions.pdf"
    plot_proportions(mcmc, prop_path, chain_label=chain_label)
    if os.path.isfile(prop_path):
        out_paths["proportions"] = prop_path

    if dots_df.empty:
        print(f"  Warning: no branch position data found.", file=sys.stderr)
        return out_paths

    states_present = sorted(int(s) for s in dots_df["state_idx"].unique())

    for state_idx in states_present:
        fig, ax = plt.subplots(figsize=(7.5, 8.0))
        draw_tree_skeleton(ax, tree, x_coords, y_coords, parent_of,
                           label_to_clade, internal_print)
        draw_branch_density(ax, dots_df, x_coords, y_coords, parent_of,
                            label_to_clade, state_filter=state_idx)
        color = SOURCE_COLORS.get(state_idx, "#555555")
        ax.legend(
            handles=[Line2D([0], [0], color=color, lw=4, label=f"Source {state_idx}")],
            loc="lower left",
        )
        finish_tree_axes(ax, f"MCMC dwell — Source {state_idx}  [{chain_label}]")
        plt.tight_layout()
        out = f"{out_prefix}_Source_{state_idx}.pdf"
        fig.savefig(out)
        plt.close(fig)
        print(f"  Saved: {out}")
        out_paths[f"source_{state_idx}"] = out

    fig, ax = plt.subplots(figsize=(7.5, 8.0))
    draw_tree_skeleton(ax, tree, x_coords, y_coords, parent_of,
                       label_to_clade, internal_print)
    draw_branch_density(ax, dots_df, x_coords, y_coords, parent_of,
                        label_to_clade, state_filter=None)
    handles = [Line2D([0], [0], color=SOURCE_COLORS[s], lw=4, label=f"Source {s}")
               for s in states_present]
    ax.legend(handles=handles, loc="lower left")
    finish_tree_axes(ax, f"MCMC dwell — all sources  [{chain_label}]")
    plt.tight_layout()
    out = f"{out_prefix}_combined.pdf"
    fig.savefig(out)
    plt.close(fig)
    print(f"  Saved: {out}")
    out_paths["combined"] = out

    return out_paths


def discover_run_files(run_prefix):
    """
    Given a run prefix like:
        M5450_mergedreads_QCpassed_rCRS_rmdup_l35_k3_tmix_dbl_sm
    locate:
        {run_prefix}BranchEstimate.txt   (primary source for chain selection)
        {run_prefix}Diagnostics.txt      (fallback)
        {run_prefix}Result3_chain{N}.mcmc.gz   (sorted by N)
    Returns (branch_estimate_path, diag_path, sorted_chain_files).
    """
    branch_path = f"{run_prefix}BranchEstimate.txt"
    diag_path   = f"{run_prefix}Diagnostics.txt"

    chain_files_unsorted = glob.glob(f"{run_prefix}Result*_chain*.mcmc.gz")
    if not chain_files_unsorted:
        chain_files_unsorted = glob.glob(f"{run_prefix}Result*_chain*.mcmc")

    def chain_idx_from_path(p):
        m = re.search(r"chain(\d+)\.mcmc", p)
        return int(m.group(1)) if m else 999

    chain_files = sorted(chain_files_unsorted, key=chain_idx_from_path)
    return branch_path, diag_path, chain_files


def _parse_branch_estimate(path):
    """
    Parse a BranchEstimate.txt file that has repeated header lines
    (one header block per chain) and tab-separated columns:

        Source  Chain  Mean Pi  5% CI  Median Pi  95% CI
        Pi ESS  Pi Autocorrelation  Pi Variance  Placement ESS

    Returns a DataFrame with one row per (Source, Chain) and normalised
    column names: Source, Chain, Pi_ESS, Pi_Autocorrelation, Placement_ESS.
    """
    rows = []
    header = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            fields = line.split("\t")
            # Detect header lines by checking if first field is "Source"
            if fields[0].strip() == "Source":
                # Normalise header: collapse spaces to underscores
                header = [f.strip().replace(" ", "_") for f in fields]
                continue
            if header is None:
                continue
            if len(fields) < len(header):
                fields += [""] * (len(header) - len(fields))
            rows.append(dict(zip(header, [f.strip() for f in fields])))

    if not rows:
        return pd.DataFrame()

    df = pd.DataFrame(rows)

    # Force numeric columns
    for col in df.columns:
        if col not in ("Source",):
            df[col] = pd.to_numeric(df[col], errors="coerce")

    return df


def select_best_chain(branch_path, chain_files):
    """
    Read BranchEstimate.txt and select the best chain.

    Each chain has multiple source rows. We aggregate per chain by taking
    the MINIMUM Pi_ESS and MINIMUM Placement_ESS across its sources
    (conservative: a chain is only as good as its worst-mixing source).

    Selection rule:
      Primary:   highest min(Pi_ESS, Placement_ESS)  — balanced convergence
      Tiebreak:  lowest mean Pi_Autocorrelation

    Returns (list_position, chain_index_integer).
    """
    import os

    def _default():
        print("  Defaulting to chain 0.", file=sys.stderr)
        file_chain_indices = [
            int(re.search(r"chain(\d+)\.mcmc", f).group(1))
            for f in chain_files if re.search(r"chain(\d+)\.mcmc", f)
        ]
        return 0, (file_chain_indices[0] if file_chain_indices else 0)

    if not os.path.isfile(branch_path):
        print(f"Warning: BranchEstimate file not found: {branch_path}", file=sys.stderr)
        return _default()

    df = _parse_branch_estimate(branch_path)
    if df.empty:
        print("Warning: BranchEstimate file parsed to empty table.", file=sys.stderr)
        return _default()

    ess_col = next((c for c in df.columns if "Pi_ESS" in c and "Placement" not in c), None)
    plc_col = next((c for c in df.columns if "Placement_ESS" in c), None)
    ac_col  = next((c for c in df.columns if "Autocorrelation" in c), None)
    chain_col = next((c for c in df.columns if c.lower() == "chain"), None)

    if ess_col is None or chain_col is None:
        print(f"Warning: could not find Pi_ESS or Chain column in {branch_path}.",
              file=sys.stderr)
        print(f"  Columns found: {list(df.columns)}", file=sys.stderr)
        return _default()

    # Aggregate per chain
    agg = {}
    for chain_idx, grp in df.groupby(chain_col):
        min_pi_ess  = grp[ess_col].min()
        min_plc_ess = grp[plc_col].min() if plc_col else min_pi_ess
        mean_ac     = grp[ac_col].mean()  if ac_col  else 1.0
        # Balanced score: minimum ESS across both parameters
        score = min(min_pi_ess, min_plc_ess)
        agg[int(chain_idx)] = {
            "score":       score,
            "min_pi_ess":  min_pi_ess,
            "min_plc_ess": min_plc_ess,
            "mean_ac":     mean_ac,
        }

    # Print summary table
    print("\nChain selection summary (aggregated across sources):")
    print(f"  {'Chain':>6}  {'min(Pi_ESS)':>12}  {'min(Plc_ESS)':>13}  {'mean_Autocorr':>14}  {'score':>10}")
    for cidx in sorted(agg):
        a = agg[cidx]
        print(f"  {cidx:>6}  {a['min_pi_ess']:>12.1f}  {a['min_plc_ess']:>13.1f}"
              f"  {a['mean_ac']:>14.4f}  {a['score']:>10.1f}")

    # Pick best: highest score, tiebreak lowest mean autocorrelation
    best_chain_idx = max(agg, key=lambda c: (agg[c]["score"], -agg[c]["mean_ac"]))
    b = agg[best_chain_idx]
    print(f"\nBest chain: chain{best_chain_idx}  "
          f"(score={b['score']:.1f}, min_Pi_ESS={b['min_pi_ess']:.1f}, "
          f"min_Plc_ESS={b['min_plc_ess']:.1f}, mean_Autocorr={b['mean_ac']:.4f})")

    # Map chain index → position in chain_files list
    file_chain_indices = [
        int(re.search(r"chain(\d+)\.mcmc", f).group(1))
        for f in chain_files if re.search(r"chain(\d+)\.mcmc", f)
    ]
    if best_chain_idx in file_chain_indices:
        list_pos = file_chain_indices.index(best_chain_idx)
    else:
        print(f"Warning: chain{best_chain_idx} not found in chain file list; "
              f"defaulting to position 0.", file=sys.stderr)
        list_pos = 0

    return list_pos, best_chain_idx


def main():
    parser = argparse.ArgumentParser(
        description="Plot MCMC dwell density on a phylogenetic tree, and "
                     "(optionally) RPVG's initial per-haplotype estimates.",
    )
    parser.add_argument("tree", help="Newick tree file")

    # Single-chain mode positional arg (optional when --multi is used)
    parser.add_argument("mcmc_file", nargs="?", default=None,
                        help="MCMC file (.tsv or .tsv.gz) — single-chain mode only")
    parser.add_argument("out_prefix", nargs="?", default=None,
                        help="Output prefix (single-chain mode); overridden by --out-prefix")

    parser.add_argument("--multi", action="store_true",
                        help="Multi-chain mode: auto-discover chains from --run-prefix")
    parser.add_argument("--run-prefix", metavar="PREFIX",
                        help="Shared filename prefix of the run set, e.g. "
                             "M5450_..._dbl_sm  (used with --multi)")
    parser.add_argument("--out-prefix", metavar="PREFIX", dest="out_prefix_flag",
                        help="Output filename prefix (default: same as --run-prefix)")
    parser.add_argument("--intern", action="store_true",
                        help="Print internal node labels on the tree")
    parser.add_argument("--orig-tree", metavar="ORIG_TREE",
                        help="Original (pre-rerooting) tree that produced the "
                             "MCMC placements. If the plotting tree was rerooted, "
                             "pass this to recover internal node labels (e.g. "
                             "Node45) that rerooting drops, so placements on "
                             "those nodes aren't silently dropped from the plot.")
    parser.add_argument("--rpvg-prefix", metavar="RPVG_PREFIX",
                        help="Filename prefix to look for RPVG's initial-estimate "
                             "output ({RPVG_PREFIX}RPVGHaplotypeTranscripts.txt / "
                             "RPVGHaplotypes.txt), i.e. vgan trailmix's own -o "
                             "prefix. Defaults to --run-prefix in --multi mode. "
                             "If the files aren't found, RPVG plotting is skipped.")
    args = parser.parse_args()

    setup_style()

    tree = Phylo.read(args.tree, "newick")
    if args.orig_tree:
        patch_missing_labels(tree, args.orig_tree)
    x_coords, y_coords, label_to_clade, parent_of = compute_layout(tree)

    # ------------------------------------------------------------------ #
    #  MULTI-CHAIN MODE                                                    #
    # ------------------------------------------------------------------ #
    if args.multi:
        if not args.run_prefix:
            print("Error: --multi requires --run-prefix", file=sys.stderr)
            sys.exit(1)

        run_pfx = args.run_prefix
        out_pfx = args.out_prefix_flag or run_pfx
        rpvg_pfx = args.rpvg_prefix or run_pfx

        branch_path, diag_path, chain_files = discover_run_files(run_pfx)

        print(f"Run prefix:       {run_pfx}")
        print(f"BranchEstimate:   {branch_path}")
        print(f"Diagnostics:      {diag_path}")
        print(f"Chain files:      {chain_files}")
        print(f"Output prefix:    {out_pfx}")
        print(f"RPVG prefix:      {rpvg_pfx}")

        if not chain_files:
            print("Error: no chain files found matching "
                  f"{run_pfx}Result*_chain*.mcmc.gz", file=sys.stderr)
            sys.exit(1)

        list_pos, best_chain_idx = select_best_chain(branch_path, chain_files)

        all_out_paths = {}
        for pos, chain_file in enumerate(chain_files):
            m = re.search(r"chain(\d+)\.mcmc", chain_file)
            chain_idx = int(m.group(1)) if m else pos
            chain_label = f"chain{chain_idx}"
            chain_out_pfx = f"{out_pfx}_{chain_label}"
            out_paths = run_single_chain(
                tree, x_coords, y_coords, label_to_clade, parent_of,
                chain_file, chain_out_pfx, chain_label, args.intern,
            )
            all_out_paths[pos] = (chain_idx, out_paths)

        # Copy best-chain outputs → chainBest
        best_chain_idx_actual, best_paths = all_out_paths[list_pos]
        print(f"\n--- Copying chain{best_chain_idx_actual} outputs → chainBest ---")
        for key, src in best_paths.items():
            dst = src.replace(f"_chain{best_chain_idx_actual}_", "_chainBest_")
            shutil.copy2(src, dst)
            print(f"  {src}  →  {dst}")

        # RPVG's initial estimate is computed once per run (not per chain).
        run_rpvg_plots(tree, x_coords, y_coords, label_to_clade, parent_of,
                       rpvg_pfx, out_pfx, args.intern)

    # ------------------------------------------------------------------ #
    #  SINGLE-CHAIN MODE                                                   #
    # ------------------------------------------------------------------ #
    else:
        if not args.mcmc_file:
            print("Error: provide an MCMC file, or use --multi --run-prefix",
                  file=sys.stderr)
            sys.exit(1)

        out_pfx = args.out_prefix_flag or args.out_prefix or "tree_source"
        print(f"Tree file:     {args.tree}")
        print(f"MCMC file:     {args.mcmc_file}")
        print(f"Output prefix: {out_pfx}")

        run_single_chain(
            tree, x_coords, y_coords, label_to_clade, parent_of,
            args.mcmc_file, out_pfx, chain_label="", internal_print=args.intern,
        )

        if args.rpvg_prefix:
            run_rpvg_plots(tree, x_coords, y_coords, label_to_clade, parent_of,
                           args.rpvg_prefix, out_pfx, args.intern)

    print("\nDone.")


if __name__ == "__main__":
    main()
