#!/usr/bin/env python3
"""
plot_ajvar_trees.py -- publication-style figure of an ajvar result on the mtDNA haplotype tree.

The tree has thousands of tips, so the full tree is never drawn. Clades that carry no posterior mass are collapsed into labeled
wedges and only the lineages leading to the two inferred sources (the ENDOGENOUS individual and the CONTAMINANT) are drawn at full
resolution, in a radial layout. The two sources are color-coded (Okabe-Ito vermillion = endogenous, blue = contaminant), the
posterior position of each source along its branch is shown as a heat-line, and the headline states both haplogroups.

Inputs (all written by `vgan ajvar -o PREFIX ...`):
    PREFIX_placement.tsv          top tree nodes per role with posterior mass
    PREFIX_placement_samples.tsv  thinned posterior sample (branch positions, endogenous fraction)
    PREFIX_contamination.tsv      contamination estimates (reads / nucleotides)
    PREFIX_models.tsv             model comparison (optional)
    PREFIX_damage.tsv             damage counts and fits (optional)
and the Newick tree used by ajvar (share/vgan/tmfiles/haps.treefile).

Usage:
    plot_ajvar_trees.py --prefix PREFIX [--tree haps.treefile] [--out FIGPREFIX] [--formats pdf,png,svg]
                        [--truth-endogenous NAME] [--truth-contaminant NAME] [--title TEXT] [--width-mm 183]

Requires python >= 3.8, numpy, pandas, matplotlib and Biopython. Does not modify any other vgan plotting script.
"""
import argparse
import math
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Wedge
from matplotlib.collections import LineCollection
from Bio import Phylo

# Okabe-Ito palette (color-blind safe)
C_ENDO = "#D55E00"      # vermillion
C_CONT = "#0072B2"      # blue
C_SHARED = "#3b3b3b"
C_EDGE = "#8c8c8c"
C_WEDGE = "#e4e4e4"
C_TEXT = "#1a1a1a"
SUBST_PER_MUT = 6.04e-5   # one substitution on a 16.5 kb genome

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"],
    "font.size": 6.5, "axes.labelsize": 6.5, "axes.titlesize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
    "legend.fontsize": 6, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "axes.spines.top": False, "axes.spines.right": False,
})


# ------------------------------------------------------------------------------------------------ tree
ACCESSION = re.compile(r"^[A-Z]{1,3}_?\d{5,}")


def is_haplogroup_name(nm):
    """True for PhyloTree-style haplogroup names (H2a2a1, L2_3_4, U5a2a1b); False for GenBank accessions and sample ids."""
    return bool(re.match(r"^[A-Z][A-Za-z0-9_]*$", nm)) and not ACCESSION.match(nm) and not nm.startswith(("Node", "Denisova", "Neand"))


class Tree:
    """Flat arrays over the preorder node list of a Newick tree."""

    def __init__(self, path):
        t = Phylo.read(path, "newick")
        clades = list(t.find_clades(order="preorder"))
        self.n = len(clades)
        idx = {id(c): i for i, c in enumerate(clades)}
        self.name = [c.name or "" for c in clades]
        self.blen = np.array([c.branch_length if c.branch_length is not None else 0.0 for c in clades])
        self.parent = [-1] * self.n
        self.children = [[] for _ in range(self.n)]
        for c in clades:
            for ch in c.clades:
                self.parent[idx[id(ch)]] = idx[id(c)]
                self.children[idx[id(c)]].append(idx[id(ch)])
        self.is_leaf = [len(ch) == 0 for ch in self.children]
        self.leaf_count = np.zeros(self.n, dtype=int)
        self.dist = np.zeros(self.n)          # root-to-node distance
        self.maxdist = np.zeros(self.n)       # deepest tip below (or the node itself)
        for i in range(self.n):               # preorder: parents precede children
            p = self.parent[i]
            self.dist[i] = (self.dist[p] if p >= 0 else 0.0) + self.blen[i]
        for i in range(self.n - 1, -1, -1):   # reverse preorder: children before parents
            if self.is_leaf[i]:
                self.leaf_count[i] = 1
                self.maxdist[i] = self.dist[i]
            else:
                self.leaf_count[i] = sum(self.leaf_count[c] for c in self.children[i])
                self.maxdist[i] = max(self.maxdist[c] for c in self.children[i])
        self.by_name = {}
        for i, nm in enumerate(self.name):
            if nm:
                self.by_name.setdefault(nm, i)
        self._lcp_cache = {}

    def ancestors(self, i):
        out = []
        while i >= 0:
            out.append(i)
            i = self.parent[i]
        return out

    def leaves_below(self, i):
        out, stack = [], [i]
        while stack:
            j = stack.pop()
            if self.is_leaf[j]:
                out.append(j)
            else:
                stack.extend(self.children[j])
        return out

    # ---- human-readable clade labels ------------------------------------------------------------------------------
    @staticmethod
    def clean(nm):
        nm = re.sub(r"_+$", "", nm)
        return nm

    def label(self, i):
        """Haplogroup label of a clade: its zero-length 'stem' tip if it has one (e.g. R_ -> R), else the longest common name prefix
        of its tips (>= 2 characters), else None."""
        if i in self._lcp_cache:
            return self._lcp_cache[i]
        lab = None
        if self.is_leaf[i]:
            lab = self.clean(self.name[i])
        else:
            for c in self.children[i]:
                if self.is_leaf[c] and self.blen[c] < 1e-5 and is_haplogroup_name(self.name[c]):
                    lab = self.clean(self.name[c])
                    break
            if lab is None and self.leaf_count[i] <= 3000:
                names = [self.clean(self.name[l]) for l in self.leaves_below(i) if is_haplogroup_name(self.name[l])]
                if len(names) >= 2:
                    pre = os.path.commonprefix(names)
                    pre = re.sub(r"[^A-Za-z0-9]+$", "", pre)
                    if len(pre) >= 2:
                        lab = pre
        self._lcp_cache[i] = lab
        return lab

    def describe_node(self, i):
        """Short human-readable name for any node: tip name; clade label; or 'clade of <tips>' for an unlabeled internal node."""
        if self.is_leaf[i]:
            return self.clean(self.name[i])
        lab = self.label(i)
        if lab and is_haplogroup_name(lab):
            return lab
        tips = sorted(self.leaves_below(i), key=lambda l: self.dist[l] - self.dist[i])[:1]
        extra = self.leaf_count[i] - len(tips)
        return "clade of " + self.clean(self.name[tips[0]]) + (f" (+{extra})" if extra > 0 else "")

    def nearest_labeled_ancestor(self, i):
        j = i
        while j >= 0:
            if not self.is_leaf[j]:
                lab = self.label(j)
                if lab:
                    return lab, j
            j = self.parent[j]
        return None, -1


def sanitize_like_vgan(nm):
    """Mirror of Trailmix::modifyPathNameInPlace, to match names printed by ajvar to Newick labels."""
    n = re.sub(r"^([A-Za-z])_$", r"\1", nm)
    n = re.sub(r"\+([0-9]+)\+\(([0-9]+)\)", r"_\1__\2_", n)
    for ch in "+'*@()":
        n = n.replace(ch, "_")
    if len(n) == 1:
        n += "_"
    n = re.sub(r"\.(1|2)$", "", n)
    return n


def find_node(tree, label, name):
    for cand in (label, name, sanitize_like_vgan(name or "")):
        if cand and cand in tree.by_name:
            return tree.by_name[cand]
    return -1


# ------------------------------------------------------------------------------------------------ layout
def build_view(tree, focus):
    """Internal nodes that are drawn expanded: every ancestor of a focus node, plus the focus node itself."""
    keep = set()
    for f in focus:
        for a in tree.ancestors(f):
            keep.add(a)
    return keep


def layout(tree, keep, focus_nodes):
    """Assign an angle and a radius to every node of the collapsed tree. Returns dict node -> (theta, r) and the list of
    drawn children per expanded node, plus the angular half-width of every collapsed wedge."""
    kids = {}
    order = []                              # depth-first order of the view

    def view_children(i):
        return tree.children[i] if i in keep else []

    # children order: keep Newick order, but put lineages that contain a focus node first so they sit together at the top
    def child_key(c):
        return 0 if c in keep else 1

    stack = [0]
    while stack:
        i = stack.pop()
        order.append(i)
        ch = sorted(view_children(i), key=child_key)
        kids[i] = ch
        stack.extend(reversed(ch))

    def weight(i):
        if i in keep or tree.is_leaf[i]:
            return None
        return 0.8 + 1.1 * math.log2(tree.leaf_count[i])

    # weights of view-leaves (tips / wedges) in DFS order
    view_leaves = [i for i in order if not kids[i]]
    w = {i: (1.0 if tree.is_leaf[i] else weight(i)) for i in view_leaves}
    # a focus node that is a tip of the view still gets a normal slot
    total = sum(w.values())
    gap = 0.045 * 2 * math.pi               # empty sector at the top: room for the title block and legend
    scale = (2 * math.pi - gap) / total
    theta, half = {}, {}
    cur = -math.pi / 2 + gap / 2 + 0.0
    for i in view_leaves:
        span = w[i] * scale
        theta[i] = cur + span / 2
        half[i] = span / 2
        cur += span
    for i in reversed(order):
        if kids[i]:
            theta[i] = float(np.mean([theta[c] for c in kids[i]]))
    vl_depth = [tree.maxdist[i] for i in order if not kids[i]]
    dref = float(np.percentile(vl_depth, 80)) if vl_depth else 1.0
    dref = dref or (max(tree.maxdist[i] for i in order) or 1.0)
    # radius: sub-linear in divergence so deep short branches stay visible; clades deeper than dref reach the outer ring
    r = {i: min(1.0, (tree.dist[i] / dref) ** 0.5) for i in order}
    r_out = {i: min(1.0, (tree.maxdist[i] / dref) ** 0.5) for i in order}
    return order, kids, theta, half, r, r_out


def polar(r, th):
    return r * math.cos(th), r * math.sin(th)


def arc_pts(r, t0, t1, n=24):
    ts = np.linspace(t0, t1, n)
    return np.column_stack([r * np.cos(ts), r * np.sin(ts)])


# ------------------------------------------------------------------------------------------------ figure
def read_kv(path):
    d = {}
    if not os.path.exists(path):
        return d
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2 and f[0] != "quantity":
            d[f[0]] = f[1:]
    return d


def fnum(x, default=float("nan")):
    try:
        return float(x)
    except Exception:
        return default


def draw_tree(ax, tree, placement, samples, args):
    focus = {}
    for role in ("endogenous", "contaminant"):
        sub = placement[placement["role"] == role].sort_values("posterior_mass", ascending=False)
        found = []
        for _, row in sub.iterrows():
            lab = row["newick_label"] if "newick_label" in sub.columns else None
            i = find_node(tree, lab, row["name"])
            if i >= 0 and (row["posterior_mass"] >= 0.05 or not found):
                found.append((i, float(row["posterior_mass"])))
            if len(found) >= 3:
                break
        focus[role] = found
    if not focus["endogenous"] or not focus["contaminant"]:
        raise SystemExit("could not locate the placed nodes in the tree; are --tree and the ajvar run from the same graph?")
    fnodes = [focus["endogenous"][0][0], focus["contaminant"][0][0]]
    keep = build_view(tree, [i for v in focus.values() for i, _ in v])
    for i in list(keep):                   # expand each primary source one level so its sub-clades are visible
        pass
    order, kids, theta, half, r, r_out = layout(tree, keep, fnodes)

    e_node, c_node = fnodes
    anc_e, anc_c = set(tree.ancestors(e_node)), set(tree.ancestors(c_node))
    shared = anc_e & anc_c
    segs, cols, lws = [], [], []

    def style(child):
        if child in shared:
            return C_SHARED, 1.15
        if child in anc_e:
            return C_ENDO, 1.5
        if child in anc_c:
            return C_CONT, 1.5
        return C_EDGE, 0.45

    # faint rings for scale
    for rr in (0.25, 0.5, 0.75, 1.0):
        ax.plot(*arc_pts(rr, 0, 2 * math.pi, 180).T, color="#ececec", lw=0.4, zorder=0)

    for i in order:
        ch = kids[i]
        if not ch:
            continue
        ts = [theta[c] for c in ch]
        col, lw = (C_SHARED, 1.15) if (i in shared) else style(ch[0])
        a = arc_pts(r[i], min(ts), max(ts))
        arc_col = C_EDGE
        arc_lw = 0.45
        if i in anc_e and i in anc_c:
            arc_col, arc_lw = C_SHARED, 1.15
        # an arc belongs to the highlighted lineage only for the angular stretch between highlighted children
        ax.plot(a[:, 0], a[:, 1], color=arc_col, lw=arc_lw, zorder=1, solid_capstyle="round")
        for c in ch:
            c_col, c_lw = style(c)
            x0, y0 = polar(r[i], theta[c]); x1, y1 = polar(r[c], theta[c])
            ax.plot([x0, x1], [y0, y1], color=c_col, lw=c_lw, zorder=2 if c_col != C_EDGE else 1, solid_capstyle="round")
            if c in anc_e and c not in shared:     # redraw the arc stretch leading to a highlighted child in its color
                t_par = theta[i]
                st = arc_pts(r[i], min(t_par, theta[c]), max(t_par, theta[c]), 12)
                ax.plot(st[:, 0], st[:, 1], color=C_ENDO, lw=1.5, zorder=2)
            elif c in anc_c and c not in shared:
                t_par = theta[i]
                st = arc_pts(r[i], min(t_par, theta[c]), max(t_par, theta[c]), 12)
                ax.plot(st[:, 0], st[:, 1], color=C_CONT, lw=1.5, zorder=2)

    # collapsed wedges and tips
    labels_out = []
    for i in order:
        if kids[i]:
            continue
        t, hw = theta[i], half[i] * 0.92
        if tree.is_leaf[i]:
            x, y = polar(r[i], t)
            ax.plot([x], [y], marker="o", ms=1.6, color="#555555", mew=0, zorder=3)
            labels_out.append((i, t, 1.0 if r[i] < 1.0 else r[i], tree.clean(tree.name[i]), False))
        else:
            ro = max(r_out[i], r[i] + 0.04)
            xs = [polar(r[i], t)[0]] + list(arc_pts(ro, t - hw, t + hw, 10)[:, 0])
            ys = [polar(r[i], t)[1]] + list(arc_pts(ro, t - hw, t + hw, 10)[:, 1])
            ax.add_patch(Polygon(np.column_stack([xs, ys]), closed=True, fc=C_WEDGE, ec="#b5b5b5", lw=0.3, zorder=1))
            lab = tree.label(i)
            if not lab:
                anc, _ = tree.nearest_labeled_ancestor(tree.parent[i])
                lab = (anc + "*") if anc else ""
            labels_out.append((i, t, ro, f"{lab} ({tree.leaf_count[i]})".strip(), True))

    # outer labels: merge neighboring wedges/tips that carry the same clade name, then thin colliding labels
    items = sorted(labels_out, key=lambda z: z[1])
    groups = []
    for i, t, ro, text, is_wedge in items:
        m = re.match(r"^(.*?)\s*\((\d+)\)$", text)
        base, cnt = (m.group(1), int(m.group(2))) if m else (text, 1)
        if groups and groups[-1]["base"] == base and base and abs(t - groups[-1]["t_last"]) < math.radians(9):
            g = groups[-1]; g["ts"].append(t); g["cnt"] += cnt; g["t_last"] = t; g["wedge"] = g["wedge"] or is_wedge
        else:
            groups.append({"base": base, "ts": [t], "cnt": cnt, "t_last": t, "wedge": is_wedge})
    R_LAB = 1.045
    placed = []
    min_gap = math.radians(2.9)
    for g in sorted(groups, key=lambda g: (not g["wedge"], -g["cnt"])):
        t = float(np.mean(g["ts"]))
        text = f"{g['base']} ({g['cnt']})" if g["wedge"] else g["base"]
        if not g["base"]:
            continue
        if any(abs(((t - pt + math.pi) % (2 * math.pi)) - math.pi) < min_gap for pt in placed):
            continue
        placed.append(t)
        x, y = polar(R_LAB, t)
        ang = math.degrees(t)
        ha, rot = ("left", ang) if math.cos(t) >= 0 else ("right", ang + 180)
        ax.text(x, y, text, rotation=rot, rotation_mode="anchor", ha=ha, va="center", fontsize=5.2, color=C_TEXT, zorder=5)

    # posterior along the branch (heat-line) and markers for the primary sources
    def ridge(role, node, color):
        pcol = "endogenous_branch_position" if role == "endogenous" else "contaminant_branch_position"
        ncol = "endogenous_node" if role == "endogenous" else "contaminant_node"
        sub = samples
        if "endogenous_label" in samples.columns:
            lab = tree.name[node]
            sub = samples[samples[("endogenous_label" if role == "endogenous" else "contaminant_label")] == lab]
        bp = sub[pcol].values if len(sub) else np.array([0.5])
        p = tree.parent[node]
        if p < 0 or p not in theta or node not in theta:
            return
        # position 0 = parent end of the branch, 1 = the node itself
        hist, edges = np.histogram(bp, bins=24, range=(0, 1))
        hist = hist / max(1, hist.max())
        th = theta[node]
        for k in range(24):
            s0, s1 = edges[k], edges[k + 1]
            rr0 = r[p] + (r[node] - r[p]) * s0; rr1 = r[p] + (r[node] - r[p]) * s1
            x0, y0 = polar(rr0, th); x1, y1 = polar(rr1, th)
            ax.plot([x0, x1], [y0, y1], color=color, lw=4.2, alpha=0.08 + 0.85 * hist[k], zorder=4, solid_capstyle="butt")

    for role, node, color in (("endogenous", e_node, C_ENDO), ("contaminant", c_node, C_CONT)):
        ridge(role, node, color)
        x, y = polar(r[node], theta[node])
        ax.plot([x], [y], marker="o" if role == "endogenous" else "s", ms=5.2, mfc=color, mec="white", mew=0.7, zorder=6)

    ax.set_xlim(-1.62, 1.62); ax.set_ylim(-1.45, 1.55)
    ax.set_aspect("equal"); ax.axis("off")
    return focus, e_node, c_node


def source_description(tree, focus, role, args):
    node, mass = focus[role][0]
    if tree.is_leaf[node]:
        nm = tree.clean(tree.name[node])
        lab, anc = tree.nearest_labeled_ancestor(node)
        if lab and not is_haplogroup_name(lab):
            lab = None
        desc = f"{nm} (in {lab})" if (lab and lab != nm) else nm
    else:
        desc = tree.describe_node(node)
    return desc, mass


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prefix", required=True, help="ajvar output prefix (-o)")
    ap.add_argument("--tree", default=None, help="Newick tree (default: share/vgan/tmfiles/haps.treefile next to this script)")
    ap.add_argument("--out", default=None, help="figure prefix (default: <prefix>_tree)")
    ap.add_argument("--formats", default="pdf,png", help="comma-separated: pdf,png,svg")
    ap.add_argument("--width-mm", type=float, default=183.0, help="figure width (Nature: 89 single / 183 double column)")
    ap.add_argument("--kappa", type=float, default=0.02, help="modern/endogenous damage ratio used in the run")
    ap.add_argument("--truth-endogenous", default=None, help="known endogenous haplogroup/accession (benchmarks): drawn as an outline marker")
    ap.add_argument("--truth-contaminant", default=None)
    ap.add_argument("--title", default=None)
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    tree_path = args.tree or os.path.join(here, "..", "tmfiles", "haps.treefile")
    tree = Tree(tree_path)
    P = args.prefix
    placement = pd.read_csv(P + "_placement.tsv", sep="\t")
    samples = pd.read_csv(P + "_placement_samples.tsv", sep="\t")
    cont = read_kv(P + "_contamination.tsv")
    models = pd.read_csv(P + "_models.tsv", sep="\t") if os.path.exists(P + "_models.tsv") else None

    w_in = args.width_mm / 25.4
    fig = plt.figure(figsize=(w_in, w_in * 0.66), dpi=300)
    gs = fig.add_gridspec(3, 2, width_ratios=[1.45, 1.0], height_ratios=[0.85, 1.25, 1.1], left=0.015, right=0.985, top=0.885, bottom=0.075,
                          wspace=0.17, hspace=0.62)
    axT = fig.add_subplot(gs[:, 0])
    axM = fig.add_subplot(gs[0, 1])
    axP = fig.add_subplot(gs[1, 1])
    axD = fig.add_subplot(gs[2, 1])

    focus, e_node, c_node = draw_tree(axT, tree, placement, samples, args)
    e_desc, e_mass = source_description(tree, focus, "endogenous", args)
    c_desc, c_mass = source_description(tree, focus, "contaminant", args)

    # headline
    cr = cont.get("contamination_fraction_of_reads", ["nan", "nan", "nan"])
    cn = cont.get("contamination_fraction_of_nucleotides", ["nan", "nan", "nan"])
    fig.text(0.015, 0.965, args.title or os.path.basename(P), fontsize=8, fontweight="bold", color=C_TEXT, va="center")
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    xcur = 0.015
    for text, color, bold in (("Endogenous  ", C_ENDO, True), (f"{e_desc}  (p = {e_mass:.2f})", C_TEXT, False),
                               ("      Contaminant  ", C_CONT, True), (f"{c_desc}  (p = {c_mass:.2f})", C_TEXT, False)):
        t = fig.text(xcur, 0.922, text, fontsize=7.4, color=color, fontweight="bold" if bold else "normal", va="center")
        xcur = t.get_window_extent(rend).transformed(fig.transFigure.inverted()).x1
    # roles uncertain (ajvar's role check): say so in the headline, with the estimate under the swapped roles
    roles_uncertain = cont.get("roles_uncertain", ["no"])[0].startswith("yes")
    if roles_uncertain:
        co = cont.get("contamination_fraction_of_reads_other_role", ["nan", "nan", "nan"])
        fig.text(0.015, 0.893, f"ROLES UNCERTAIN \u2014 with the roles swapped: contamination {100 * fnum(co[0]):.0f}% of reads "
                 f"(95% CI {100 * fnum(co[1]):.0f}\u2013{100 * fnum(co[2]):.0f}%)", fontsize=6.6, color=C_CONT, fontweight="bold", va="center")

    # (B) mixture
    axM.set_title("Mixture", loc="left", fontweight="bold")
    qual = {"reads": cont.get("estimate_quality_reads", [""])[0], "nucleotides": cont.get("estimate_quality_nucleotides", [""])[0]}
    rows = [("reads", fnum(cr[0]), fnum(cr[1]), fnum(cr[2])), ("nucleotides", fnum(cn[0]), fnum(cn[1]), fnum(cn[2]))]
    for k, (nm, m, lo, hi) in enumerate(rows):
        y = 1.1 - 1.15 * k
        axM.barh(y, 1 - m, left=0, height=0.5, color=C_ENDO, lw=0)
        axM.barh(y, m, left=1 - m, height=0.5, color=C_CONT, lw=0)
        axM.plot([1 - hi, 1 - lo], [y, y], color="white", lw=1.6, solid_capstyle="butt", zorder=3)
        axM.plot([1 - hi, 1 - hi], [y - 0.16, y + 0.16], color="white", lw=1.0, zorder=3)
        axM.plot([1 - lo, 1 - lo], [y - 0.16, y + 0.16], color="white", lw=1.0, zorder=3)
        flag = "" if qual[nm] in ("", "detected", "not_detectable") else ("  [weak evidence: roles uncertain]" if roles_uncertain else "  [" + qual[nm].replace("_", " ") + ": indicative only]")
        axM.text(0.0, y - 0.36, f"contamination {100 * m:.0f}%  (95% CI {100 * lo:.0f}\u2013{100 * hi:.0f}%){flag}", fontsize=5.8, va="top", color=C_TEXT)
        axM.text(-0.02, y, nm, ha="right", va="center", fontsize=6)
    axM.set_xlim(0, 1); axM.set_ylim(-1.1, 1.55)
    axM.set_yticks([]); axM.spines["left"].set_visible(False)
    axM.set_xticks([0, 0.25, 0.5, 0.75, 1]); axM.set_xticklabels(["0", "25", "50", "75", "100"]); axM.set_xlabel("share of sample (%)  —  endogenous | contaminant")

    # (C) placement posterior
    axP.set_title("Placement posterior (top nodes)", loc="left", fontweight="bold")
    ypos, ylabs, ycols = [], [], []
    y = 0
    for role, color in (("endogenous", C_ENDO), ("contaminant", C_CONT)):
        sub = placement[placement["role"] == role].sort_values("posterior_mass", ascending=False)
        sub = sub[(sub["posterior_mass"] >= 0.02) | (sub.index == sub.index[0])].head(4) if len(sub) else sub
        for _, row in sub.iterrows():
            i = find_node(tree, row.get("newick_label", None), row["name"])
            text = tree.describe_node(i) if i >= 0 else str(row["name"])
            axP.barh(y, row["posterior_mass"], color=color, height=0.7, lw=0)
            ypos.append(y); ylabs.append(text if len(text) <= 21 else text[:20] + "\u2026"); ycols.append(color)
            y -= 1
        y -= 0.6
    axP.set_yticks(ypos); axP.set_yticklabels(ylabs)
    for t, c in zip(axP.get_yticklabels(), ycols):
        t.set_color(c)
    axP.set_xlim(0, 1); axP.set_xlabel("posterior probability")

    # (D) damage
    axD.set_title("Deamination (distance from read end)", loc="left", fontweight="bold")
    dpath = P + "_damage.tsv"
    if os.path.exists(dpath):
        dd = pd.read_csv(dpath, sep="\t", comment="#")
        lib = "single"
        hdr = open(dpath).readline()
        lib = "single" if "library=single" in hdr else "double"
        c3 = "3p_CT" if lib == "single" else "3p_GA"
        pi_e = 1.0 - fnum(cr[0], 0.5)
        scale = 1.0 / max(1e-3, pi_e + (1 - pi_e) * args.kappa)
        base = {}
        for line in open(dpath):
            if line.startswith("# ") and not line.startswith("# curve") and not line.startswith("# library"):
                f = line[2:].split("\t")
                base[f[0]] = fnum(f[1], 0.0)
        for curve, ls, lab in (("5p_CT", "o", "5′ C→T"), (c3, "s", "3′ " + ("G→A" if c3 == "3p_GA" else "C→T"))):
            sub = dd[dd["curve"] == curve]
            if sub.empty:
                continue
            b = base.get(curve, 0.0)
            xx = sub["distance"].values
            colr = "#222222" if curve == "5p_CT" else "#777777"
            axD.scatter(xx, sub["rate"].values, s=2.8 + 3.5 * np.log10(sub["n_ref"].clip(lower=1).values), marker=ls, color=colr, alpha=0.55, lw=0, label=f"{lab} observed")
            axD.plot(xx, sub["fitted"].values, color=colr, lw=0.9)
            axD.plot(xx, b + (sub["fitted"].values - b) * scale, color=C_ENDO, lw=0.9, ls="--" if curve == "5p_CT" else ":", label=f"{lab} inferred endogenous")
        axD.set_xlim(-0.5, 25); axD.set_xlabel("position from read end (bp)"); axD.set_ylabel("substitution rate")
        axD.legend(frameon=False, loc="upper right", ncol=1, handlelength=1.8)
    else:
        axD.axis("off")

    # model note + legend for the tree
    if models is not None and len(models) == 2:
        ll = models.sort_values("mixture_logL", ascending=False)
        note = f"Model {ll.iloc[0]['model']} preferred (ΔlogL = {ll.iloc[0]['mixture_logL'] - ll.iloc[1]['mixture_logL']:.1f}, weight {ll.iloc[0]['weight']:.2f})"
        fig.text(0.015, 0.035, note, fontsize=5.8, color="#444444", va="center")
    fig.text(0.015, 0.012, "Tree: wedges = collapsed clades (number of haplotypes); heat-lines = posterior position of each source along its branch.",
             fontsize=5.4, color="#666666", va="center")

    out = args.out or (P + "_tree")
    for ext in args.formats.split(","):
        ext = ext.strip()
        fig.savefig(f"{out}.{ext}", dpi=450 if ext == "png" else None, bbox_inches=None)
        print(f"wrote {out}.{ext}")


if __name__ == "__main__":
    main()
