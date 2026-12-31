"""Figures for the Wheat RNA-seq Set 2 customer report.

python3 report/make_figures.py            (run from the repo root, or pass the results folder)
python3 report/make_figures.py results_decoy

Writes PNGs to report/figures/.
"""

import csv
import json
import math
import os
import sys
import textwrap

import numpy as np
from scipy.cluster.hierarchy import dendrogram, linkage

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402

BLUE = "#257de0"
BLUE_LIGHT = "#a9cdf4"
ORANGE = "#f28e2b"
GRAY = "#b4b4b4"
GRAY_LIGHT = "#dcdcdc"
GRAY_DARK = "#8c8c8c"
TEXT = "#191919"
TEXT2 = "#666666"
RED = "#ec4647"

plt.rcParams.update({
    "font.family": "Helvetica", "font.size": 10.5, "text.color": TEXT, "axes.labelcolor": TEXT2,
    "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.edgecolor": "#cccccc",
    "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 150,
    "savefig.facecolor": "white", "figure.facecolor": "white",
})

GROUPS = [
    ("control", "Control", ["C1", "C2", "C4", "C8"]),
    ("heat", "Heat", ["H1", "H2", "H3", "H4"]),
    ("drought", "Drought", ["D1", "D4", "D6", "D8"]),
    ("salt", "Salt", ["S1", "S3", "S5", "S8"]),
    ("heat_drought", "Heat + drought", ["HD3", "HD4", "HD7", "HD8"]),
    ("salt_drought", "Salt + drought", ["SD1", "SD5", "SD6", "SD8"]),
    ("salt_heat", "Salt + heat", ["SH2", "SH3", "SH4", "SH8"]),
    ("salt_heat_drought", "Salt + heat + drought", ["SHD4", "SHD5", "SHD6", "SHD7"]),
]
CONTRASTS = [(k, n) for k, n, _ in GROUPS if k != "control"]
SINGLE = {"heat", "drought", "salt"}
NAME = dict(CONTRASTS)


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def title(ax, text, sub=None, pad=10):
    ax.set_title(text, loc="left", fontsize=12.5, fontweight="bold", pad=pad + (14 if sub else 0))
    if sub:
        ax.text(0, 1.0, sub, transform=ax.transAxes, fontsize=10, color=TEXT2, va="bottom", ha="left")


def short_id(gene):
    return gene.replace("gene:", "")


# 1. sample map (PCA) and sample distances ----------------------------------

COLOR = {k: (GRAY_DARK if k == "control" else (GRAY if k in SINGLE else BLUE)) for k, _, _ in GROUPS}
# combined stresses need to be told apart from each other, so they get distinct blues/orange markers
MARKER = {"control": "o", "heat": "^", "drought": "s", "salt": "D", "heat_drought": "^", "salt_drought": "s",
          "salt_heat": "D", "salt_heat_drought": "o"}
SAMPLE_GROUP = {s: k for k, _, ids in GROUPS for s in ids}


def load_vst(de):
    rows = read_csv(os.path.join(de, "counts_vst.csv"))
    samples = [c for c in rows[0].keys() if c != ""]
    mat = np.array([[float(r[c]) for c in samples] for r in rows])
    return samples, mat


def fig_pca(de, out, n_top=2000):
    samples, mat = load_vst(de)
    var = mat.var(axis=1)
    top = mat[np.argsort(var)[::-1][:n_top]]
    centred = top - top.mean(axis=1, keepdims=True)
    u, sv, vt = np.linalg.svd(centred, full_matrices=False)
    pcs = vt.T * sv
    expl = sv ** 2 / (sv ** 2).sum() * 100
    fig, ax = plt.subplots(figsize=(10, 6.2))
    for key, name, ids in GROUPS:
        idx = [samples.index(s) for s in ids]
        ax.scatter(pcs[idx, 0], pcs[idx, 1], s=70, color=COLOR[key], marker=MARKER[key], lw=0, label=name, zorder=3)
    # label placement: push labels away from each other on a simple grid of candidate offsets
    placed = []
    span = (pcs[:, 0].max() - pcs[:, 0].min(), pcs[:, 1].max() - pcs[:, 1].min())
    cand = [(1.2, 0.8), (1.2, -0.8), (-1.2, 0.8), (-1.2, -0.8), (0, 1.3), (0, -1.3), (2.2, 0), (-2.2, 0), (2.4, 1.6), (-2.4, 1.6),
            (2.4, -1.6), (-2.4, -1.6), (0, 2.6), (0, -2.6), (3.6, 0), (-3.6, 0), (3.2, 2.6), (-3.2, 2.6), (3.2, -2.6), (-3.2, -2.6)]
    step = (span[0] * 0.012, span[1] * 0.02)
    for i, s in enumerate(samples):
        x, y = pcs[i, 0], pcs[i, 1]
        for dx, dy in cand:
            lx, ly = x + dx * step[0], y + dy * step[1]
            if all(abs(lx - px) > span[0] * 0.055 or abs(ly - py) > span[1] * 0.06 for px, py in placed):
                break
        placed.append((lx, ly))
        ax.annotate(s, (x, y), (lx, ly), textcoords="data", fontsize=8.5, color=TEXT, ha="center", va="center",
                    arrowprops=dict(arrowstyle="-", color=GRAY, lw=0.6, shrinkA=0, shrinkB=4) if abs(dx) + abs(dy) > 2.5 else None)
    ax.axhline(0, color="#eeeeee", lw=0.8, zorder=0)
    ax.axvline(0, color="#eeeeee", lw=0.8, zorder=0)
    ax.set_xlabel("PC1: %.0f%% of the variation between samples" % expl[0])
    ax.set_ylabel("PC2: %.0f%% of the variation" % expl[1])
    ax.margins(0.12)
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=9.5, handletextpad=0.5, labelspacing=0.9)
    title(ax, "Sample map: salt + heat and triple-stress samples sit apart; most single-stress plants sit near the controls",
          "Top %s most variable genes after variance stabilisation. Each point is one plant." % "{:,}".format(n_top))
    fig.tight_layout()
    fig.savefig(os.path.join(out, "pca.png"))
    plt.close(fig)
    return expl[:3]


def fig_distances(de, out):
    samples, mat = load_vst(de)
    d = np.sqrt(((mat.T[:, None, :] - mat.T[None, :, :]) ** 2).sum(axis=2))
    iu = np.triu_indices(len(samples), 1)
    order = dendrogram(linkage(d[iu], method="average"), no_plot=True)["leaves"]
    d = d[np.ix_(order, order)]
    names = [samples[i] for i in order]
    cmap = LinearSegmentedColormap.from_list("seq", ["#0b3d7a", BLUE, "#dbe9f9", "#ffffff"])
    fig = plt.figure(figsize=(10, 9.2))
    gs = fig.add_gridspec(2, 3, width_ratios=[0.25, 10, 0.4], height_ratios=[0.25, 10], wspace=0.04, hspace=0.04,
                          left=0.09, right=0.9, top=0.86, bottom=0.11)
    ax = fig.add_subplot(gs[1, 1])
    im = ax.imshow(d, cmap=cmap, interpolation="nearest", aspect="auto")
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(names, rotation=90, fontsize=9, color=TEXT)
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    strip = np.array([[matplotlib.colors.to_rgb(COLOR[SAMPLE_GROUP[n]]) for n in names]])
    axl = fig.add_subplot(gs[1, 0])
    axl.imshow(strip.transpose(1, 0, 2), aspect="auto", interpolation="nearest")
    axl.set_xticks([])
    axl.set_yticks(range(len(names)))
    axl.set_yticklabels(names, fontsize=9, color=TEXT)
    axl.tick_params(length=0, pad=6)
    axt = fig.add_subplot(gs[0, 1])
    axt.imshow(strip, aspect="auto", interpolation="nearest")
    axt.set_xticks([])
    axt.set_yticks([])
    for a in (axl, axt):
        for sp in a.spines.values():
            sp.set_visible(False)
    cax = fig.add_subplot(gs[1, 2])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("distance between samples (0 = identical)", fontsize=9.5, color=TEXT2)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=8.5)
    handles = [matplotlib.patches.Patch(color=c, label=l) for c, l in ((GRAY_DARK, "control"), (GRAY, "single stress"), (BLUE, "combined stress"))]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.09, 0.915), frameon=False, ncol=3, fontsize=9.5,
               handlelength=1.2, columnspacing=1.5)
    fig.text(0.09, 0.975, "Three controls and most heat + drought and triple-stress plants group with their replicates",
             fontsize=12.5, fontweight="bold", va="top")
    fig.text(0.09, 0.945, "Euclidean distance on variance-stabilised counts, rows and columns ordered by average-linkage clustering. "
             "Dark = similar, pale = different.", fontsize=10, color=TEXT2, va="top")
    fig.savefig(os.path.join(out, "sample_distances.png"))
    plt.close(fig)
    return names


# 2. mapping rate -----------------------------------------------------------

def fig_mapping(res, out):
    samples, rates, reads, colors = [], [], [], []
    for i, (key, name, ids) in enumerate(GROUPS):
        for s in ids:
            with open(os.path.join(res, "salmon", s, "aux_info", "meta_info.json")) as f:
                m = json.load(f)
            samples.append(s)
            rates.append(m["percent_mapped"])
            reads.append(m["num_processed"])
            colors.append(GRAY_DARK if key == "control" else (GRAY if key in SINGLE else BLUE))
    x = [i + (i // 4) * 0.8 for i in range(len(samples))]
    fig, ax = plt.subplots(figsize=(10, 4.6))
    ax.bar(x, rates, width=0.8, color=colors, lw=0)
    ax.axhline(70, color=ORANGE, ls=(0, (4, 3)), lw=1.2, zorder=3)
    ax.text(x[-1] + 0.7, 70, "70% reference", color=ORANGE, ha="right", va="center", fontsize=9.5,
            bbox=dict(facecolor="white", edgecolor="none", pad=2.5))
    ax.set_xticks(x)
    ax.set_xticklabels(samples, fontsize=8.5, rotation=90)
    ax.tick_params(axis="x", length=0)
    for i, (key, name, ids) in enumerate(GROUPS):
        xs = x[i * 4:(i + 1) * 4]
        ax.text(sum(xs) / 4, -16, name.replace(" + ", " +\n"), ha="center", va="top", fontsize=9, color=TEXT2, linespacing=1.2)
    ax.set_ylim(0, 100)
    ax.set_xlim(x[0] - 0.7, x[-1] + 0.7)
    ax.set_ylabel("reads matched to a gene (%)")
    lo, hi = min(reads) / 1e6, max(reads) / 1e6
    title(ax, "All %d samples map well: %.0f–%.0f%% of reads matched to a gene" % (len(samples), min(rates), max(rates)),
          "%.0f to %.0f million read pairs per sample. Grey = single stress, blue = combined stress, dark grey = control." % (lo, hi))
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.26)
    fig.savefig(os.path.join(out, "mapping_rate.png"))
    plt.close(fig)
    return len(samples), min(rates), max(rates), lo, hi


# 3. DE counts --------------------------------------------------------------

def fig_de_counts(de, out):
    rows = {r["contrast"].replace("_vs_control", ""): (int(r["up"]), int(r["down"])) for r in read_csv(os.path.join(de, "de_summary.csv"))}
    order = sorted(rows, key=lambda k: sum(rows[k]))
    fig, ax = plt.subplots(figsize=(10, 4.8))
    for i, k in enumerate(order):
        up, down = rows[k]
        dark, light = (BLUE, BLUE_LIGHT) if k not in SINGLE else (GRAY_DARK, GRAY_LIGHT)
        ax.barh(i, up, color=dark, height=0.62, lw=0)
        ax.barh(i, down, left=up, color=light, height=0.62, lw=0)
        if up >= 450 and down >= 450:
            ax.text(up / 2, i, "{:,} up".format(up), va="center", ha="center", fontsize=9, color="white")
            ax.text(up + down / 2, i, "{:,} down".format(down), va="center", ha="center", fontsize=9, color=TEXT)
            ax.text(up + down + 60, i, "{:,}".format(up + down), va="center", fontsize=10.5, color=TEXT)
        else:
            ax.text(up + down + 60, i, "{:,}".format(up + down), va="center", fontsize=10.5, color=TEXT)
            ax.text(up + down + 60 + 70 * len("{:,}".format(up + down)), i, "({:,} up, {:,} down)".format(up, down),
                    va="center", fontsize=9.5, color=TEXT2)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([NAME[k] for k in order], fontsize=10.5, color=TEXT)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, max(sum(v) for v in rows.values()) * 1.12)
    ax.set_xlabel("genes changed versus control (dark = up, light = down)")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "{:,.0f}".format(v)))
    title(ax, "Salt + heat and all three stresses change far more genes than any other treatment",
          "Grey = single stress, blue = two or three stresses together. Adjusted p < 0.05 and at least 2-fold (unshrunk estimate).")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "de_counts.png"))
    plt.close(fig)
    return {k: rows[k] for k in order}


# 4. volcano ----------------------------------------------------------------

def fig_volcano(res, de, out):
    rows = read_csv(os.path.join(de, "de_heat_vs_control.csv"))
    desc = {r["gene"]: r["description (Ensembl/NCBI)"] for r in read_csv(os.path.join(res, "analysis", "top_genes_annotated.csv"))
            if r["contrast"] == "heat_vs_control"}
    pts = []
    for r in rows:
        if r["padj"] in ("NA", ""):
            continue
        x = max(-10, min(10, float(r["log2FoldChange_shrunk"])))
        y = -math.log10(max(float(r["padj"]), 1e-300))
        pts.append((r["gene"], x, y, r["significant"] == "TRUE"))
    fig, ax = plt.subplots(figsize=(10, 6))
    ns = [(x, y) for _, x, y, s in pts if not s]
    up = [(x, y) for _, x, y, s in pts if s and x > 0]
    dn = [(x, y) for _, x, y, s in pts if s and x < 0]
    ax.scatter(*zip(*ns), s=6, color=GRAY_LIGHT, lw=0, zorder=1)
    ax.scatter(*zip(*dn), s=10, color=BLUE, lw=0, zorder=2, alpha=0.8)
    ax.scatter(*zip(*up), s=10, color=RED, lw=0, zorder=2, alpha=0.8)
    ax.axhline(-math.log10(0.05), color=GRAY_DARK, ls=(0, (4, 3)), lw=1)
    ax.text(10, -math.log10(0.05) + 1, "adjusted p = 0.05", ha="right", va="bottom", fontsize=9, color=TEXT2)
    ax.axvline(0, color=GRAY_DARK, lw=0.8)
    # label the five most significant genes
    top = sorted([p for p in pts if p[3]], key=lambda p: -p[2])[:5]
    ymax = max(y for _, _, y, _ in pts) * 1.1
    slots = [ymax * (0.92 - 0.1 * i) for i in range(len(top))]
    labelled = []
    for (g, x, y, _), ys in zip(top, slots):
        d = desc.get(short_id(g), "")
        label = d if d else short_id(g) + " (no description)"
        if len(label) > 40:
            label = label[:38].rstrip(" ,") + "…"
        ax.annotate(label, (x, y), xytext=(-9.8, ys), textcoords="data", fontsize=9.5, color=TEXT, ha="left", va="center",
                    bbox=dict(facecolor="white", edgecolor="none", pad=1.5),
                    arrowprops=dict(arrowstyle="-", color=GRAY_DARK, lw=0.8, shrinkA=0, shrinkB=3,
                                    relpos=(1, 0.5)))
        labelled.append((short_id(g), x, y, label))
    ax.set_xlim(-10.5, 10.5)
    ax.set_ylim(0, ymax)
    ax.set_xlabel("change in expression (shrunk log2 fold change, heat vs control; values beyond ±10 clipped)")
    ax.set_ylabel("strength of evidence  (−log10 adjusted p)")
    title(ax, "Heat vs control: %d genes up (red), %d genes down (blue)" % (len(up), len(dn)),
          "Each dot is one gene. Grey = no significant change. Labels: the five genes with the strongest evidence (smallest adjusted p).")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "volcano_heat.png"))
    plt.close(fig)
    return len(up), len(dn), len(ns), labelled


# 5. GO dot plot ------------------------------------------------------------

def wrap(term, width=30):
    return "\n".join(textwrap.wrap(term, width))


def fig_go(de, out, n_up=8, n_down=5):
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 7.6))
    summary = {}
    for ax, key in zip(axes, ["heat", "drought", "salt"]):
        terms = []
        for direction, n in (("up", n_up), ("down", n_down)):
            rows = [r for r in read_csv(os.path.join(de, "go_enrichment", "go_%s_vs_control_%s.csv" % (key, direction)))
                    if r["namespace"] == "biological_process" and float(r["padj"]) < 0.05]
            rows.sort(key=lambda r: float(r["padj"]))
            for r in rows[:n]:
                terms.append((direction, r["term"], float(r["fold_enrichment"]), int(r["genes_in_set"])))
        summary[key] = terms
        y = list(range(len(terms)))[::-1]
        for yi, (direction, term, fe, n_genes) in zip(y, terms):
            ax.scatter(fe, yi, s=18 + n_genes * 3.2, color=ORANGE if direction == "up" else BLUE, alpha=0.85, lw=0, zorder=3)
        ax.set_yticks(y)
        ax.set_yticklabels([wrap(t) for _, t, _, _ in terms], fontsize=8.5, color=TEXT, linespacing=0.95)
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(-0.7, len(terms) - 0.3)
        n_up_here = sum(1 for d, *_ in terms if d == "up")
        if n_up_here < len(terms):
            ax.axhline(len(terms) - n_up_here - 0.5, color=GRAY, lw=0.8, ls=(0, (3, 3)))
        ax.set_xscale("log")
        ax.set_xlim(1.5, 160)
        ax.set_xticks([2, 10, 50])
        ax.set_xticklabels(["2×", "10×", "50×"], fontsize=9)
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.grid(axis="x", color="#eeeeee", lw=0.8, zorder=0)
        ax.set_xlabel("fold enrichment", fontsize=9.5)
        ax.set_title(NAME[key], loc="left", fontsize=12, fontweight="bold", pad=8)
    for size, label in ((10, "10 genes"), (40, "40 genes"), (80, "80 genes")):
        axes[2].scatter([], [], s=18 + size * 3.2, color=GRAY, lw=0, label=label)
    axes[2].scatter([], [], s=60, color=ORANGE, lw=0, label="among up genes")
    axes[2].scatter([], [], s=60, color=BLUE, lw=0, label="among down genes")
    axes[2].legend(loc="lower right", bbox_to_anchor=(1.02, -0.17), frameon=False, fontsize=8.8, ncol=5,
                   handletextpad=0.4, columnspacing=1.0, labelspacing=0.9, borderaxespad=0)
    fig.suptitle("Each single stress switches on its own programme: protein folding, abscisic acid, lignin and proline", x=0.01, y=0.995, ha="left", va="top", fontsize=12.5, fontweight="bold")
    fig.text(0.01, 0.962, "Top 8 biological processes enriched among up genes (orange) and top 5 among down genes (blue), "
             "ranked by adjusted p.\nDot size = genes in the set; x axis is log-scaled.", fontsize=10, color=TEXT2, va="top",
             linespacing=1.4)
    fig.tight_layout(rect=(0, 0.04, 1, 0.90), w_pad=1.5)
    fig.savefig(os.path.join(out, "go_dotplot.png"))
    plt.close(fig)
    return summary


# 6. core genes heatmap -----------------------------------------------------

def fig_core_heatmap(de, out):
    allrows = read_csv(os.path.join(de, "core_stress_genes.csv"))
    rows = [r for r in allrows if r["detected_in_most_plants"] == "yes"]
    n_excl = len(allrows) - len(rows)
    rows.sort(key=lambda r: -float(r["mean_log2FC"]))
    keys = [k for k, _ in CONTRASTS]
    data = [[max(-6, min(6, float(r["log2FC_" + k]))) for k in keys] for r in rows]
    labels = []
    for r in rows:
        d = r["description"].strip()
        lab = d if d else short_id(r["gene"])
        if len(lab) > 44:
            lab = lab[:42].rstrip(" ,") + "…"
        labels.append(lab)
    cmap = LinearSegmentedColormap.from_list("div", [BLUE, "#ffffff", RED])
    fig, ax = plt.subplots(figsize=(10, 11.5))
    im = ax.imshow(data, cmap=cmap, norm=TwoSlopeNorm(vmin=-6, vcenter=0, vmax=6), aspect="auto", interpolation="nearest")
    ax.set_xticks(range(len(keys)))
    ax.set_xticklabels([NAME[k].replace(" + ", " +\n") for k in keys], fontsize=9.5, color=TEXT, linespacing=1.2)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(labels, fontsize=8.8, color=TEXT)
    ax.tick_params(length=0)
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(False)
    ax.set_xticks([i - 0.5 for i in range(1, len(keys))], minor=True)
    ax.set_yticks([i - 0.5 for i in range(1, len(rows))], minor=True)
    ax.grid(which="minor", color="white", lw=1.2)
    ax.tick_params(which="minor", length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02, shrink=0.35, anchor=(0, 1.0))
    cb.set_label("shrunk log2 fold change vs control\n(red = up, blue = down; clipped at ±6)", fontsize=9, color=TEXT2)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=8.5)
    n_up = sum(1 for r in rows if float(r["mean_log2FC"]) > 0)
    fig.suptitle("%d genes respond to every stress: %d always up, %d always down" % (len(rows), n_up, len(rows) - n_up),
                 x=0.01, ha="left", fontsize=12.5, fontweight="bold", y=0.985)
    fig.text(0.01, 0.962, "Rows ordered by the mean change across the seven treatments. Gene ID shown where no description is available.\n"
             "%d further genes were left out because in at least one treatment their change rests on one or two plants (fewer than 3 plants with 10 or more reads)." % n_excl,
             fontsize=10, color=TEXT2, va="top", linespacing=1.4)
    fig.tight_layout(rect=(0, 0, 1, 0.935))
    fig.savefig(os.path.join(out, "core_genes_heatmap.png"))
    plt.close(fig)
    return len(rows), n_up, sum(1 for r in rows if r["description"].strip())


# 7. shared vs specific -----------------------------------------------------

def fig_shared(de, out):
    sets = {k: {r["gene"] for r in read_csv(os.path.join(de, "de_%s_vs_control_significant.csv" % k))} for k, _ in CONTRASTS}
    result = {}
    for k, genes in sets.items():
        others = set().union(*(v for kk, v in sets.items() if kk != k))
        only = len(genes - others)
        result[k] = (only, len(genes) - only)
    order = sorted(result, key=lambda k: sum(result[k]))
    fig, ax = plt.subplots(figsize=(10, 4.8))
    for i, k in enumerate(order):
        only, shared = result[k]
        ax.barh(i, shared, color=GRAY, height=0.62, lw=0)
        ax.barh(i, only, left=shared, color=BLUE if k not in SINGLE else GRAY_DARK, height=0.62, lw=0)
        pct = "{:.0f}% shared".format(100 * shared / (shared + only))
        ax.text(shared / 2, i, "{:,} shared".format(shared), va="center", ha="center", fontsize=9, color=TEXT)
        if only >= 450:
            ax.text(shared + only / 2, i, "{:,} only here".format(only), va="center", ha="center", fontsize=9, color="white")
            ax.text(shared + only + 60, i, pct, va="center", fontsize=9.5, color=TEXT2)
        else:
            ax.text(shared + only + 60, i, "{:,} only here  ({})".format(only, pct), va="center", fontsize=9.5, color=TEXT)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([NAME[k] for k in order], fontsize=10.5, color=TEXT)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, max(sum(v) for v in result.values()) * 1.2)
    ax.set_xlabel("genes changed versus control")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: "{:,.0f}".format(v)))
    title(ax, "Most changed genes are shared with at least one other treatment",
          "Light grey = also changed in another treatment; dark grey / blue = changed only in this treatment.")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "shared_vs_specific.png"))
    plt.close(fig)
    return {k: result[k] for k in order}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    res = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(here, "..", "results_decoy")
    de = os.path.join(res, "deseq2_salmon")
    out = os.path.join(here, "figures")
    os.makedirs(out, exist_ok=True)
    print("pca % variance:", fig_pca(de, out))
    print("distance order:", fig_distances(de, out))
    print("mapping:", fig_mapping(res, out))
    print("de counts:", fig_de_counts(de, out))
    print("volcano heat:", fig_volcano(res, de, out))
    for k, v in fig_go(de, out).items():
        print("GO", k, [(d, t, fe, n) for d, t, fe, n in v])
    print("core heatmap (genes, up, with description):", fig_core_heatmap(de, out))
    print("shared vs specific (only, shared):", fig_shared(de, out))
    print("figures in", out)
