#!/usr/bin/env python3
"""
K-mer Manhattan-style plots — revised.

Outputs (A4 portrait, 8×11 in, 300 DPI):
  plots/kmer_FSK_manhattan.{png,pdf}  — female-specific k-mers, 4 references
  plots/kmer_MSK_manhattan.{png,pdf}  — male-specific k-mers, 4 references

Each figure: 4 stacked panels (FH1/FH2/MH1/MH2 top→bottom), single column.
Y-axis: log₁₀ scale (k-mer hits per 25 kb window). Resolves the chr08 FSK
peak compression that obscures all other signal on a linear scale.

Fixes vs first pass:
  1. Position labels use local chromosome Mb (not cumulative).
  2. Top-5 windows within 100 kb merged into one clustered annotation.
  3. Log₁₀ y-axis.
  4. Split into FSK-only and MSK-only figures (4 stacked panels each).
  5. figsize=(8, 11) for A4 portrait.
  6. Consistent panel titles: "Reference — Sex specificity — Stringency".
"""

import re
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from pathlib import Path

matplotlib.use("Agg")

BASE = Path(__file__).resolve().parent.parent.parent
CHRDIR  = BASE / "chr_sizes"
KMERDIR = BASE / "kmer_pipeline" / "windows"
OUTDIR  = BASE / "plots"

FSK_COL = "#004C97"
MSK_COL = "#B35900"
SHADE   = "#EBEBEB"

FIG_W, FIG_H = 8, 11
DPI     = 300
DOT_S   = 5
HI_S    = 60
ALPHA   = 0.55
TOP_N   = 5
CLUSTER_DIST_BP = 100_000


def build_layout(ref: str):
    df = pd.read_csv(CHRDIR / f"{ref}_chr_lengths.tsv", sep="\t")
    placed = df[df["CHROM"].str.contains(r"_chr_\d+$", regex=True)].copy()
    placed["_n"] = placed["CHROM"].str.extract(r"(\d+)$").astype(int)
    placed = placed.sort_values("_n").reset_index(drop=True)
    offsets, lengths = {}, {}
    offset = 0
    for _, row in placed.iterrows():
        offsets[row["CHROM"]] = offset
        lengths[row["CHROM"]] = row["length_bp"]
        offset += row["length_bp"]
    return offsets, list(placed["CHROM"]), lengths, offset


def short_chrom(full: str) -> str:
    m = re.search(r"chr_(\d+)$", full)
    return f"chr{int(m.group(1)):02d}" if m else full


def cluster_top(df, top_n: int, cluster_dist: int, offsets: dict):
    """Cluster top-N windows within cluster_dist bp; return list of cluster dicts."""
    if df.empty:
        return []
    top = (df.nlargest(top_n, "count")
             .sort_values(["chrom", "global_x"])
             .reset_index(drop=True))
    clusters = []
    used = [False] * len(top)
    for i in range(len(top)):
        if used[i]:
            continue
        group = [i]
        for j in range(i + 1, len(top)):
            if (used[j] or
                    top.at[j, "chrom"] != top.at[i, "chrom"] or
                    (top.at[j, "global_x"] - top.at[group[-1], "global_x"]) > cluster_dist):
                continue
            group.append(j)
            used[j] = True
        used[i] = True
        sub  = top.loc[group]
        peak = sub.loc[sub["count"].idxmax()]
        clusters.append({
            "chrom":        peak["chrom"],
            "global_x":     peak["global_x"],
            "local_x":      peak["global_x"] - offsets[peak["chrom"]],
            "count":        peak["count"],
            "n_in_cluster": len(group),
        })
    return clusters


def draw_panel(ax, nz_df, color, offsets, chroms, lengths, title: str):
    """Draw one k-mer Manhattan panel with log y-axis."""
    # Alternating shading
    for i, ch in enumerate(chroms):
        x0 = offsets[ch] / 1e6
        x1 = (offsets[ch] + lengths[ch]) / 1e6
        if i % 2 == 0:
            ax.axvspan(x0, x1, color=SHADE, zorder=0, linewidth=0)

    if nz_df.empty:
        ax.set_title(title, fontsize=9, pad=3)
        ax.text(0.5, 0.5, "No signal", transform=ax.transAxes,
                ha="center", va="center", fontsize=9, color="grey")
        return

    ax.scatter(nz_df["global_x"] / 1e6, nz_df["count"],
               c=color, s=DOT_S, alpha=ALPHA, linewidths=0,
               rasterized=True, zorder=2)

    # Highlight + annotate clusters with staggered y-offsets to avoid overlap
    clust = cluster_top(nz_df, TOP_N, CLUSTER_DIST_BP, offsets)
    # Sort by x so staggering is consistent left-to-right
    clust_sorted = sorted(clust, key=lambda c: c["global_x"])
    y_offsets_pts = [8, 20, 34, 8, 20]   # cycle through for up to 5 labels
    for ci, c in enumerate(clust_sorted):
        ax.scatter(c["global_x"] / 1e6, c["count"],
                   c=color, s=HI_S, marker="*", zorder=5,
                   linewidths=0.4, edgecolors="white")
        local_mb = c["local_x"] / 1e6
        n_str    = (f"\n({c['n_in_cluster']} windows)"
                    if c["n_in_cluster"] > 1 else "")
        yoff = y_offsets_pts[ci % len(y_offsets_pts)]
        ax.annotate(f"{short_chrom(c['chrom'])}\n~{local_mb:.1f} Mb{n_str}",
                    xy=(c["global_x"] / 1e6, c["count"]),
                    xytext=(0, yoff), textcoords="offset points",
                    ha="center", va="bottom", fontsize=5,
                    color=color, fontweight="bold", zorder=6,
                    arrowprops=dict(arrowstyle="-", color=color,
                                    lw=0.5) if yoff > 10 else None)

    # Log y-axis
    ymax = nz_df["count"].max()
    ax.set_yscale("log")
    ax.set_ylim(0.7, ymax * 3)
    ax.yaxis.set_major_formatter(ticker.ScalarFormatter())
    ax.yaxis.set_major_locator(ticker.LogLocator(base=10, numticks=5))
    ax.yaxis.set_minor_locator(ticker.NullLocator())

    # X-axis
    tick_pos    = [(offsets[c] + lengths[c] / 2) / 1e6 for c in chroms]
    tick_labels = [short_chrom(c) for c in chroms]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels(tick_labels, rotation=45, ha="right", fontsize=6.5)
    total_bp = sum(lengths[c] for c in chroms)
    ax.set_xlim(-total_bp * 0.005 / 1e6, total_bp * 1.005 / 1e6)

    ax.set_title(title, fontsize=9, pad=3)
    ax.set_ylabel("K-mer hits\nper 25 kb window\n(log scale)", fontsize=7.5)
    ax.tick_params(axis="y", labelsize=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", which="major", linewidth=0.4, alpha=0.5, zorder=1)


def make_kmer_figure(sex_spec: str):
    """sex_spec: 'FSK' or 'MSK'"""
    assert sex_spec in ("FSK", "MSK")
    color    = FSK_COL if sex_spec == "FSK" else MSK_COL
    sex_full = "female-specific k-mers (FSK)" if sex_spec == "FSK" \
               else "male-specific k-mers (MSK)"
    refs     = ["FH1", "FH2", "MH1", "MH2"]

    fig, axes = plt.subplots(4, 1, figsize=(FIG_W, FIG_H))
    plt.subplots_adjust(hspace=0.72, left=0.13, right=0.97,
                        top=0.93, bottom=0.06)

    fig.suptitle(
        f"Genome-wide density of {sex_full} per 25 kb window\n"
        "Placed chromosomes only (chr01–chr13). "
        "Y-axis: log scale. Stars = top 5 windows per panel (clustered within 100 kb).\n"
        "25 kb windows with 5 kb step; neighbouring counts are spatially auto-correlated "
        "(a single k-mer alignment falls into up to 5 overlapping windows).",
        fontsize=8, y=0.99
    )

    for row, ref in enumerate(refs):
        ax = axes[row]
        offsets, chroms, lengths, total_bp = build_layout(ref)
        chrom_set = set(chroms)

        fname = f"genome.{sex_spec}_density.{ref}.bed"
        bed   = pd.read_csv(KMERDIR / fname, sep="\t", header=None,
                            names=["chrom","start","end","count"])
        nz    = bed[(bed["chrom"].isin(chrom_set)) & (bed["count"] > 0)].copy()
        nz["global_x"] = nz["chrom"].map(offsets) + (nz["start"] + nz["end"]) / 2

        panel_title = f"{ref} — {sex_spec}"
        draw_panel(ax, nz, color, offsets, chroms, lengths, panel_title)

        if row < 3:
            ax.set_xlabel("")
        else:
            ax.set_xlabel("Chromosomal position (Mb)", fontsize=8)

    for fmt in ("png", "pdf"):
        path = OUTDIR / f"kmer_{sex_spec}_manhattan.{fmt}"
        fig.savefig(path, dpi=DPI, bbox_inches="tight")
        print(f"  Saved: {path}")
    plt.close(fig)


if __name__ == "__main__":
    print("Plotting k-mer Manhattan — FSK …")
    make_kmer_figure("FSK")
    print("Plotting k-mer Manhattan — MSK …")
    make_kmer_figure("MSK")
    print("Done.")
