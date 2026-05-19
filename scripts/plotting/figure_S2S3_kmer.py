#!/usr/bin/env python3
"""
figure_S2S3_kmer.py — Genome-wide FSK / MSK density, 4 stacked panels.

Panel labels embedded in left-aligned titles: guaranteed visible.
No stars, no chromosome-name annotations.
"""

import re
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patches as mpatches
from pathlib import Path

matplotlib.use("Agg")

BASE = Path(__file__).resolve().parent.parent.parent
CHRDIR  = BASE / "chr_sizes"
KMERDIR = BASE / "kmer_pipeline/windows"
OUT     = BASE / "plots/supplementary"

FSK_COL  = "#1f77b4"
MSK_COL  = "#ff7f0e"
DASH_COL = "#aaaaaa"

FIG_W, FIG_H = 11, 11
DPI   = 300
DOT_S = 5
ALPHA = 0.55
REFS  = ["FH1", "FH2", "MH1", "MH2"]
PANEL = ["(A)", "(B)", "(C)", "(D)"]


def build_layout(ref):
    df = pd.read_csv(CHRDIR / f"{ref}_chr_lengths.tsv", sep="\t")
    placed = df[df["CHROM"].str.contains(r"_chr_\d+$", regex=True)].copy()
    placed["_n"] = placed["CHROM"].str.extract(r"(\d+)$").astype(int)
    placed = placed.sort_values("_n").reset_index(drop=True)
    offsets, lengths = {}, {}
    off = 0
    for _, row in placed.iterrows():
        offsets[row["CHROM"]] = off
        lengths[row["CHROM"]] = row["length_bp"]
        off += row["length_bp"]
    return offsets, list(placed["CHROM"]), lengths


def short_chrom(full):
    m = re.search(r"chr_(\d+)$", full)
    return f"chr{int(m.group(1)):02d}" if m else full


def draw_panel(ax, nz_df, color, offsets, chroms, lengths,
               ref, sex_spec, panel_label, show_xlabel):
    total_bp = sum(lengths[c] for c in chroms)

    # Dashed chromosome boundaries
    for ch in chroms[1:]:
        ax.axvline(offsets[ch] / 1e6, color=DASH_COL,
                   lw=0.6, ls="--", alpha=0.45, zorder=1)

    if not nz_df.empty:
        ax.scatter(nz_df["global_x"] / 1e6, nz_df["count"],
                   c=color, s=DOT_S, alpha=ALPHA,
                   linewidths=0, rasterized=True, zorder=2)
        ymax = nz_df["count"].max()
        ax.set_yscale("log")
        ax.set_ylim(0.7, ymax * 3)
        ax.yaxis.set_major_formatter(ticker.ScalarFormatter())
        ax.yaxis.set_major_locator(ticker.LogLocator(base=10, numticks=5))
        ax.yaxis.set_minor_locator(ticker.NullLocator())
    else:
        ax.text(0.5, 0.5, "No signal", transform=ax.transAxes,
                ha="center", va="center", fontsize=9, color="grey")

    # X-axis
    tick_pos    = [(offsets[c] + lengths[c] / 2) / 1e6 for c in chroms]
    tick_labels = [short_chrom(c) for c in chroms]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels(tick_labels, rotation=45, ha="right", fontsize=6.5)
    ax.set_xlim(-total_bp * 0.005 / 1e6, total_bp * 1.005 / 1e6)
    if show_xlabel:
        ax.set_xlabel("Chromosomal position (Mb)", fontsize=8, labelpad=3)

    # Panel label embedded left-aligned in title — guaranteed visible
    ax.set_title(f"{panel_label}  {ref} — {sex_spec}",
                 fontsize=9, fontweight="bold", loc="left", pad=5)

    ax.set_ylabel("K-mer hits per 25 kb\n(log scale)", fontsize=7.5, labelpad=3)
    ax.tick_params(axis="y", labelsize=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", which="major", linewidth=0.4, alpha=0.5, zorder=1)


def make_figure(sex_spec):
    color   = FSK_COL if sex_spec == "FSK" else MSK_COL
    tag     = "S2"    if sex_spec == "FSK" else "S3"
    kw_long = "female-specific" if sex_spec == "FSK" else "male-specific"

    fig, axes = plt.subplots(4, 1, figsize=(FIG_W, FIG_H))
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(hspace=0.85, left=0.11, right=0.97,
                        top=0.94, bottom=0.08)

    fig.suptitle(
        f"Genome-wide {kw_long} k-mer ({sex_spec}) alignment density",
        fontsize=11, fontweight="bold", y=0.99
    )

    for row, ref in enumerate(REFS):
        ax = axes[row]
        offsets, chroms, lengths = build_layout(ref)
        chrom_set = set(chroms)
        bed = pd.read_csv(KMERDIR / f"genome.{sex_spec}_density.{ref}.bed",
                          sep="\t", header=None,
                          names=["chrom", "start", "end", "count"])
        nz  = bed[(bed["chrom"].isin(chrom_set)) & (bed["count"] > 0)].copy()
        nz["global_x"] = nz["chrom"].map(offsets) + (nz["start"] + nz["end"]) / 2
        draw_panel(ax, nz, color, offsets, chroms, lengths,
                   ref=ref, sex_spec=sex_spec,
                   panel_label=PANEL[row],
                   show_xlabel=(row == 3))

    # Small colour legend outside bottom-right
    handle = mpatches.Patch(color=color,
                            label=f"{sex_spec}: k=31, 25 kb/5 kb windows")
    fig.legend(handles=[handle], loc="lower right",
               bbox_to_anchor=(0.97, 0.02), fontsize=8,
               frameon=True, framealpha=0.92, edgecolor="#cccccc")

    for ext in ("pdf", "png"):
        p = OUT / f"figure_{tag}_kmer_{sex_spec}.{ext}"
        fig.savefig(p, dpi=DPI, bbox_inches="tight")
        print(f"Saved: {p}")
    plt.close(fig)


if __name__ == "__main__":
    make_figure("FSK")
    make_figure("MSK")
