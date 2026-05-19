#!/usr/bin/env python3
"""
figure_S7_density_genome.py — Genome-wide gene + TE density, 4×1 stacked panels.

Overlap fixes vs prior version:
  - Panel labels embedded left-aligned in each panel's title
  - Legend moved below all panels in bottom margin (not overlapping data or axes)
  - Left margin widened to prevent gene y-label clipping
  - Right margin reduced to give TE y-label room (twinx)
  - MH1 TE annotation: dark grey #4d4d4d, y=0.88 (above most data),
    white backing box, positioned right-of-centre (x=0.68)
"""

import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path

matplotlib.use("Agg")

BASE = Path(__file__).resolve().parent.parent.parent
CHRDIR  = BASE / "chr_sizes"
DENSDIR = BASE / "summaries/te_gene_density/per_window"
OUT     = BASE / "plots/supplementary"

GENE_COL = "#2ca02c"   # dark green
TE_COL   = "#d62728"   # dark red
DASH_COL = "#999999"

FIG_W, FIG_H = 11, 14
DPI   = 300
DOT_S = 3
ALPHA = 0.55

REFS  = ["FH1", "FH2", "MH1", "MH2"]
PANEL = ["(A)", "(B)", "(C)", "(D)"]


def build_layout(ref):
    df = pd.read_csv(CHRDIR / f"{ref}_chr_lengths.tsv", sep="\t")
    placed = df[df["CHROM"].str.contains(r"_chr_\d+$", regex=True)].copy()
    placed["_n"] = placed["CHROM"].str.extract(r"(\d+)$").astype(int)
    placed["short"] = placed["_n"].apply(lambda n: f"chr{n:02d}")
    placed = placed.sort_values("_n").reset_index(drop=True)
    offsets, lengths = {}, {}
    off = 0
    for _, row in placed.iterrows():
        offsets[row["short"]] = off
        lengths[row["short"]] = row["length_bp"]
        off += row["length_bp"]
    return offsets, list(placed["short"]), lengths, off


def load_density(tsv_path, offsets):
    df = pd.read_csv(tsv_path, sep="\t")
    df = df[df["chrom"].isin(offsets)].copy()
    df["x"] = df["chrom"].map(offsets) + (df["window_start"] + df["window_end"]) / 2
    return df


def draw_panel(ax, ref, offsets, chroms, lengths, total_bp,
               gene_df, te_df, panel_label):
    # Dashed chr boundaries
    for ch in chroms[1:]:
        ax.axvline(offsets[ch] / 1e6, color=DASH_COL,
                   lw=0.5, ls="--", alpha=0.40, zorder=1)

    # Gene density — left axis
    if not gene_df.empty:
        ax.scatter(gene_df["x"] / 1e6, gene_df["count"],
                   c=GENE_COL, s=DOT_S, alpha=ALPHA,
                   linewidths=0, rasterized=True, zorder=2)

    ax.set_ylim(0, 32)
    ax.set_ylabel("Genes per 100 kb", fontsize=8, color=GENE_COL, labelpad=5)
    ax.tick_params(axis="y", labelsize=7, labelcolor=GENE_COL)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", which="major", lw=0.3, alpha=0.35, zorder=0)

    # TE density — right twin axis
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.spines["left"].set_visible(False)

    if te_df is not None and not te_df.empty:
        ax2.scatter(te_df["x"] / 1e6, te_df["bp_coverage_fraction"] * 100,
                    c=TE_COL, s=DOT_S, alpha=ALPHA,
                    linewidths=0, rasterized=True, zorder=2)
        ax2.set_ylim(0, 110)
        ax2.set_ylabel("TE coverage (%)", fontsize=8, color=TE_COL, labelpad=5)
        ax2.tick_params(axis="y", labelsize=7, labelcolor=TE_COL)
    else:
        ax2.set_yticks([])
        ax2.spines["right"].set_visible(False)
        # MH1: dark grey annotation, y=0.88, white backing, right-of-centre
        # to avoid overlap with gene data which peaks mid-genome
        ax.text(0.68, 0.88,
                "MH1 TE annotation excluded\n(contig naming; Methods §3.10)",
                transform=ax.transAxes, ha="center", va="top",
                fontsize=8, color="#4d4d4d", style="italic",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                          alpha=0.90, edgecolor="#cccccc", linewidth=0.8))

    # X-axis
    tick_pos = [(offsets[c] + lengths[c] / 2) / 1e6 for c in chroms]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels(chroms, rotation=45, ha="right", fontsize=6.5)
    ax.set_xlim(-total_bp * 0.005 / 1e6, total_bp * 1.005 / 1e6)

    # Panel label in left-aligned title
    ax.set_title(f"{panel_label}  {ref}",
                 fontsize=10, fontweight="bold", loc="left", pad=5)

    return ax2


def main():
    fig, axes = plt.subplots(4, 1, figsize=(FIG_W, FIG_H))
    fig.patch.set_facecolor("white")
    # Wider left margin for gene y-label; extra bottom for legend
    plt.subplots_adjust(hspace=0.85, left=0.10, right=0.88,
                        top=0.94, bottom=0.10)

    fig.suptitle(
        "Genome-wide gene density and transposable element density\n"
        "across reference haplotype assemblies",
        fontsize=11, fontweight="bold", y=0.99
    )

    for row, ref in enumerate(REFS):
        offsets, chroms, lengths, total_bp = build_layout(ref)
        gene_df = load_density(DENSDIR / f"gene_density_{ref}.tsv", offsets)
        te_path = DENSDIR / f"te_density_{ref}.tsv"
        te_df   = load_density(te_path, offsets) if te_path.exists() else None

        ax = axes[row]
        draw_panel(ax, ref, offsets, chroms, lengths, total_bp,
                   gene_df, te_df, panel_label=PANEL[row])

        if row == 3:
            ax.set_xlabel("Chromosomal position (Mb)", fontsize=8, labelpad=4)

    # Legend in bottom margin — below all 4 panels, centred
    handles = [
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=GENE_COL, markersize=7,
               label="Genes per 100 kb"),
        Line2D([0], [0], marker="o", color="w",
               markerfacecolor=TE_COL, markersize=7,
               label="TE coverage (%)"),
    ]
    fig.legend(handles=handles, loc="lower center",
               bbox_to_anchor=(0.49, 0.01),
               ncol=2, fontsize=9, frameon=True, framealpha=0.95,
               edgecolor="#cccccc", handlelength=1.2, handletextpad=0.5)

    for ext in ("pdf", "png"):
        p = OUT / f"figure_S7_density_genome.{ext}"
        fig.savefig(p, dpi=DPI, bbox_inches="tight")
        print(f"Saved: {p}")
    plt.close(fig)


if __name__ == "__main__":
    main()
