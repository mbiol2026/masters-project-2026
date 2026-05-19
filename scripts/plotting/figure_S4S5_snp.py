#!/usr/bin/env python3
"""
figure_S4S5_snp.py — SNP density 2×2 grid, relaxed and strict thresholds.

Panel labels embedded left-aligned in each panel's title.
No star annotations, no chr08/09 bands, dashed chr boundaries.
S5 only: chr07 highlighted.
"""

import re
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path

matplotlib.use("Agg")

BASE = Path(__file__).resolve().parent.parent.parent
SNPDIR = BASE / "snp_pipeline"
CHRDIR = BASE / "chr_sizes"
OUT    = BASE / "plots/supplementary"

FEM_COL  = "#1f77b4"
MALE_COL = "#ff7f0e"
DASH_COL = "#aaaaaa"
CHR07_HL = "#d9d9d9"

FIG_W, FIG_H = 11, 9
DPI = 300
DOT_S     = 9
DOT_ALPHA = 0.70

# Panel labels indexed [row][col] → row0=FH1, row1=MH1 ; col0=0001, col1=0011
PANEL = [["(A)", "(B)"], ["(C)", "(D)"]]
GT    = {"0-1": "0001", "1-1": "0011"}
REFS  = ["FH1", "MH1"]
CODES = ["0-1", "1-1"]

CFGS = {
    "relaxed": {
        "fig_title": "Genome-wide sex-specific SNP density — relaxed (max_opp = 1) threshold",
        "out":       "figure_S4_snp_relaxed",
        "chr07":     False,
        "runs": {
            "FH1": {"0-1": "fh1_analysis/0-1_run_new",
                    "1-1": "fh1_analysis/1-1_run_new"},
            "MH1": {"0-1": "mh1_analysis/0-1_run_new",
                    "1-1": "mh1_analysis/1-1_run_new"},
        },
    },
    "strict": {
        "fig_title": "Genome-wide sex-specific SNP density — strict (max_opp = 0) threshold",
        "out":       "figure_S5_snp_strict",
        "chr07":     True,
        "runs": {
            "FH1": {"0-1": "fh1_analysis/0-1_run_strict_max0",
                    "1-1": "fh1_analysis/1-1_run_strict_max0"},
            "MH1": {"0-1": "mh1_analysis/0-1_run_strict_max0",
                    "1-1": "mh1_analysis/1-1_run_strict_max0"},
        },
    },
}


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


def short(full):
    m = re.search(r"chr_(\d+)$", full)
    return f"chr{int(m.group(1)):02d}" if m else full


def load_bed(path, offsets, chrom_set):
    if not path.exists():
        return pd.DataFrame(columns=["chrom", "start", "end", "count", "global_x"])
    df = pd.read_csv(path, sep="\t", header=None,
                     names=["chrom", "start", "end", "count"])
    df = df[(df["chrom"].isin(chrom_set)) & (df["count"] > 0)].copy()
    df["global_x"] = df["chrom"].map(offsets) + (df["start"] + df["end"]) / 2
    return df


def draw_panel(ax, fem, mal, offsets, chroms, lengths,
               panel_label, ref, gt_label, y_ceil,
               show_xlabel, highlight_chr07):
    total_bp = sum(lengths[c] for c in chroms)

    if highlight_chr07:
        c7 = next((c for c in chroms if "chr_07" in c), None)
        if c7:
            ax.axvspan(offsets[c7] / 1e6,
                       (offsets[c7] + lengths[c7]) / 1e6,
                       color=CHR07_HL, alpha=0.30, zorder=0, lw=0)

    for ch in chroms[1:]:
        ax.axvline(offsets[ch] / 1e6, color=DASH_COL,
                   lw=0.6, ls="--", alpha=0.45, zorder=1)

    for df, col in [(fem, FEM_COL), (mal, MALE_COL)]:
        if not df.empty:
            ax.scatter(df["global_x"] / 1e6, df["count"],
                       c=col, s=DOT_S, alpha=DOT_ALPHA,
                       linewidths=0, rasterized=True, zorder=2)

    ax.set_ylim(0, y_ceil)
    ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True, nbins=4))
    ax.set_ylabel("Sex-specific sites\nper 10 kb window",
                  fontsize=6.5, labelpad=4)
    ax.tick_params(axis="y", labelsize=6.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linewidth=0.3, alpha=0.45, zorder=1)

    tick_pos    = [(offsets[c] + lengths[c] / 2) / 1e6 for c in chroms]
    tick_labels = [short(c) for c in chroms]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels(tick_labels, rotation=45, ha="right", fontsize=5.5)
    ax.set_xlim(-total_bp * 0.005 / 1e6, total_bp * 1.005 / 1e6)
    if show_xlabel:
        ax.set_xlabel("Chromosomal position (Mb)", fontsize=7, labelpad=4)

    # Panel label in left-aligned title — always visible
    ax.set_title(f"{panel_label}  {ref} — genotype {gt_label}",
                 fontsize=7.5, fontweight="bold", loc="left", pad=5)


def make_figure(key):
    cfg = CFGS[key]

    # Load all panels, find shared y-ceiling
    panel_data  = {}
    global_ymax = 0
    for ref in REFS:
        offsets, chroms, lengths = build_layout(ref)
        chrom_set = set(chroms)
        for code in CODES:
            rdir = SNPDIR / cfg["runs"][ref][code]
            fem  = load_bed(rdir / "female_specific_windows_10kb_5kb.bed",
                            offsets, chrom_set)
            mal  = load_bed(rdir / "male_specific_windows_10kb_5kb.bed",
                            offsets, chrom_set)
            panel_data[(ref, code)] = (fem, mal, offsets, chroms, lengths)
            for df in [fem, mal]:
                if not df.empty:
                    global_ymax = max(global_ymax, df["count"].max())

    y_ceil = global_ymax * 1.20

    fig, axes = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(hspace=0.65, wspace=0.25,
                        left=0.08, right=0.98,
                        top=0.91, bottom=0.18)

    fig.suptitle(cfg["fig_title"], fontsize=10, fontweight="bold", y=0.98)

    for ri, ref in enumerate(REFS):
        offsets, chroms, lengths = build_layout(ref)
        for ci, code in enumerate(CODES):
            fem, mal, _, _, _ = panel_data[(ref, code)]
            draw_panel(axes[ri][ci], fem, mal, offsets, chroms, lengths,
                       panel_label=PANEL[ri][ci],
                       ref=ref, gt_label=GT[code],
                       y_ceil=y_ceil,
                       show_xlabel=(ri == 1),
                       highlight_chr07=cfg["chr07"])

    # Legend outside plot area — centred in bottom margin
    handles = [
        mpatches.Patch(color=FEM_COL,  label="Female-specific SNPs"),
        mpatches.Patch(color=MALE_COL, label="Male-specific SNPs"),
    ]
    fig.legend(handles=handles, loc="lower center",
               bbox_to_anchor=(0.5, 0.02),
               ncol=2, fontsize=9, frameon=True, framealpha=0.95,
               edgecolor="#cccccc", handlelength=1.4, handletextpad=0.5)

    for ext in ("pdf", "png"):
        p = OUT / f"{cfg['out']}.{ext}"
        fig.savefig(p, dpi=DPI, bbox_inches="tight")
        print(f"Saved: {p}")
    plt.close(fig)


if __name__ == "__main__":
    make_figure("relaxed")
    make_figure("strict")
