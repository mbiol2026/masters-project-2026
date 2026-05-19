#!/usr/bin/env python3
"""
plot_findzx_outliers_per_mb.py  (Task M)

Two stacked panels showing findZX coverage outliers per Mb per chromosome.
Top panel: FH1+XY run.  Bottom panel: MH1+ZW run.

Colour scheme:
  chr08 (primary SDR candidate):  #C0392B  red
  chr07 (secondary candidate):    #E67E22  orange-red
  chr01, chr10 (artefacts):       #AAAAAA  grey + hatching
  chr11 (rejected k-mer cand.):   #CCCCCC  light grey
  others:                         #BBBBBB  neutral grey

Significance asterisks (p_BH < 0.05 from permutation test) shown above bars.

Inputs:
  summaries/findzx_integration_table.tsv
  summaries/stats_test_outputs/findzx_length_perm/MH1_ZW_coverage.tsv
  summaries/stats_test_outputs/findzx_length_perm/FH1_XY_coverage.tsv

Outputs:
  plots/findzx_outliers_per_Mb.{pdf,png}
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DATA     = Path(__file__).parent.parent
INT_TSV  = DATA / "summaries" / "findzx_integration_table.tsv"
PERM_ZW  = DATA / "summaries/stats_test_outputs/findzx_length_perm/MH1_ZW_coverage.tsv"
PERM_XY  = DATA / "summaries/stats_test_outputs/findzx_length_perm/FH1_XY_coverage.tsv"
OUT_DIR  = DATA / "plots"

# Colour per chromosome
CHR_COLOURS = {
    "chr08": "#C0392B",   # red — primary SDR
    "chr07": "#E8A4C9",   # pink — secondary with caveats
    "chr01": "#AAAAAA",   # grey — artefact
    "chr10": "#AAAAAA",   # grey — artefact
    "chr11": "#CCCCCC",   # light grey — rejected k-mer candidate
}
DEFAULT_COL = "#BBBBBB"

# Hatching for flagged artefact chromosomes
HATCH_CHROMS = {"chr01", "chr10"}


def bar_colour(chrom):
    return CHR_COLOURS.get(chrom, DEFAULT_COL)


def hatch(chrom):
    return "//" if chrom in HATCH_CHROMS else ""


def make_panel(ax, chroms, per_mb, expected_rate, sig_dict, title, ylabel):
    xs = np.arange(len(chroms))
    bars = ax.bar(
        xs,
        per_mb,
        color=[bar_colour(c) for c in chroms],
        edgecolor="black",
        linewidth=0.5,
        hatch=[hatch(c) for c in chroms],
        width=0.7,
        zorder=3,
    )

    ax.axhline(expected_rate, color="#333333", lw=1.2, ls="--",
               zorder=4, label=f"Expected ({expected_rate:.2f}/Mb)")

    # Asterisks
    y_max = max(per_mb) * 1.05 if per_mb.max() > 0 else 1
    for i, chrom in enumerate(chroms):
        if sig_dict.get(chrom, False):
            ax.text(xs[i], per_mb[i] + y_max * 0.03, "***",
                    ha="center", va="bottom", fontsize=8, color="#333333")

    ax.set_xticks(xs)
    ax.set_xticklabels(
        [c.replace("chr0", "").replace("chr", "") for c in chroms],
        fontsize=9
    )
    ax.set_ylabel(ylabel, fontsize=10)
    ax.set_title(title, fontsize=11)
    ax.set_ylim(0, y_max * 1.18)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=8, loc="upper right", framealpha=0.8)


def main() -> None:
    integ = pd.read_csv(INT_TSV, sep="\t")
    perm_zw = pd.read_csv(PERM_ZW, sep="\t")
    perm_xy = pd.read_csv(PERM_XY, sep="\t")

    # Merge permutation p_BH into integration table
    integ = integ.merge(
        perm_zw[["chrom", "expected_by_length", "p_BH", "significant_FDR_0.05"]]
              .rename(columns={"expected_by_length": "zw_expected",
                               "p_BH": "zw_pBH",
                               "significant_FDR_0.05": "zw_sig"}),
        on="chrom", how="left"
    )
    integ = integ.merge(
        perm_xy[["chrom", "expected_by_length", "p_BH", "significant_FDR_0.05"]]
               .rename(columns={"expected_by_length": "xy_expected",
                                "p_BH": "xy_pBH",
                                "significant_FDR_0.05": "xy_sig"}),
        on="chrom", how="left"
    )

    chroms = integ["chrom"].tolist()

    # Per-Mb values (already computed in integration table)
    zw_per_mb = integ["zw_cov_per_mb"].values.astype(float)
    xy_per_mb = (integ["xy_cov_outliers"] / integ["chr_length_mb"]).values.astype(float)

    # Expected genome-wide rates (from perm test: total expected / total length)
    # Use perm expected_by_length sum / chr_length sum for a genome-wide rate
    zw_exp_total = perm_zw["expected_by_length"].sum()
    zw_len_total = integ["chr_length_mb"].sum()
    zw_exp_rate  = zw_exp_total / zw_len_total

    xy_exp_total = perm_xy["expected_by_length"].sum()
    xy_exp_rate  = xy_exp_total / zw_len_total

    zw_sig = dict(zip(integ["chrom"], integ["zw_sig"].fillna(False)))
    xy_sig = dict(zip(integ["chrom"], integ["xy_sig"].fillna(False)))

    fig, axes = plt.subplots(2, 1, figsize=(14, 9), sharex=True)
    fig.patch.set_facecolor("white")

    make_panel(
        axes[0], chroms, xy_per_mb, xy_exp_rate, xy_sig,
        title="FH1+XY mode — coverage outliers per Mb (males heterogametic)",
        ylabel="Outliers / Mb",
    )
    make_panel(
        axes[1], chroms, zw_per_mb, zw_exp_rate, zw_sig,
        title="MH1+ZW mode — coverage outliers per Mb (females heterogametic)",
        ylabel="Outliers / Mb",
    )
    axes[-1].set_xlabel("Chromosome", fontsize=11)

    # Shared legend for colours
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor="#C0392B", edgecolor="black", lw=0.5,
              label="chr08 — primary SDR candidate"),
        Patch(facecolor="#E8A4C9", edgecolor="black", lw=0.5,
              label="chr07 — outlier (haplotype-sex confound)"),
        Patch(facecolor="#AAAAAA", edgecolor="black", lw=0.5, hatch="//",
              label="chr01, chr10 — mapping artefacts (hatched)"),
        Patch(facecolor="#CCCCCC", edgecolor="black", lw=0.5,
              label="chr11 — rejected k-mer candidate"),
        Patch(facecolor="#BBBBBB", edgecolor="black", lw=0.5,
              label="Other chromosomes"),
    ]
    fig.legend(handles=legend_elements, fontsize=8, loc="upper center",
               bbox_to_anchor=(0.5, 1.02), ncol=3, framealpha=0.9)

    fig.suptitle("findZX coverage outliers per chromosome (*** = p_BH < 0.05)",
                 fontsize=12, y=1.07)
    fig.tight_layout()

    # chr01 annotation footnote
    ann = (
        "chr01 note: outliers concentrate at 4 clusters (see chr01_multitrack_view) "
        "all showing TE-rich / gene-poor signature consistent with "
        "heterochromatin mapping artefacts (Task 1 regional density analysis)"
    )
    fig.text(0.01, -0.03, ann, fontsize=7.5, ha="left", va="top",
             color="#555555", style="italic",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#F9F9F9",
                       edgecolor="#AAAAAA", alpha=0.85))

    out_stem = OUT_DIR / "findzx_outliers_per_Mb"
    fig.savefig(str(out_stem) + ".png", dpi=150, bbox_inches="tight")
    fig.savefig(str(out_stem) + ".pdf",           bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_stem}.{{png,pdf}}")


if __name__ == "__main__":
    main()
