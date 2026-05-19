#!/usr/bin/env python3
"""
figure_S6_findzx_FH1_XY.py — findZX two-panel Manhattan, FH1 + XY configuration.

(A) Coverage difference  |  (B) Heterozygosity difference
Panel labels embedded left-aligned in each panel's title.
"""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory
import pandas as pd

BASE = Path(__file__).resolve().parent.parent.parent
FZDIR  = BASE / "findzx_results/XY_FH1/tables"
CHRLEN = BASE / "chr_sizes/FH1_chr_lengths.tsv"
OUT    = BASE / "plots/supplementary"

COL_OUT  = "#4d4d4d"
COL_NONE = "#cccccc"
BAND_COL = "#aec7e8"
DASH_COL = "#cccccc"
SD_COL   = "#888888"

S_OUT, ALPHA_OUT = 19, 0.80
S_NIN, ALPHA_NIN =  7, 0.40

# Top 6 FH1+XY clusters (FH1 chromosome full names)
CLUSTERS = [
    ("Urtica_dioica_female_chr_01", 24.40e6, 28.85e6),
    ("Urtica_dioica_female_chr_01", 29.65e6, 32.45e6),
    ("Urtica_dioica_female_chr_07", 13.00e6, 14.85e6),
    ("Urtica_dioica_female_chr_08", 25.85e6, 27.35e6),
    ("Urtica_dioica_female_chr_08", 29.75e6, 30.85e6),
    ("Urtica_dioica_female_chr_09", 10.35e6, 11.55e6),
]


def load_chr_layout():
    df = pd.read_csv(CHRLEN, sep="\t")
    df = df[df["CHROM"].str.contains(r"chr_\d+$", regex=True)].copy()
    df["num"] = df["CHROM"].str.extract(r"chr_(\d+)$").astype(int)
    df = df.sort_values("num").reset_index(drop=True)
    offsets, cum = {}, 0
    for _, row in df.iterrows():
        offsets[row["CHROM"]] = cum
        cum += row["length_bp"]
    return offsets, df, cum


def load_windows(full_path, outlier_path):
    df = pd.read_csv(full_path, sep="\t")
    ot = pd.read_csv(outlier_path, sep="\t")
    gm = float(ot["diff_genome_mean"].iloc[0])
    gs = float(ot["diff_genome_sd"].iloc[0])
    keys = set(zip(ot["chr"].astype(str), ot["start"].astype(int)))
    df["is_out"] = [(str(r["chr"]), int(r["start"])) in keys
                    for _, r in df.iterrows()]
    df["mid"] = (df["start"] + df["end"]) / 2
    return df, gm, gs


def attach_x(df, offsets):
    df = df[df["chr"].isin(offsets)].copy()
    df["x"] = df["chr"].map(offsets) + df["mid"]
    return df


def draw_panel(ax, df, gm, gs, offsets, chr_df, total_len,
               y_label, panel_label):
    nin = df[~df["is_out"]]
    out = df[df["is_out"]]

    # Cluster bands
    for ctag, s, e in CLUSTERS:
        if ctag not in offsets:
            continue
        ax.axvspan(offsets[ctag] + s, offsets[ctag] + e,
                   color=BAND_COL, alpha=0.30, zorder=0, lw=0)

    # Chr boundaries
    for chrom in list(chr_df["CHROM"])[1:]:
        ax.axvline(offsets[chrom], color=DASH_COL,
                   lw=0.7, ls="--", alpha=0.50, zorder=1)

    ax.axhline(0,            color="#aaaaaa", lw=0.6, zorder=2)
    ax.axhline(gm + 2*gs,   color=SD_COL, lw=0.9, ls="--", alpha=0.6, zorder=3)
    ax.axhline(gm - 2*gs,   color=SD_COL, lw=0.9, ls="--", alpha=0.6, zorder=3)

    ax.scatter(nin["x"], nin["diff"], c=COL_NONE, s=S_NIN, alpha=ALPHA_NIN,
               linewidths=0, rasterized=True, zorder=4)
    ax.scatter(out["x"], out["diff"], c=COL_OUT,  s=S_OUT, alpha=ALPHA_OUT,
               linewidths=0, rasterized=True, zorder=5)

    ax.set_xlim(0, total_len)
    ylim = max(abs(gm + 5*gs), abs(gm - 5*gs))
    ax.set_ylim(-ylim, ylim)

    # "95% CI" label in right margin, centred on gm between ±2 SD
    trans = blended_transform_factory(ax.transAxes, ax.transData)
    ax.text(1.02, gm, "95% CI", transform=trans, clip_on=False,
            ha="left", va="center", fontsize=9, color="#666666")

    ax.set_ylabel(y_label, fontsize=10, labelpad=5)
    ax.tick_params(axis="y", labelsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", which="major", lw=0.3, alpha=0.3, zorder=1)

    # Panel label left-aligned in title
    ax.set_title(f"{panel_label}  {y_label}",
                 fontsize=10, fontweight="bold", loc="left", pad=6)


def set_chr_xticks(ax, offsets, chr_df):
    tick_pos = [offsets[c] + l / 2
                for c, l in zip(chr_df["CHROM"], chr_df["length_bp"])]
    tick_lbl = [f"chr{int(r['num']):02d}" for _, r in chr_df.iterrows()]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels(tick_lbl, rotation=45, ha="right", fontsize=7)
    ax.tick_params(axis="x", pad=2, length=3)


def main():
    offsets, chr_df, total_len = load_chr_layout()

    cov_df, gm_cov, gs_cov = load_windows(
        FZDIR / "diffGenomeCoverage.mismatch.0.0.50000bp.out",
        FZDIR / "diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out")
    het_df, gm_het, gs_het = load_windows(
        FZDIR / "diffHeterozygosity.50000bp.out",
        FZDIR / "diffHeterozygosity.50000bp.outlier.out")

    cov_df = attach_x(cov_df, offsets)
    het_df = attach_x(het_df, offsets)

    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=(14, 7), sharex=False)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(hspace=0.55, left=0.07, right=0.89,
                        top=0.91, bottom=0.11)

    fig.suptitle(
        "findZX coverage and heterozygosity differences — "
        "FH1 + XY configuration (males heterogametic)",
        fontsize=11, fontweight="bold", y=0.98
    )

    draw_panel(ax_a, cov_df, gm_cov, gs_cov,
               offsets, chr_df, total_len,
               y_label="Coverage difference", panel_label="(A)")
    set_chr_xticks(ax_a, offsets, chr_df)

    draw_panel(ax_b, het_df, gm_het, gs_het,
               offsets, chr_df, total_len,
               y_label="Heterozygosity difference", panel_label="(B)")
    set_chr_xticks(ax_b, offsets, chr_df)

    for ext in ("pdf", "png"):
        p = OUT / f"figure_S6_findzx_FH1_XY.{ext}"
        fig.savefig(p, dpi=300, bbox_inches="tight")
        print(f"Saved: {p}")
    plt.close(fig)


if __name__ == "__main__":
    main()
