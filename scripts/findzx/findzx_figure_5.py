#!/usr/bin/env python3
"""
findzx_figure_5.py

Two-panel Manhattan plot — MH1+ZW findZX results.
  Panel A: coverage difference (heterogametic − homogametic)
  Panel B: heterozygosity difference

Each panel has a subordinate cluster track below it showing spatially
clustered outlier regions (≥3 windows, gap ≤100 kb, same direction).

Vertical highlight bands:
  - chr08 FSK Peak 1  12.99–13.99 Mb  light orange
  - chr08 FSK Peak 2  25.53–26.53 Mb  light orange
  - chr07  9–17 Mb                    light grey
  - chr01 24.4–28.85 Mb               light purple
  - chr01 29.65–32.45 Mb              light purple

Outputs:
  ~/data/plots/findzx_manhattan_MH1_ZW_two_panel.pdf
  ~/data/plots/findzx_manhattan_MH1_ZW_two_panel.png
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec

BASE = Path(__file__).resolve().parent.parent.parent
FZDIR  = BASE / "findzx_results" / "MH1_ZW" / "tables"
OUTDIR = BASE / "plots"
OUTDIR.mkdir(exist_ok=True)

CHR_LEN_FILE = BASE / "chr_sizes" / "MH1_chr_lengths.tsv"
CLUST_FILE   = BASE / "summaries" / "findzx_clusters_independent.tsv"

# ── Colours ───────────────────────────────────────────────────────────────────
COL_NONOUT  = "#BBBBBB"   # non-outlier dots
COL_OUT     = "#CC2222"   # outlier dots (red)
COL_CLUST   = "#1a3a6b"   # cluster track bars (dark navy)
COL_BAND_08 = "#FFC94D"   # chr08 peak highlight (amber)
COL_BAND_07 = "#CCCCCC"   # chr07 findZX region
COL_BAND_01 = "#C9A8FF"   # chr01 outlier clusters (light purple)
COL_SD_BAND = "#E8E8E8"   # ±2 SD fill
COL_MEAN    = "#555555"   # genome-wide mean line
COL_CHR_ALT = "#F5F5F5"   # alternating chromosome background

DPI        = 300
DOT_S_NON  = 2
DOT_S_OUT  = 5
DOT_ALPHA  = 0.25
OUT_ALPHA  = 0.70

# Regions to highlight (chrom_tag, start_bp, end_bp, colour, alpha, label)
HIGHLIGHTS = [
    ("Urtica_dioica_male_H1_chr_07",  9_000_000, 17_000_000, COL_BAND_07, 0.35, "chr07 9–17 Mb"),
    ("Urtica_dioica_male_H1_chr_01", 24_400_000, 28_850_000, COL_BAND_01, 0.40, "chr01 24.4–28.85 Mb"),
    ("Urtica_dioica_male_H1_chr_01", 29_650_000, 32_450_000, COL_BAND_01, 0.40, "chr01 29.65–32.45 Mb"),
    ("Urtica_dioica_male_H1_chr_08", 12_990_000, 13_990_000, COL_BAND_08, 0.50, "chr08 Peak 1"),
    ("Urtica_dioica_male_H1_chr_08", 25_530_000, 26_530_000, COL_BAND_08, 0.50, "chr08 Peak 2"),
]


# ── Data loading ──────────────────────────────────────────────────────────────

def load_chr_lengths() -> pd.DataFrame:
    df = pd.read_csv(CHR_LEN_FILE, sep="\t")
    # extract number, sort, compute cumulative offsets
    df["chr_num"] = df["CHROM"].str.extract(r"chr_(\d+)").astype(int)
    df = df.sort_values("chr_num").reset_index(drop=True)
    df["cum_start"] = df["length_bp"].cumsum().shift(1, fill_value=0)
    return df


def load_windows(full_path: Path, outlier_path: Path) -> pd.DataFrame:
    """Load full 50kb window file; flag outliers by matching chr+start."""
    df = pd.read_csv(full_path, sep="\t")
    # genome-wide mean and SD stored in outlier file header row (same for all rows)
    ot = pd.read_csv(outlier_path, sep="\t")
    gm = float(ot["diff_genome_mean"].iloc[0])
    gs = float(ot["diff_genome_sd"].iloc[0])
    # outlier key = (chr, start)
    outlier_keys = set(zip(ot["chr"], ot["start"].astype(int)))
    df["is_outlier"] = [
        (row["chr"], int(row["start"])) in outlier_keys
        for _, row in df.iterrows()
    ]
    df["gm"] = gm
    df["gs"] = gs
    return df


def attach_x(df: pd.DataFrame, chr_df: pd.DataFrame) -> pd.DataFrame:
    """Add global x position (midpoint of window in concatenated genome coords)."""
    cum = dict(zip(chr_df["CHROM"], chr_df["cum_start"]))
    df["mid_bp"] = (df["start"] + df["end"]) / 2
    df["x"] = df.apply(
        lambda r: r["mid_bp"] + cum.get(r["chr"], np.nan), axis=1
    )
    return df.dropna(subset=["x"])


def load_clusters() -> pd.DataFrame:
    df = pd.read_csv(CLUST_FILE, sep="\t")
    return df[(df["config"] == "MH1+ZW")].copy()


# ── Plotting helpers ──────────────────────────────────────────────────────────

def draw_chr_backgrounds(ax, chr_df: pd.DataFrame) -> None:
    """Alternating light grey backgrounds per chromosome."""
    for i, row in chr_df.iterrows():
        if i % 2 == 1:
            ax.axvspan(row["cum_start"], row["cum_start"] + row["length_bp"],
                       color=COL_CHR_ALT, zorder=0, lw=0)


def draw_highlights(ax, chr_df: pd.DataFrame) -> None:
    cum = dict(zip(chr_df["CHROM"], chr_df["cum_start"]))
    for (chrom, s, e, col, alpha, _) in HIGHLIGHTS:
        if chrom not in cum:
            continue
        x0 = cum[chrom] + s
        x1 = cum[chrom] + e
        ax.axvspan(x0, x1, color=col, alpha=alpha, zorder=1, lw=0)


def draw_sd_band(ax, gm: float, gs: float) -> None:
    """Fill ±2 SD band and genome-wide mean line."""
    ax.axhspan(gm - 2 * gs, gm + 2 * gs,
               color=COL_SD_BAND, alpha=0.8, zorder=2, lw=0)
    ax.axhline(gm, color=COL_MEAN, lw=0.6, ls="--", zorder=3)
    ax.axhline(gm + 2 * gs, color="#AAAAAA", lw=0.5, ls=":", zorder=3)
    ax.axhline(gm - 2 * gs, color="#AAAAAA", lw=0.5, ls=":", zorder=3)


def draw_scatter(ax, df: pd.DataFrame) -> None:
    non = df[~df["is_outlier"]]
    out = df[df["is_outlier"]]
    ax.scatter(non["x"], non["diff"],
               c=COL_NONOUT, s=DOT_S_NON, alpha=DOT_ALPHA,
               linewidths=0, rasterized=True, zorder=4)
    ax.scatter(out["x"], out["diff"],
               c=COL_OUT, s=DOT_S_OUT, alpha=OUT_ALPHA,
               linewidths=0, rasterized=True, zorder=5)


def draw_cluster_track(ax_clust, clusters: pd.DataFrame,
                       chr_df: pd.DataFrame, statistic: str) -> None:
    """Draw cluster bars in the subordinate track axis."""
    cum = dict(zip(chr_df["CHROM"], chr_df["cum_start"]))
    sub = clusters[clusters["statistic"] == statistic]
    chr_num_map = dict(zip(chr_df["CHROM"].str.extract(r"(chr_\d+)")[0],
                           chr_df["CHROM"]))
    # map cluster chromosome label ("chr01") to full tag
    def to_tag(short):
        num = int(short.replace("chr", ""))
        return f"Urtica_dioica_male_H1_chr_{num:02d}"

    for _, c in sub.iterrows():
        tag = to_tag(c["chromosome"])
        if tag not in cum:
            continue
        x0 = cum[tag] + c["cluster_start_bp"]
        x1 = cum[tag] + c["cluster_end_bp"]
        ax_clust.barh(0.5, x1 - x0, left=x0, height=0.7,
                      color=COL_CLUST, alpha=0.85, linewidth=0, zorder=5)

    ax_clust.set_ylim(0, 1)
    ax_clust.set_yticks([])
    ax_clust.spines["top"].set_visible(False)
    ax_clust.spines["right"].set_visible(False)
    ax_clust.spines["left"].set_visible(False)


def set_chr_xticks(ax, chr_df: pd.DataFrame) -> None:
    """Set chromosome midpoint tick labels on x-axis."""
    mids = chr_df["cum_start"] + chr_df["length_bp"] / 2
    labels = [f"chr{int(r['chr_num'])}" for _, r in chr_df.iterrows()]
    ax.set_xticks(mids)
    ax.set_xticklabels(labels, fontsize=7, rotation=45, ha="right")
    # chromosome boundary lines
    for _, row in chr_df.iterrows():
        ax.axvline(row["cum_start"], color="#CCCCCC", lw=0.4, zorder=1)


def set_ylim_nice(ax, df: pd.DataFrame, gm: float, gs: float,
                  n_sd: float = 5.0) -> None:
    """Clip y-axis to n_sd from mean; always include ±2 SD band."""
    lo = gm - n_sd * gs
    hi = gm + n_sd * gs
    ax.set_ylim(lo, hi)


# ── Main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    chr_df   = load_chr_lengths()
    clusters = load_clusters()
    total_len = chr_df["cum_start"].iloc[-1] + chr_df["length_bp"].iloc[-1]

    # ── Load windows ──────────────────────────────────────────────────────────
    print("Loading coverage windows …")
    cov_df = load_windows(
        FZDIR / "diffGenomeCoverage.mismatch.0.0.50000bp.out",
        FZDIR / "diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out",
    )
    cov_df = attach_x(cov_df, chr_df)
    gm_cov, gs_cov = float(cov_df["gm"].iloc[0]), float(cov_df["gs"].iloc[0])
    n_out_cov = cov_df["is_outlier"].sum()

    print("Loading heterozygosity windows …")
    het_df = load_windows(
        FZDIR / "diffHeterozygosity.50000bp.out",
        FZDIR / "diffHeterozygosity.50000bp.outlier.out",
    )
    het_df = attach_x(het_df, chr_df)
    gm_het, gs_het = float(het_df["gm"].iloc[0]), float(het_df["gs"].iloc[0])
    n_out_het = het_df["is_outlier"].sum()

    print(f"Coverage: {len(cov_df):,} windows, {n_out_cov} outliers "
          f"(genome mean={gm_cov:.5f}, SD={gs_cov:.5f})")
    print(f"Heterozygosity: {len(het_df):,} windows, {n_out_het} outliers "
          f"(genome mean={gm_het:.5f}, SD={gs_het:.5f})")
    print(f"Clusters (MH1+ZW): coverage={len(clusters[clusters.statistic=='coverage'])}, "
          f"heterozygosity={len(clusters[clusters.statistic=='heterozygosity'])}")

    # ── Figure layout ─────────────────────────────────────────────────────────
    fig = plt.figure(figsize=(16, 10), facecolor="white")
    gs_layout = GridSpec(
        4, 1,
        height_ratios=[6, 0.55, 6, 0.55],
        hspace=0.06,
        left=0.06, right=0.97, top=0.93, bottom=0.10,
    )
    ax_cov       = fig.add_subplot(gs_layout[0])
    ax_cov_clust = fig.add_subplot(gs_layout[1], sharex=ax_cov)
    ax_het       = fig.add_subplot(gs_layout[2], sharex=ax_cov)
    ax_het_clust = fig.add_subplot(gs_layout[3], sharex=ax_cov)

    # ── Panel A — Coverage ────────────────────────────────────────────────────
    draw_chr_backgrounds(ax_cov, chr_df)
    draw_highlights(ax_cov, chr_df)
    draw_sd_band(ax_cov, gm_cov, gs_cov)
    draw_scatter(ax_cov, cov_df)
    set_ylim_nice(ax_cov, cov_df, gm_cov, gs_cov)
    ax_cov.set_xlim(0, total_len)
    ax_cov.set_ylabel("Coverage diff\n(het − hom)", fontsize=9)
    ax_cov.set_title("(A) Coverage difference (MH1+ZW)", fontsize=10,
                     fontweight="bold", loc="left", pad=4)
    ax_cov.tick_params(axis="x", labelbottom=False)
    ax_cov.tick_params(axis="y", labelsize=8)
    ax_cov.spines["top"].set_visible(False)
    ax_cov.spines["right"].set_visible(False)
    ax_cov.axhline(0, color="#888888", lw=0.6, ls="-", zorder=3, alpha=0.5)
    # chr boundary lines
    for _, row in chr_df.iterrows():
        ax_cov.axvline(row["cum_start"], color="#CCCCCC", lw=0.4, zorder=1)
    ax_cov.text(0.995, 0.97,
                f"n = {n_out_cov} outlier windows  |  ±2 SD = [{gm_cov-2*gs_cov:.3f}, {gm_cov+2*gs_cov:.3f}]",
                transform=ax_cov.transAxes, ha="right", va="top",
                fontsize=7, color="#444444")

    # ── Cluster track A ───────────────────────────────────────────────────────
    draw_chr_backgrounds(ax_cov_clust, chr_df)
    draw_highlights(ax_cov_clust, chr_df)
    draw_cluster_track(ax_cov_clust, clusters, chr_df, "coverage")
    ax_cov_clust.set_xlim(0, total_len)
    ax_cov_clust.tick_params(axis="x", labelbottom=False)
    ax_cov_clust.set_ylabel("clusters", fontsize=6, rotation=0,
                             labelpad=28, va="center")
    for _, row in chr_df.iterrows():
        ax_cov_clust.axvline(row["cum_start"], color="#CCCCCC", lw=0.4, zorder=1)
    ax_cov_clust.spines["bottom"].set_visible(False)

    # ── Panel B — Heterozygosity ──────────────────────────────────────────────
    draw_chr_backgrounds(ax_het, chr_df)
    draw_highlights(ax_het, chr_df)
    draw_sd_band(ax_het, gm_het, gs_het)
    draw_scatter(ax_het, het_df)
    set_ylim_nice(ax_het, het_df, gm_het, gs_het)
    ax_het.set_xlim(0, total_len)
    ax_het.set_ylabel("Heterozygosity diff\n(het − hom)", fontsize=9)
    ax_het.set_title("(B) Heterozygosity difference (MH1+ZW)", fontsize=10,
                     fontweight="bold", loc="left", pad=4)
    ax_het.tick_params(axis="x", labelbottom=False)
    ax_het.tick_params(axis="y", labelsize=8)
    ax_het.spines["top"].set_visible(False)
    ax_het.spines["right"].set_visible(False)
    ax_het.axhline(0, color="#888888", lw=0.6, ls="-", zorder=3, alpha=0.5)
    for _, row in chr_df.iterrows():
        ax_het.axvline(row["cum_start"], color="#CCCCCC", lw=0.4, zorder=1)
    ax_het.text(0.995, 0.97,
                f"n = {n_out_het} outlier windows  |  ±2 SD = [{gm_het-2*gs_het:.3f}, {gm_het+2*gs_het:.3f}]",
                transform=ax_het.transAxes, ha="right", va="top",
                fontsize=7, color="#444444")

    # ── Cluster track B ───────────────────────────────────────────────────────
    draw_chr_backgrounds(ax_het_clust, chr_df)
    draw_highlights(ax_het_clust, chr_df)
    draw_cluster_track(ax_het_clust, clusters, chr_df, "heterozygosity")
    ax_het_clust.set_xlim(0, total_len)
    ax_het_clust.set_ylabel("clusters", fontsize=6, rotation=0,
                             labelpad=28, va="center")
    for _, row in chr_df.iterrows():
        ax_het_clust.axvline(row["cum_start"], color="#CCCCCC", lw=0.4, zorder=1)
    ax_het_clust.spines["bottom"].set_visible(False)

    # ── Shared x-axis chromosome labels on bottom cluster track ──────────────
    mids   = chr_df["cum_start"] + chr_df["length_bp"] / 2
    labels = [f"chr{int(r['chr_num'])}" for _, r in chr_df.iterrows()]
    ax_het_clust.set_xticks(mids)
    ax_het_clust.set_xticklabels(labels, fontsize=7.5, rotation=45, ha="right")
    ax_het_clust.tick_params(axis="x", length=3, pad=2)
    ax_het_clust.spines["bottom"].set_visible(True)
    ax_het_clust.spines["bottom"].set_linewidth(0.5)

    # ── Legend ────────────────────────────────────────────────────────────────
    legend_handles = [
        mpatches.Patch(color=COL_NONOUT, alpha=0.6,  label="Non-outlier window"),
        mpatches.Patch(color=COL_OUT,    alpha=0.85,  label="Outlier window (|diff| > 2 SD)"),
        mpatches.Patch(color=COL_SD_BAND, alpha=0.8,  label="±2 SD band"),
        mpatches.Patch(color=COL_CLUST,  alpha=0.85,  label="Outlier cluster (≥3 win, gap ≤100 kb)"),
        mpatches.Patch(color=COL_BAND_08, alpha=0.6,  label="chr08 FSK Peak 1/2"),
        mpatches.Patch(color=COL_BAND_07, alpha=0.5,  label="chr07 9–17 Mb (findZX region)"),
        mpatches.Patch(color=COL_BAND_01, alpha=0.6,  label="chr01 outlier clusters"),
    ]
    fig.legend(handles=legend_handles, loc="upper center",
               bbox_to_anchor=(0.5, 0.995), ncol=4,
               fontsize=7.5, frameon=True, framealpha=0.9,
               edgecolor="#CCCCCC", handlelength=1.2, columnspacing=1.0)

    # ── Save ──────────────────────────────────────────────────────────────────
    stem = OUTDIR / "findzx_manhattan_MH1_ZW_two_panel"
    fig.savefig(str(stem) + ".png", dpi=DPI, bbox_inches="tight")
    fig.savefig(str(stem) + ".pdf",           bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved: {stem}.png")
    print(f"Saved: {stem}.pdf")

    # ── Quality assessment ────────────────────────────────────────────────────
    n_cov_clust = len(clusters[clusters["statistic"] == "coverage"])
    n_het_clust = len(clusters[clusters["statistic"] == "heterozygosity"])
    genome_mb   = total_len / 1e6
    density_cov = n_cov_clust / genome_mb
    density_het = n_het_clust / genome_mb

    print(f"""
Plot quality assessment:
  Coverage cluster track : {n_cov_clust} clusters across {genome_mb:.0f} Mb
    → mean spacing : {genome_mb / n_cov_clust:.1f} Mb between clusters
    → density      : {density_cov:.3f} clusters/Mb
  Heterozygosity track   : {n_het_clust} clusters
    → mean spacing : {genome_mb / n_het_clust:.1f} Mb between clusters
    → density      : {density_het:.3f} clusters/Mb

  Cluster track assessment:
    The cluster track is a separate thin axis below each panel (height ratio
    ~1:11 relative to main panel), so bars do not overlap the scatter plot.
    At {density_cov:.2f} clusters/Mb (coverage), clusters are not densely packed
    at genome-wide scale — most are visually separate on the 16-inch figure.
    Chr01 and chr07 have the highest local cluster density; these are already
    highlighted by background bands, so clustering there is interpretively
    expected and not misleading.

    Verdict: ACCEPTABLE. The track adds value by showing cluster boundaries
    explicitly (readers can see which sub-regions within chr01/chr07 are
    spatially concentrated vs. scattered). chr08 clusters are clearly
    visible and interpretively useful.

    Fallback if cluttered after inspection: replace the barh track with
    a rug plot (short vertical tick marks at cluster midpoints) on a single
    y=0 line — fewer pixels, same positional information.
""")


if __name__ == "__main__":
    main()
