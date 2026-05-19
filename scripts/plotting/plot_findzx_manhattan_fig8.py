#!/usr/bin/env python3
"""
plot_findzx_manhattan.py

Genome-wide Manhattan-style plots for findZX coverage and heterozygosity
difference statistics. All 13 placed chromosomes labelled on x-axis.

Annotations:
  - Outlier windows highlighted red (from .outlier.out files)
  - 95% CI band (±2 SD from genome mean, per sexDifferences file)
  - For MH1+ZW coverage: chr08 FSK peak intervals shaded gold
  - For both runs: chr07 9-17 Mb shaded grey (heterochromatic region)
  - For MH1+ZW: chr01 outlier cluster intervals shaded light purple

Outputs (per run × per metric):
  plots/findzx_manhattan_{run}_{metric}.{pdf,png}
"""

import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from normalise_chrom_names import normalise_chrom, is_placed

warnings.filterwarnings("ignore")

DATA     = Path(__file__).parent.parent
XY_DIR   = DATA / "findzx_results/XY_FH1/tables"
ZW_DIR   = DATA / "findzx_results/MH1_ZW/tables"
OUT_DIR  = DATA / "plots"

# Chromosome lengths — MH1 for ZW run, FH1 for XY run
CHR_LENGTHS = {
    "MH1": DATA / "chr_sizes/MH1_chr_lengths.tsv",
    "FH1": DATA / "chr_sizes/FH1_chr_lengths.tsv",
}

# Chr08 FSK peaks on MH1 (Mb) — for ZW coverage plot
FSK_PEAKS_MH1 = [(12.0, 14.0, "FSK Peak 1"), (25.0, 27.0, "FSK Peak 2")]

# Heterochromatic / artefact regions (Mb, same on all haplotypes by convention)
CHR07_HETERO   = (9.0, 17.0)     # chr07 9-17 Mb confirmed gene-poor/TE-rich
CHR01_CLUSTERS = [                # chr01 clusters also confirmed heterochromatic
    (43.9, 47.4), (32.2, 36.3), (40.9, 44.4), (23.6, 25.9),
]

# Visual style — match existing Manhattan plots
COLORS = {
    "outlier":     "#C0392B",   # red for outliers (same as SNP Manhattan crimson)
    "background":  "#AAAAAA",   # grey for non-outlier windows
    "fsk_peak":    "#F39C12",   # amber for FSK peaks (same as chr08 band in SNP plots)
    "chr07_grey":  "#DDDDDD",   # light grey for chr07 heterochromatic region
    "chr01_purp":  "#E8D5F5",   # very light purple for chr01 clusters
    "ci_band":     "#DDDDDD",   # CI band fill
}
ALPHA_BACK  = 0.25
ALPHA_OUT   = 0.65
POINT_SIZE  = 2
POINT_SIZE_OUT = 5


def load_chr_lengths(ref: str) -> pd.DataFrame:
    df = pd.read_csv(CHR_LENGTHS[ref], sep="\t")
    df = df[df["CHROM"].apply(is_placed)].copy()
    df["chrom"] = df["CHROM"].apply(normalise_chrom)
    df = df[["chrom", "length_bp", "length_Mb"]].sort_values("chrom").reset_index(drop=True)
    return df


def build_genome_coords(chr_df: pd.DataFrame):
    """Assign genome-wide x-offsets to each chromosome."""
    offsets = {}
    gap = 2_000_000   # 2 Mb gap between chromosomes
    pos = 0
    for _, r in chr_df.iterrows():
        offsets[r["chrom"]] = pos
        pos += int(r["length_bp"]) + gap
    return offsets, pos


def load_windows(out_path: Path, outlier_path: Path):
    """Load all windows and mark outliers."""
    df = pd.read_csv(out_path, sep="\t")
    outs = pd.read_csv(outlier_path, sep="\t")
    df["chrom"] = df["chr"].apply(normalise_chrom)
    outs["chrom"] = outs["chr"].apply(normalise_chrom)
    df = df[df["chr"].apply(is_placed)].copy()
    # Mark outliers via merge key (chr + start)
    out_keys = set(zip(outs["chr"], outs["start"].astype(int)))
    df["is_outlier"] = [
        (c, int(s)) in out_keys
        for c, s in zip(df["chr"], df["start"])
    ]
    return df


def load_ci(sex_diff_path: Path, col_mean: str, col_sd: str):
    """Extract genome-mean and genome-SD for CI band from sexDifferences file."""
    df = pd.read_csv(sex_diff_path, sep="\t")
    # Weighted mean across chromosomes
    m_col = [c for c in df.columns if col_mean in c]
    s_col = [c for c in df.columns if col_sd in c]
    if not m_col or not s_col:
        return 0.0, 0.1
    means = df[m_col[0]].values
    sds   = df[s_col[0]].values
    n     = df.iloc[:, -1].values.astype(float)   # last col = n windows
    total = n.sum()
    gm    = float((means * n).sum() / total)
    gs    = float(np.sqrt(((sds**2 + (means - gm)**2) * n).sum() / total))
    return gm, gs


def make_manhattan(run_label: str, metric: str, df: pd.DataFrame,
                   chr_df: pd.DataFrame, offsets: dict,
                   gm: float, gs: float,
                   shade_fsk: bool, shade_chr01: bool) -> plt.Figure:
    """Render one Manhattan plot."""
    fig, ax = plt.subplots(figsize=(18, 5))
    fig.patch.set_facecolor("white")

    genome_len = max(offsets.values()) + chr_df["length_bp"].max()
    ci_lo, ci_hi = gm - 2 * gs, gm + 2 * gs

    # CI band
    ax.axhspan(ci_lo, ci_hi, color=COLORS["ci_band"], alpha=0.5, zorder=1, label="±2 SD CI")
    ax.axhline(gm, color="#999999", lw=0.8, zorder=2)

    # Chr07 heterochromatic region (grey)
    if "chr07" in offsets:
        x0 = offsets["chr07"] + CHR07_HETERO[0] * 1e6
        x1 = offsets["chr07"] + CHR07_HETERO[1] * 1e6
        ax.axvspan(x0, x1, color=COLORS["chr07_grey"], alpha=0.6, zorder=1,
                   label="chr07 9–17 Mb (heterochromatin)")

    # Chr01 outlier clusters (light purple, ZW only)
    if shade_chr01 and "chr01" in offsets:
        for i, (cs, ce) in enumerate(CHR01_CLUSTERS):
            x0 = offsets["chr01"] + cs * 1e6
            x1 = offsets["chr01"] + ce * 1e6
            lbl = "chr01 outlier clusters (heterochromatin)" if i == 0 else None
            ax.axvspan(x0, x1, color=COLORS["chr01_purp"], alpha=0.8, zorder=1, label=lbl)

    # Chr08 FSK peaks (amber, ZW coverage only)
    if shade_fsk and "chr08" in offsets:
        for i, (ps, pe, plbl) in enumerate(FSK_PEAKS_MH1):
            x0 = offsets["chr08"] + ps * 1e6
            x1 = offsets["chr08"] + pe * 1e6
            lbl = f"chr08 FSK peaks" if i == 0 else None
            ax.axvspan(x0, x1, color=COLORS["fsk_peak"], alpha=0.4, zorder=2, label=lbl)

    # Plot windows
    for chrom in sorted(offsets.keys()):
        sub = df[df["chrom"] == chrom]
        if sub.empty:
            continue
        off = offsets[chrom]
        mids = (sub["start"].values + 25000).astype(float) + off
        vals = sub["diff"].values
        is_out = sub["is_outlier"].values

        ax.scatter(mids[~is_out], vals[~is_out],
                   c=COLORS["background"], s=POINT_SIZE, alpha=ALPHA_BACK,
                   linewidths=0, zorder=3)
        ax.scatter(mids[is_out], vals[is_out],
                   c=COLORS["outlier"], s=POINT_SIZE_OUT, alpha=ALPHA_OUT,
                   linewidths=0, zorder=4)

    # Chromosome boundaries and labels
    xticks, xlabels = [], []
    for chrom, off in sorted(offsets.items(), key=lambda x: x[0]):
        cl_row = chr_df[chr_df["chrom"] == chrom]
        if cl_row.empty:
            continue
        clen = int(cl_row["length_bp"].values[0])
        mid  = off + clen / 2
        xticks.append(mid)
        xlabels.append(chrom.replace("chr0", "").replace("chr", ""))
        ax.axvline(off, color="#BBBBBB", lw=0.5, zorder=1)
        ax.axvline(off + clen, color="#BBBBBB", lw=0.5, zorder=1)

    ax.set_xticks(xticks)
    ax.set_xticklabels(xlabels, fontsize=9)
    ax.set_xlim(0, genome_len)
    ax.set_xlabel("Chromosome", fontsize=11)

    ylab = "Coverage diff (heterogametic − homogametic)" if metric == "coverage" \
           else "Heterozygosity diff (heterogametic − homogametic)"
    ax.set_ylabel(ylab, fontsize=10)

    title_map = {
        "FH1_XY_coverage":       "FH1+XY mode — Coverage difference (females homogametic, males heterogametic)",
        "FH1_XY_heterozygosity": "FH1+XY mode — Heterozygosity difference",
        "MH1_ZW_coverage":       "MH1+ZW mode — Coverage difference (males homogametic, females heterogametic)",
        "MH1_ZW_heterozygosity": "MH1+ZW mode — Heterozygosity difference",
    }
    ax.set_title(title_map.get(f"{run_label}_{metric}", f"{run_label} {metric}"), fontsize=12, pad=8)

    # Custom legend
    handles = [
        mpatches.Patch(facecolor=COLORS["ci_band"], label="±2 SD CI"),
        plt.scatter([], [], c=COLORS["outlier"], s=20, label="Outlier window"),
        plt.scatter([], [], c=COLORS["background"], s=10, alpha=0.5, label="Non-outlier window"),
    ]
    if shade_fsk:
        handles.append(mpatches.Patch(facecolor=COLORS["fsk_peak"], alpha=0.4, label="chr08 FSK peaks"))
    handles.append(mpatches.Patch(facecolor=COLORS["chr07_grey"], alpha=0.6, label="chr07 9–17 Mb"))
    if shade_chr01:
        handles.append(mpatches.Patch(facecolor=COLORS["chr01_purp"], alpha=0.8, label="chr01 heterochromatin"))
    ax.legend(handles=handles, fontsize=8, loc="upper right", framealpha=0.9)

    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    return fig


def main() -> None:
    RUNS = [
        {
            "label":        "FH1_XY",
            "ref":          "FH1",
            "dir":          XY_DIR,
            "cov_out":      "diffGenomeCoverage.mismatch.0.0.50000bp.out",
            "cov_outlier":  "diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out",
            "het_out":      "diffHeterozygosity.50000bp.out",
            "het_outlier":  "diffHeterozygosity.50000bp.outlier.out",
            "sex_diff":     "sexDifferences_mean_SD.50000bp.window.tsv",
            "shade_fsk":    False,
            "shade_chr01":  False,
        },
        {
            "label":        "MH1_ZW",
            "ref":          "MH1",
            "dir":          ZW_DIR,
            "cov_out":      "diffGenomeCoverage.mismatch.0.0.50000bp.out",
            "cov_outlier":  "diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out",
            "het_out":      "diffHeterozygosity.50000bp.out",
            "het_outlier":  "diffHeterozygosity.50000bp.outlier.out",
            "sex_diff":     "sexDifferences_mean_SD.50000bp.window.tsv",
            "shade_fsk":    True,
            "shade_chr01":  True,
        },
    ]

    for run in RUNS:
        print(f"\n[{run['label']}] Loading chromosome lengths...", flush=True)
        chr_df  = load_chr_lengths(run["ref"])
        offsets, _ = build_genome_coords(chr_df)

        for metric, out_f, outlier_f, sd_cols in [
            ("coverage",      run["cov_out"], run["cov_outlier"],
             ("Mean genome coverage difference (0 mismatches)",
              "SD genome coverage difference (0 mismatches)")),
            ("heterozygosity", run["het_out"], run["het_outlier"],
             ("Mean heterozygosity difference", "SD heterozygosity difference")),
        ]:
            print(f"  Plotting {metric}...", flush=True)
            df       = load_windows(run["dir"] / out_f, run["dir"] / outlier_f)
            gm, gs   = load_ci(run["dir"] / run["sex_diff"], sd_cols[0], sd_cols[1])
            shade_fsk   = run["shade_fsk"]   and metric == "coverage"
            shade_chr01 = run["shade_chr01"] and metric == "coverage"

            fig = make_manhattan(
                run["label"], metric, df, chr_df, offsets,
                gm, gs, shade_fsk, shade_chr01
            )
            stem = OUT_DIR / f"findzx_manhattan_{run['label']}_{metric}"
            fig.savefig(str(stem) + ".png", dpi=150, bbox_inches="tight")
            fig.savefig(str(stem) + ".pdf", bbox_inches="tight")
            plt.close(fig)
            print(f"    Saved: {stem}.{{png,pdf}}", flush=True)

    print("\nDone.", flush=True)


if __name__ == "__main__":
    main()
