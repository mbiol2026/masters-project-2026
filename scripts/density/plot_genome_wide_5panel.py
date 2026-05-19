#!/usr/bin/env python3
"""
plot_genome_wide_5panel.py  (Task L)

Genome-wide 5-panel composite figure.
All panels share the genome-wide x-axis (chromosome position in Mb,
with chromosome boundaries marked).

Panel 1: FSK k-mer density (BLUE) + MSK k-mer density (ORANGE)
Panel 2: SNP density — female (BLUE) + male (ORANGE) [strict_max0, FH1+MH1 avg]
Panel 3: findZX coverage difference (MH1+ZW, signed; F-biased=BLUE, M-biased=ORANGE)
Panel 4: findZX heterozygosity difference (MH1+ZW, signed)
Panel 5: TE coverage fraction + gene density (two thin sub-tracks, FH1 shown)

Highlighted regions:
  chr07 9–17 Mb: light grey (heterochromatin)
  chr08 12–14 Mb, 25–27 Mb: gold (FSK peaks, MH1 coords approx)
  chr07 26–27 Mb: very light purple (0011-class cluster)
  chr01 outlier clusters: very light grey (mapping artefacts)

Output:
  ~/data/plots/genome_wide_density_5panel.{pdf,png}
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from normalise_chrom_names import normalise_chrom, is_placed

DATA    = Path(__file__).parent.parent
KDIR    = DATA / "kmer_pipeline" / "windows"
SNPDIR  = DATA / "snp_pipeline"
FXDIR   = DATA / "findzx_results" / "MH1_ZW" / "tables"
CHRDIR  = DATA / "chr_sizes"
DEN100  = DATA / "summaries" / "te_gene_density" / "per_window"
OUT_DIR = DATA / "plots"

COL_F = "#1f77b4"; COL_M = "#ff7f0e"; COL_CI = "#DDDDDD"

# Genome-wide x-axis configuration (MH1 chromosome lengths for consistent axis)
GAP_MB = 2.0   # gap between chromosomes


def load_chr_lengths():
    df = pd.read_csv(CHRDIR / "MH1_chr_lengths.tsv", sep="\t")
    df = df[df["CHROM"].apply(is_placed)].copy()
    df["chrom"] = df["CHROM"].apply(normalise_chrom)
    df = df.sort_values("chrom").reset_index(drop=True)
    return df


def build_offsets(chr_df):
    offsets = {}
    pos = 0.0
    for _, r in chr_df.iterrows():
        offsets[r["chrom"]] = pos
        pos += r["length_Mb"] + GAP_MB
    return offsets, pos


def load_kmer_genome(bed_fname: str) -> pd.DataFrame:
    df = pd.read_csv(KDIR / bed_fname, sep="\t", header=None,
                     names=["chrom_long", "start", "end", "count"])
    df = df[df["chrom_long"].apply(is_placed)].copy()
    df["chrom"] = df["chrom_long"].apply(normalise_chrom)
    df["mid_mb"] = (df["start"] + df["end"]) / 2 / 1e6
    return df


def load_snp_genome(run_dir: str, sex: str) -> pd.DataFrame:
    path = SNPDIR / run_dir / f"{sex}_specific_windows_10kb_5kb.bed"
    if not path.exists():
        return pd.DataFrame(columns=["chrom", "mid_mb", "count"])
    df = pd.read_csv(path, sep="\t", header=None,
                     names=["chrom_long", "start", "end", "count"])
    df = df[df["chrom_long"].apply(is_placed)].copy()
    df["chrom"] = df["chrom_long"].apply(normalise_chrom)
    df["mid_mb"] = (df["start"] + df["end"]) / 2 / 1e6
    return df


def load_findzx_genome(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df = df[df["chr"].apply(is_placed)].copy()
    df["chrom"] = df["chr"].apply(normalise_chrom)
    df["mid_mb"] = (df["start"] + df["end"]) / 2 / 1e6
    return df


def load_density_genome(hap: str, feature: str) -> pd.DataFrame:
    path = DEN100 / f"{feature}_density_{hap}.tsv"
    if not path.exists():
        return pd.DataFrame()
    df = pd.read_csv(path, sep="\t")
    df["mid_mb"] = (df["window_start"] + df["window_end"]) / 2 / 1e6
    return df


def place_on_xaxis(df: pd.DataFrame, offsets: dict) -> pd.Series:
    """Map chrom + mid_mb to genome-wide x position."""
    return df.apply(
        lambda r: offsets.get(r["chrom"], np.nan) + r["mid_mb"]
        if r["chrom"] in offsets else np.nan, axis=1)


def add_highlights(ax, offsets):
    # chr07 9-17 Mb heterochromatin (grey)
    if "chr07" in offsets:
        ax.axvspan(offsets["chr07"] + 9.0, offsets["chr07"] + 17.0,
                   color="#DDDDDD", alpha=0.5, zorder=1)
    # chr08 FSK peaks (gold, ~MH1 coords mapped to genome axis)
    if "chr08" in offsets:
        ax.axvspan(offsets["chr08"] + 12.0, offsets["chr08"] + 14.0,
                   color="#F39C12", alpha=0.35, zorder=1)
        ax.axvspan(offsets["chr08"] + 25.0, offsets["chr08"] + 27.0,
                   color="#F39C12", alpha=0.35, zorder=1)
    # chr07 26-27 Mb 0011 cluster (light purple)
    if "chr07" in offsets:
        ax.axvspan(offsets["chr07"] + 26.0, offsets["chr07"] + 27.0,
                   color="#E8D5F5", alpha=0.7, zorder=1)
    # chr01 outlier clusters (very light grey)
    for cs, ce in [(43.9, 47.4), (32.2, 36.3), (40.9, 44.4), (23.6, 25.9)]:
        if "chr01" in offsets:
            ax.axvspan(offsets["chr01"] + cs, offsets["chr01"] + ce,
                       color="#F5F5F5", alpha=0.8, zorder=1)


def add_chr_labels(ax, offsets, chr_df, genome_len):
    for _, r in chr_df.iterrows():
        chrom = r["chrom"]
        if chrom not in offsets:
            continue
        off = offsets[chrom]
        clen = r["length_Mb"]
        mid  = off + clen / 2
        lbl  = chrom.replace("chr0", "").replace("chr", "")
        ax.axvline(off, color="#BBBBBB", lw=0.4, zorder=0)
        ax.text(mid, ax.get_ylim()[0], lbl, ha="center", va="bottom",
                fontsize=7, color="#555555", rotation=0,
                transform=ax.get_xaxis_transform())


def main():
    print("Loading chromosome lengths ...", flush=True)
    chr_df  = load_chr_lengths()
    offsets, genome_len = build_offsets(chr_df)

    print("Loading k-mer data ...", flush=True)
    fsk_mh1 = load_kmer_genome("genome.FSK_density.MH1.bed")
    fsk_fh1 = load_kmer_genome("genome.FSK_density.FH1.bed")
    msk_mh1 = load_kmer_genome("genome.MSK_density.MH1.bed")
    msk_fh1 = load_kmer_genome("genome.MSK_density.FH1.bed")

    # Average FSK/MSK across FH1 and MH1 (aligning by chrom+window)
    def avg_kmer(df1, df2):
        d1 = df1[["chrom", "start", "mid_mb", "count"]].copy()
        d2 = df2[["chrom", "start", "mid_mb", "count"]].copy()
        m = d1.merge(d2, on=["chrom", "start", "mid_mb"],
                     suffixes=("_a", "_b"), how="outer").fillna(0)
        m["count"] = (m["count_a"] + m["count_b"]) / 2
        return m[["chrom", "mid_mb", "count"]]
    fsk_avg = avg_kmer(fsk_fh1, fsk_mh1)
    msk_avg = avg_kmer(msk_fh1, msk_mh1)

    print("Loading SNP data ...", flush=True)
    snp_f_11 = load_snp_genome("mh1_analysis/1-1_run_strict_max0", "female")
    snp_m_11 = load_snp_genome("mh1_analysis/1-1_run_strict_max0", "male")
    snp_f_01 = load_snp_genome("mh1_analysis/0-1_run_strict_max0", "female")
    snp_m_01 = load_snp_genome("mh1_analysis/0-1_run_strict_max0", "male")

    print("Loading findZX data ...", flush=True)
    fzx_cov = load_findzx_genome(
        FXDIR / "diffGenomeCoverage.mismatch.0.0.50000bp.out")
    fzx_het = load_findzx_genome(
        FXDIR / "diffHeterozygosity.50000bp.out")

    print("Loading TE/gene density ...", flush=True)
    te_fh1  = load_density_genome("FH1", "te")
    gen_fh1 = load_density_genome("FH1", "gene")

    # ── Place on genome x-axis ──────────────────────────────────────────────
    for df in [fsk_avg, msk_avg, snp_f_11, snp_m_11, snp_f_01, snp_m_01,
               fzx_cov, fzx_het, te_fh1, gen_fh1]:
        if not df.empty:
            df["x"] = place_on_xaxis(df, offsets)
            df.dropna(subset=["x"], inplace=True)

    # ── Build figure ──────────────────────────────────────────────────────
    fig, axes = plt.subplots(5, 1, figsize=(18, 14),
                              gridspec_kw={"height_ratios": [1, 1.2, 1, 1, 1.2]},
                              sharex=True)
    fig.patch.set_facecolor("white")

    # Panel 1: K-mer density
    ax = axes[0]
    add_highlights(ax, offsets)
    if not fsk_avg.empty:
        ax.fill_between(fsk_avg["x"], fsk_avg["count"],
                        color=COL_F, alpha=0.6, label="FSK (avg FH1+MH1)")
    if not msk_avg.empty:
        ax.fill_between(msk_avg["x"], msk_avg["count"],
                        color=COL_M, alpha=0.6, label="MSK (avg FH1+MH1)")
    ax.set_ylabel("K-mer hits\n/ window", fontsize=9)
    ax.legend(fontsize=8, loc="upper right")
    ax.set_title("Genome-wide signal overview (5 panels, MH1 chromosome coordinates)",
                 fontsize=12)

    # Panel 2: SNP density (0011 female + 0001 female)
    ax = axes[1]
    add_highlights(ax, offsets)
    for df, col, ls, lbl in [
        (snp_f_11, COL_F, "-",  "Female 0011 (strict)"),
        (snp_f_01, COL_F, "--", "Female 0001 (strict)"),
        (snp_m_11, COL_M, "-",  "Male 0011 (strict)"),
        (snp_m_01, COL_M, "--", "Male 0001 (strict)"),
    ]:
        if not df.empty:
            ax.plot(df["x"], df["count"], color=col, lw=0.6, ls=ls,
                    alpha=0.7, label=lbl)
    ax.set_ylabel("SNP sites\n/ window", fontsize=9)
    ax.legend(fontsize=7, loc="upper right", ncol=2)

    # Panel 3: findZX coverage
    ax = axes[2]
    add_highlights(ax, offsets)
    if not fzx_cov.empty:
        pos = fzx_cov["diff"] >= 0
        ax.fill_between(fzx_cov["x"], fzx_cov["diff"].where(pos, 0),
                        color=COL_F, alpha=0.7, label="F-biased")
        ax.fill_between(fzx_cov["x"], fzx_cov["diff"].where(~pos, 0),
                        color=COL_M, alpha=0.7, label="M-biased")
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set_ylabel("Coverage diff\n(het−hom)", fontsize=9)
    ax.legend(fontsize=8, loc="upper right")

    # Panel 4: findZX heterozygosity
    ax = axes[3]
    add_highlights(ax, offsets)
    if not fzx_het.empty:
        pos = fzx_het["diff"] >= 0
        ax.fill_between(fzx_het["x"], fzx_het["diff"].where(pos, 0),
                        color=COL_F, alpha=0.7, label="F-biased")
        ax.fill_between(fzx_het["x"], fzx_het["diff"].where(~pos, 0),
                        color=COL_M, alpha=0.7, label="M-biased")
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set_ylabel("Het. diff\n(het−hom)", fontsize=9)
    ax.legend(fontsize=8, loc="upper right")

    # Panel 5: TE + gene density (FH1)
    ax = axes[4]
    add_highlights(ax, offsets)
    ax2 = ax.twinx()
    if not te_fh1.empty:
        ax.fill_between(te_fh1["x"], te_fh1["bp_coverage_fraction"],
                        color="#B44A4A", alpha=0.4, label="TE coverage (FH1)")
    if not gen_fh1.empty:
        ax2.fill_between(gen_fh1["x"], gen_fh1["density"],
                         color="#4A7FB4", alpha=0.4, label="Gene density (FH1)")
    ax.set_ylabel("TE bp fraction", fontsize=9, color="#B44A4A")
    ax2.set_ylabel("Gene density (/Mb)", fontsize=9, color="#4A7FB4")
    ax.legend(fontsize=8, loc="upper left")
    ax2.legend(fontsize=8, loc="upper right")

    # X-axis ticks and labels
    xticks, xlabels = [], []
    for _, r in chr_df.iterrows():
        chrom = r["chrom"]
        if chrom not in offsets:
            continue
        mid = offsets[chrom] + r["length_Mb"] / 2
        xticks.append(mid)
        xlabels.append(chrom.replace("chr0", "").replace("chr", ""))
        axes[-1].axvline(offsets[chrom], color="#BBBBBB", lw=0.4)
    axes[-1].set_xticks(xticks)
    axes[-1].set_xticklabels(xlabels, fontsize=9)
    axes[-1].set_xlabel("Chromosome", fontsize=11)
    axes[-1].set_xlim(0, genome_len)

    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)

    # Legend for highlights
    hl = [
        mpatches.Patch(facecolor="#F39C12", alpha=0.4, label="chr08 FSK peaks"),
        mpatches.Patch(facecolor="#DDDDDD", alpha=0.5, label="chr07 9–17 Mb (heterochromatin)"),
        mpatches.Patch(facecolor="#E8D5F5", alpha=0.7, label="chr07 26–27 Mb (0011 cluster)"),
    ]
    fig.legend(handles=hl, fontsize=8, loc="upper center",
               bbox_to_anchor=(0.5, 1.01), ncol=3, framealpha=0.9)

    fig.tight_layout(h_pad=0.3)

    out_stem = OUT_DIR / "genome_wide_density_5panel"
    fig.savefig(str(out_stem) + ".png", dpi=150, bbox_inches="tight")
    fig.savefig(str(out_stem) + ".pdf",           bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_stem}.{{png,pdf}}")


if __name__ == "__main__":
    main()
