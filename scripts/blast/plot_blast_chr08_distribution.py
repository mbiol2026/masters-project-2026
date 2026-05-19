#!/usr/bin/env python3
"""
plot_blast_chr08_distribution.py

2-panel figure showing BLAST hit distribution of chr08 candidate region
(2 Mb) across all chromosomes in each reference assembly.

Panel A: grouped bar chart (4 refs × 13 chroms) at strictest threshold
Panel B: stacked threshold comparison (MH1 only, 3 stringency levels)

Output: ~/data/plots/blast_chr08peaks_distribution.{pdf,png}
"""

import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

DATA   = Path(__file__).parent.parent
IN_TSV = DATA / "blast_results" / "blast_summaries" / "per_chrom_all_thresholds.tsv"
OUT    = DATA / "plots"

# ── Colours ───────────────────────────────────────────────────────────────────
REF_COLS = {
    "FH1": "#1f77b4",    # dark blue
    "FH2": "#aec7e8",    # light blue
    "MH1": "#ff7f0e",    # dark orange
    "MH2": "#ffbb78",    # light orange
}

# Panel B stacked layers (darkest = strictest threshold, bottom)
LAYER_COLS = {
    "1000bp_95id":          "#d45f00",   # dark orange-red
    "500bp_90id_added":     "#ff9f4a",   # medium orange
    "all_added":            "#ffd9a8",   # pale orange
}

CHROMS_ORDERED = [f"chr_{i:02d}" for i in range(1, 14)]
CHR_LABELS     = [str(i) for i in range(1, 14)]

# Regex to extract canonical chrom name
CHR_RE = re.compile(r"_chr_(\d+)$")


def norm_chrom(s: str) -> str | None:
    m = CHR_RE.search(s)
    if m:
        return f"chr_{int(m.group(1)):02d}"
    return None


def load_data() -> pd.DataFrame:
    df = pd.read_csv(IN_TSV, sep="\t")
    df["chrom_norm"] = df["chromosome"].apply(norm_chrom)
    df = df[df["chrom_norm"].notna()].copy()
    return df


def compute_mh1_rank(df: pd.DataFrame, threshold: str) -> int:
    sub = df[(df["reference"] == "MH1") & (df["threshold"] == threshold)].copy()
    sub = sub.sort_values("hit_count", ascending=False).reset_index(drop=True)
    chr08_row = sub[sub["chrom_norm"] == "chr_08"]
    if chr08_row.empty:
        return -1
    return int(chr08_row.index[0]) + 1   # 1-based rank


def pivot_threshold(df: pd.DataFrame, threshold: str) -> pd.DataFrame:
    sub = df[df["threshold"] == threshold].copy()
    piv = sub.pivot_table(index="chrom_norm", columns="reference",
                          values="hit_count", aggfunc="sum").reindex(CHROMS_ORDERED)
    return piv


def main() -> None:
    df = load_data()

    strict_thr = "1000bp_95id"
    chr08_rank = compute_mh1_rank(df, strict_thr)
    print(f"Chr08 rank on MH1 at {strict_thr}: {chr08_rank}/13", flush=True)

    # ── Panel A data ──────────────────────────────────────────────────────────
    piv_strict = pivot_threshold(df, strict_thr)
    refs       = ["FH1", "FH2", "MH1", "MH2"]
    n_chroms   = len(CHROMS_ORDERED)
    n_refs     = len(refs)
    group_w    = 0.8
    bar_w      = group_w / n_refs

    # ── Panel B data (MH1 only, stacked layers) ───────────────────────────────
    mh1_all    = df[(df["reference"] == "MH1") & (df["threshold"] == "all")
                    ].set_index("chrom_norm")["hit_count"].reindex(CHROMS_ORDERED).fillna(0)
    mh1_500    = df[(df["reference"] == "MH1") & (df["threshold"] == "500bp_90id")
                    ].set_index("chrom_norm")["hit_count"].reindex(CHROMS_ORDERED).fillna(0)
    mh1_1000   = df[(df["reference"] == "MH1") & (df["threshold"] == strict_thr)
                    ].set_index("chrom_norm")["hit_count"].reindex(CHROMS_ORDERED).fillna(0)

    # Stacked layers: bottom = 1000bp, middle = 500bp added, top = all added
    layer_1000 = mh1_1000.values
    layer_500  = (mh1_500 - mh1_1000).clip(lower=0).values
    layer_all  = (mh1_all - mh1_500).clip(lower=0).values

    # ── Figure ────────────────────────────────────────────────────────────────
    fig, (ax_a, ax_b) = plt.subplots(2, 1, figsize=(14, 10))
    fig.patch.set_facecolor("white")

    xs = np.arange(n_chroms)

    # ─────────────────── PANEL A ─────────────────────────────────────────────
    ax = ax_a
    chr08_idx = CHROMS_ORDERED.index("chr_08")

    for ri, ref in enumerate(refs):
        offsets   = xs - group_w/2 + (ri + 0.5) * bar_w
        heights   = piv_strict[ref].fillna(0).values if ref in piv_strict.columns \
                    else np.zeros(n_chroms)
        col       = REF_COLS[ref]

        # Standard bars
        bars = ax.bar(offsets, heights, width=bar_w * 0.92,
                      color=col, edgecolor="none", linewidth=0, label=ref)

        # chr08: add red border
        chr08_bar = ax.bar(offsets[chr08_idx], heights[chr08_idx],
                           width=bar_w * 0.92,
                           color=col, edgecolor="#C0392B", linewidth=1.8,
                           zorder=5)

    # chr08 bracket annotation
    chr08_x_left  = chr08_idx - group_w/2
    chr08_x_right = chr08_idx + group_w/2
    ymax_a = float(piv_strict.fillna(0).values.max())

    ax.annotate(
        f"chr08: ranks {chr08_rank}/13 on MH1 (self-reference)\n"
        "Candidate region sequence is widely shared,\nnot chr08-specific",
        xy=(chr08_idx, ymax_a * 0.55),
        xytext=(chr08_idx + 2.2, ymax_a * 0.88),
        fontsize=8, ha="left", va="top",
        color="#C0392B",
        arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.2,
                        connectionstyle="arc3,rad=0.25"),
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                  edgecolor="#C0392B", alpha=0.9),
    )

    # Light column shading for chr08
    ax.axvspan(chr08_idx - group_w/2 - 0.05,
               chr08_idx + group_w/2 + 0.05,
               color="#FDECEA", alpha=0.5, zorder=0)

    ax.set_xticks(xs)
    ax.set_xticklabels(CHR_LABELS, fontsize=9)
    ax.set_ylabel("BLAST hit count", fontsize=10)
    ax.set_title("Panel A — Hit distribution per chromosome (threshold: ≥1000 bp, ≥95% identity)",
                 fontsize=11, loc="left", pad=6)
    ax.legend(title="Reference", fontsize=9, title_fontsize=9,
              loc="upper right", framealpha=0.9)
    ax.yaxis.set_major_formatter(
        matplotlib.ticker.FuncFormatter(lambda x, _: f"{int(x/1000)}k" if x >= 1000 else str(int(x)))
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlim(-0.6, n_chroms - 0.4)

    # ─────────────────── PANEL B ─────────────────────────────────────────────
    ax = ax_b

    ax.bar(xs, layer_1000, width=0.65,
           color=LAYER_COLS["1000bp_95id"],  edgecolor="none",
           label="≥1000 bp, ≥95% id (strictest)")
    ax.bar(xs, layer_500, width=0.65, bottom=layer_1000,
           color=LAYER_COLS["500bp_90id_added"], edgecolor="none",
           label="≥500 bp, ≥90% id (added)")
    ax.bar(xs, layer_all, width=0.65, bottom=layer_1000 + layer_500,
           color=LAYER_COLS["all_added"], edgecolor="none",
           label="No filter (added)")

    # chr08 border in Panel B
    for layer, bot in [(layer_1000, np.zeros(n_chroms)),
                       (layer_500,  layer_1000),
                       (layer_all,  layer_1000 + layer_500)]:
        ax.bar(chr08_idx, layer[chr08_idx], width=0.65,
               bottom=bot[chr08_idx],
               color="none", edgecolor="#C0392B", linewidth=1.8, zorder=5)

    # Annotation: chr08 rank
    ymax_b = float((mh1_all).max())
    ax.annotate(
        f"chr08: {int(mh1_1000['chr_08']):,} hits survive strictest threshold\n"
        "Genome-wide scatter maintained at all stringency levels",
        xy=(chr08_idx, float(mh1_all["chr_08"]) * 0.5),
        xytext=(chr08_idx + 2.0, ymax_b * 0.82),
        fontsize=8, ha="left", va="top",
        color="#C0392B",
        arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.2,
                        connectionstyle="arc3,rad=-0.2"),
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white",
                  edgecolor="#C0392B", alpha=0.9),
    )
    ax.axvspan(chr08_idx - 0.38, chr08_idx + 0.38,
               color="#FDECEA", alpha=0.5, zorder=0)

    ax.set_xticks(xs)
    ax.set_xticklabels(CHR_LABELS, fontsize=9)
    ax.set_xlabel("Chromosome", fontsize=10)
    ax.set_ylabel("BLAST hit count (MH1 reference)", fontsize=10)
    ax.set_title("Panel B — Stringency comparison (MH1 self-reference only)",
                 fontsize=11, loc="left", pad=6)
    ax.legend(fontsize=9, loc="upper right", framealpha=0.9)
    ax.yaxis.set_major_formatter(
        matplotlib.ticker.FuncFormatter(lambda x, _: f"{int(x/1000)}k" if x >= 1000 else str(int(x)))
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlim(-0.6, n_chroms - 0.4)

    # ── Shared title ──────────────────────────────────────────────────────────
    fig.suptitle(
        "BLAST hits from chr08 candidate region (2 Mb) against reference assemblies\n"
        "Queries: FSK k-mer peak windows from MH1 chr08 (12–14 Mb and 25–27 Mb)",
        fontsize=12, y=1.01,
    )

    fig.tight_layout(h_pad=1.2)

    out_stem = OUT / "blast_chr08peaks_distribution"
    fig.savefig(str(out_stem) + ".png", dpi=300, bbox_inches="tight")
    fig.savefig(str(out_stem) + ".pdf",           bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_stem}.{{png,pdf}}", flush=True)

    # ── Print table for verification ──────────────────────────────────────────
    print(f"\n=== MH1 chr ranks at {strict_thr} ===")
    mh1_strict = df[(df["reference"] == "MH1") & (df["threshold"] == strict_thr)
                    ].set_index("chrom_norm")["hit_count"].reindex(CHROMS_ORDERED)
    ranked = mh1_strict.sort_values(ascending=False)
    for rank, (chrom, hits) in enumerate(ranked.items(), 1):
        marker = " ←" if chrom == "chr_08" else ""
        print(f"  {rank:2d}. {chrom}: {int(hits):>6,}{marker}")


if __name__ == "__main__":
    main()
