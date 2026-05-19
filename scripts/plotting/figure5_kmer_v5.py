#!/usr/bin/env python3
"""
figure5_kmer_v5.py — K-mer FSK/MSK density, 3 rows × 2 cols.

Layout:
  (A) MH1 FSK genome-wide  |  (B) MH2 FSK genome-wide
  (C) MH1 FSK chr08 zoom   |  (D) MH2 FSK chr08 zoom
  (E) MH1 MSK genome-wide  |  (F) MH2 MSK genome-wide

v5 style changes vs v3:
  - No alternating grey/white chromosome bands
  - Dashed vertical lines at each chromosome boundary
  - Single solid grey band on the highlighted chromosome per panel
      FSK panels → chr08 highlighted
      MSK panels → chr11 highlighted
  - No star annotations (removed per spec)
  - No chromosome annotation text on genome-wide panels
  - Log10 y-axis throughout
  - Peak 1 / Peak 2 text labels at axis-relative y=0.92

Peak coordinates:
  MH1 chr08: Peak 1 = 12.99–13.99 Mb;  Peak 2 = 25.53–26.53 Mb
  MH2 chr08: Peak 1 = 26.99–27.99 Mb   (synteny-shifted; Peak 2 not
              defined for MH2 — excluded from regional density analysis)
"""

from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import pandas as pd

BASE = Path(__file__).resolve().parent.parent.parent
CHRDIR  = BASE / "chr_sizes"
KMERDIR = BASE / "kmer_pipeline/windows"
OUT     = BASE / "plots/final"

FSK_COL   = "#1f77b4"
MSK_COL   = "#ff7f0e"
BAND_COL  = "#aec7e8"   # light blue for Peak 1/2
HIGHLIGHT = "#d9d9d9"   # solid grey for the highlighted chromosome
DASH_COL  = "#999999"   # dashed chromosome boundary lines

DOT_S = 10
ALPHA = 0.60

REFS = {
    "MH1": {
        "prefix":     "Urtica_dioica_male_H1",
        "chrlen":     "MH1_chr_lengths.tsv",
        "fsk_peaks":  [(12.99, 13.99, "Peak 1"), (25.53, 26.53, "Peak 2")],
        "chr08_xlim": (0, 42),
    },
    "MH2": {
        "prefix":     "Urtica_dioica_male_H2",
        "chrlen":     "MH2_chr_lengths.tsv",
        "fsk_peaks":  [(26.99, 27.99, "Peak 1")],   # Peak 2 not defined on MH2
        "chr08_xlim": (0, 51),
    },
}

HIGHLIGHT_CHR = {"fsk": "chr08", "msk": "chr11"}


# ── helpers ────────────────────────────────────────────────────────────────────

def build_layout(ref: str):
    """Return offsets, ordered chroms, lengths, total genome span."""
    cfg = REFS[ref]
    df  = pd.read_csv(CHRDIR / cfg["chrlen"], sep="\t")
    # keep only chr_01 … chr_13
    placed = df[df["CHROM"].str.match(
        rf"^{re.escape(cfg['prefix'])}_chr_\d+$"
    )].copy()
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


def load_bed_gw(path: Path, offsets: dict) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", header=None,
                     names=["chrom", "start", "end", "count"])
    df = df[(df["chrom"].isin(offsets)) & (df["count"] > 0)].copy()
    df["x"] = df["chrom"].map(offsets) + (df["start"] + df["end"]) / 2
    return df


def load_bed_chr08(path: Path, prefix: str) -> pd.DataFrame:
    tag = f"{prefix}_chr_08"
    df  = pd.read_csv(path, sep="\t", header=None,
                      names=["chrom", "start", "end", "count"])
    df  = df[(df["chrom"] == tag) & (df["count"] > 0)].copy()
    df["mid_mb"] = (df["start"] + df["end"]) / 2 / 1e6
    return df


def setup_log_yaxis(ax, ymax: float):
    ax.set_yscale("log")
    ax.set_ylim(0.7, ymax * 5)
    ax.yaxis.set_major_formatter(ticker.ScalarFormatter())
    ax.yaxis.set_major_locator(ticker.LogLocator(base=10, numticks=5))
    ax.yaxis.set_minor_locator(ticker.NullLocator())
    ax.tick_params(axis="y", labelsize=8)


# ── panel drawing ───────────────────────────────────────────────────────────────

def draw_gw(ax, df: pd.DataFrame, color: str, offsets: dict,
            chroms: list, lengths: dict, total_bp: int,
            highlight_chr_num: int, panel_label: str, title: str):
    """Genome-wide panel with dashed boundaries and one highlighted chromosome."""

    # Find the full tag for the highlighted chromosome
    highlight_tag = next(
        (c for c in chroms
         if re.search(r"chr_(\d+)$", c) and int(re.search(r"(\d+)$", c).group()) == highlight_chr_num),
        None
    )

    # Highlighted chromosome solid band (lowest zorder)
    if highlight_tag:
        x0 = offsets[highlight_tag] / 1e6
        x1 = (offsets[highlight_tag] + lengths[highlight_tag]) / 1e6
        ax.axvspan(x0, x1, color=HIGHLIGHT, alpha=0.35, zorder=0, lw=0)

    # Dashed vertical lines at each chromosome boundary (not at genome start)
    for ch in chroms[1:]:      # skip first (left axis edge)
        xb = offsets[ch] / 1e6
        ax.axvline(xb, color=DASH_COL, lw=0.7, ls="--", alpha=0.5, zorder=1)

    # Data scatter
    if not df.empty:
        ax.scatter(df["x"] / 1e6, df["count"],
                   c=color, s=DOT_S, alpha=ALPHA, linewidths=0,
                   rasterized=True, zorder=2)

    # Log y-axis
    ymax = df["count"].max() if not df.empty else 10
    setup_log_yaxis(ax, ymax)

    # X-axis: chromosome midpoint labels
    tick_pos    = [(offsets[c] + lengths[c] / 2) / 1e6 for c in chroms]
    tick_labels = [short_chrom(c) for c in chroms]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels(tick_labels, rotation=45, ha="right", fontsize=6.5)
    ax.set_xlim(-total_bp * 0.005 / 1e6, total_bp * 1.005 / 1e6)

    ax.set_ylabel("K-mer hits / 25 kb\n(log scale)", fontsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", which="major", linewidth=0.3, alpha=0.4, zorder=1)

    ax.text(0.01, 0.98, panel_label, transform=ax.transAxes,
            fontsize=11, fontweight="bold", va="top")
    ax.set_title(title, fontsize=9.5, pad=5)


def draw_chr08_zoom(ax, df: pd.DataFrame, color: str, peaks: list,
                    xlim: tuple, panel_label: str, title: str):
    """chr08 zoom panel with Peak 1 / Peak 2 highlighted."""

    # Data scatter
    if not df.empty:
        ax.scatter(df["mid_mb"], df["count"],
                   c=color, s=DOT_S, alpha=ALPHA, linewidths=0,
                   rasterized=True, zorder=2)

    # Log y-axis
    ymax = df["count"].max() if not df.empty else 10
    setup_log_yaxis(ax, ymax)

    # Peak bands + labels — placed at fixed axis-fraction y=0.92
    for ps, pe, label in peaks:
        ax.axvspan(ps, pe, color=BAND_COL, alpha=0.25, zorder=0, lw=0)
        ax.text((ps + pe) / 2, 0.92, label,
                transform=ax.get_xaxis_transform(),
                ha="center", va="top",
                fontsize=8, color="#1a5276", fontweight="bold")

    ax.set_xlim(*xlim)
    ax.set_xticks(range(int(xlim[0]), int(xlim[1]) + 1, 5))
    ax.set_xticklabels([str(x) for x in range(int(xlim[0]), int(xlim[1]) + 1, 5)],
                       fontsize=8)
    ax.set_xlabel("Position on chr08 (Mb)", fontsize=9)
    ax.set_ylabel("FSK hits / 25 kb\n(log scale)", fontsize=9)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", which="major", linewidth=0.3, alpha=0.4, zorder=1)

    ax.text(0.01, 0.98, panel_label, transform=ax.transAxes,
            fontsize=11, fontweight="bold", va="top")
    ax.set_title(title, fontsize=9.5, pad=5)


# ── main ───────────────────────────────────────────────────────────────────────

def main():
    fig, axes = plt.subplots(3, 2, figsize=(14, 10))
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(hspace=0.65, wspace=0.28,
                        left=0.08, right=0.98, top=0.96, bottom=0.08)

    panel_labels = [["(A)", "(B)"], ["(C)", "(D)"], ["(E)", "(F)"]]

    for ci, ref in enumerate(["MH1", "MH2"]):
        cfg    = REFS[ref]
        prefix = cfg["prefix"]
        offsets, chroms, lengths, total_bp = build_layout(ref)

        fsk_path = KMERDIR / f"genome.FSK_density.{ref}.bed"
        msk_path = KMERDIR / f"genome.MSK_density.{ref}.bed"

        fsk_gw = load_bed_gw(fsk_path, offsets)
        msk_gw = load_bed_gw(msk_path, offsets)
        fsk_c8 = load_bed_chr08(fsk_path, prefix)

        # Row 0 — FSK genome-wide
        draw_gw(axes[0, ci], fsk_gw, FSK_COL, offsets, chroms, lengths, total_bp,
                highlight_chr_num=8,
                panel_label=panel_labels[0][ci],
                title=f"{ref} — FSK, genome-wide")

        # Row 1 — FSK chr08 zoom
        draw_chr08_zoom(axes[1, ci], fsk_c8, FSK_COL,
                        peaks=cfg["fsk_peaks"],
                        xlim=cfg["chr08_xlim"],
                        panel_label=panel_labels[1][ci],
                        title=f"{ref} — FSK, chr08 zoom")

        # Row 2 — MSK genome-wide
        draw_gw(axes[2, ci], msk_gw, MSK_COL, offsets, chroms, lengths, total_bp,
                highlight_chr_num=11,
                panel_label=panel_labels[2][ci],
                title=f"{ref} — MSK, genome-wide")

    for ext in ("pdf", "png"):
        path = OUT / f"figure5_kmer_v5.{ext}"
        fig.savefig(path, dpi=300, bbox_inches="tight")
        print(f"Saved: {path}")
    plt.close(fig)


if __name__ == "__main__":
    main()
