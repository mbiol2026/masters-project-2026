#!/usr/bin/env python3
"""
SNP Manhattan plots — 2x2 threshold-sensitivity grid (v3).

Four output figures:
  plots/snp_manhattan_relaxed_max1.{png,pdf}
  plots/snp_manhattan_relaxed_max0.{png,pdf}
  plots/snp_manhattan_strict_max1.{png,pdf}
  plots/snp_manhattan_strict_max0.{png,pdf}

Layout:  2x2 panel grid  (FH1 top, MH1 bottom; 0001 left, 0011 right)
Legend:  horizontal strip below panels, above caption text
Caption: top-3 female peaks per panel listed at bottom (fontsize 9)

Design choices:
  - All four panels in a figure share the same y-axis scale.
  - Band alpha = 0.15 (subtle hint, not dominant shading).
  - Only female-specific chr08/chr09 stars unless male signal ≥ 10 sites.
  - Stars shown/labelled only if n ≥ 5; omitted entirely if n < 5.
  - Chr08 stars only for peaks at position > 5 Mb (excludes pericentromeric region).
  - Label placed below star when peak is in top 70 % of y-axis (avoids title overlap).
  - Dot size s = 9, alpha = 0.7.
"""

import sys
sys.path.insert(0, "/path/to/data/scripts")

import re
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path
from normalise_chrom_names import is_placed

matplotlib.use("Agg")

BASE = Path(__file__).resolve().parent.parent.parent
SNPDIR = BASE / "snp_pipeline"
CHRDIR = BASE / "chr_sizes"
OUTDIR = BASE / "plots"
OUTDIR.mkdir(exist_ok=True)

# ── Colours ───────────────────────────────────────────────────────────────────
FEM_COL   = "#0072B2"
MALE_COL  = "#E69F00"
CHR08_COL = "#CC2200"
CHR09_COL = "#157A6E"
CHR08_BG  = "#FFC300"
CHR09_BG  = "#2CA02C"
SHADE     = "#EBEBEB"

FIG_W, FIG_H = 11, 9
DPI          = 300
DOT_S        = 9
DOT_ALPHA    = 0.70
STAR_SIZE_08 = 90
STAR_SIZE_09 = 70
MIN_STAR     = 5     # omit star entirely if peak window < this
MIN_MALE_08  = 10    # minimum male-specific sites to annotate chr08 male peak
CHR08_MIN_MB = 5.0   # ignore chr08 peaks below this position (pericentromeric)

# ── Chromosome layout ─────────────────────────────────────────────────────────
def build_layout(ref):
    df = pd.read_csv(CHRDIR / f"{ref}_chr_lengths.tsv", sep="\t")
    placed = df[df["CHROM"].str.contains(r"_chr_\d+$", regex=True)].copy()
    placed["_n"] = placed["CHROM"].str.extract(r"(\d+)$").astype(int)
    placed = placed.sort_values("_n").reset_index(drop=True)
    offsets, lengths = {}, {}
    offset = 0
    for _, row in placed.iterrows():
        offsets[row["CHROM"]] = offset
        lengths[row["CHROM"]] = row["length_bp"]
        offset += row["length_bp"]
    return offsets, list(placed["CHROM"]), lengths


def short(full):
    m = re.search(r"chr_(\d+)$", full)
    return f"chr{int(m.group(1)):02d}" if m else full


# ── Window loading ────────────────────────────────────────────────────────────
def load_windows(bed_path, offsets, chrom_set):
    if not bed_path.exists():
        return pd.DataFrame(columns=["chrom","start","end","count","global_x"])
    df = pd.read_csv(bed_path, sep="\t", header=None,
                     names=["chrom","start","end","count"])
    df = df[(df["chrom"].isin(chrom_set)) & (df["count"] > 0)].copy()
    df["global_x"] = df["chrom"].map(offsets) + (df["start"] + df["end"]) / 2
    return df


def peak_on_chrom(df, chrom_name, offsets):
    sub = df[df["chrom"] == chrom_name] if not df.empty else pd.DataFrame()
    if sub.empty:
        return None
    peak = sub.loc[sub["count"].idxmax()]
    return {
        "global_x": float(peak["global_x"]),
        "local_mb": (float(peak["global_x"]) - offsets[chrom_name]) / 1e6,
        "count":    int(peak["count"]),
    }


def top_n_by_chrom(df, n, offsets):
    """Top n chromosomes by peak window count; returns list of (chr_short, count, local_mb)."""
    if df.empty or offsets is None:
        return []
    idx = df.groupby("chrom")["count"].idxmax()
    peaks = df.loc[idx].copy()
    peaks["local_mb"] = (peaks["global_x"] - peaks["chrom"].map(offsets)) / 1e6
    peaks["chr_short"] = peaks["chrom"].apply(short)
    return [(r["chr_short"], int(r["count"]), r["local_mb"])
            for _, r in peaks.nlargest(n, "count").iterrows()]


# ── Draw one panel (shared y-ceiling passed in) ───────────────────────────────
def draw_panel(ax, fem_df, mal_df, offsets, chroms, lengths,
               title, chr08_name, chr09_name, y_ceil,
               show_xlabel=False):

    total_bp = sum(lengths[c] for c in chroms)

    # Subtle background bands
    for i, ch in enumerate(chroms):
        x0 = offsets[ch] / 1e6
        x1 = (offsets[ch] + lengths[ch]) / 1e6
        if ch == chr08_name:
            ax.axvspan(x0, x1, color=CHR08_BG, alpha=0.15, zorder=0, linewidth=0)
        elif ch == chr09_name:
            ax.axvspan(x0, x1, color=CHR09_BG, alpha=0.12, zorder=0, linewidth=0)
        elif i % 2 == 0:
            ax.axvspan(x0, x1, color=SHADE, alpha=1.0, zorder=0, linewidth=0)

    # Scatter dots
    for df, col in [(fem_df, FEM_COL), (mal_df, MALE_COL)]:
        if not df.empty:
            ax.scatter(df["global_x"] / 1e6, df["count"],
                       c=col, s=DOT_S, alpha=DOT_ALPHA,
                       linewidths=0, rasterized=True, zorder=2)

    # Y-axis (shared scale)
    ax.set_ylim(0, y_ceil)
    ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True, nbins=4))
    ax.set_ylabel("Sex-specific sites\nper 10 kb window", fontsize=6.5)
    ax.tick_params(axis="y", labelsize=6.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linewidth=0.3, alpha=0.45, zorder=1)

    # Chr08 — female peak (only positions > 5 Mb)
    _annotate_star(ax, fem_df, chr08_name, offsets, CHR08_COL,
                   STAR_SIZE_08, y_pts=32, sex_tag="F",
                   y_ceil=y_ceil, min_mb=CHR08_MIN_MB)

    # Chr08 — male peak (only if substantial AND > 5 Mb)
    mal_p = peak_on_chrom(mal_df, chr08_name, offsets)
    if mal_p and mal_p["count"] >= MIN_MALE_08 and mal_p["local_mb"] >= CHR08_MIN_MB:
        _annotate_star(ax, mal_df, chr08_name, offsets, CHR08_COL,
                       STAR_SIZE_08 * 0.75, y_pts=13, sex_tag="M",
                       y_ceil=y_ceil, min_mb=CHR08_MIN_MB)

    # Chr09 — female peak only; label always placed below star to avoid
    # colliding with chr08's label which sits above its star
    _annotate_star(ax, fem_df, chr09_name, offsets, CHR09_COL,
                   STAR_SIZE_09, y_pts=22, sex_tag="F",
                   y_ceil=y_ceil, min_mb=None, force_below=True)

    ax.set_title(title, fontsize=7.5, pad=4)

    tick_pos    = [(offsets[c] + lengths[c] / 2) / 1e6 for c in chroms]
    tick_labels = [short(c) for c in chroms]
    ax.set_xticks(tick_pos)
    ax.set_xticklabels(tick_labels, rotation=45, ha="right", fontsize=5.5)
    ax.set_xlim(-total_bp * 0.005 / 1e6, total_bp * 1.005 / 1e6)
    if show_xlabel:
        ax.set_xlabel("Chromosomal position (Mb)", fontsize=7)


def _annotate_star(ax, df, chrom_name, offsets, color, star_size, y_pts, sex_tag,
                   y_ceil=None, min_mb=None, force_below=False):
    """Draw star + leader line. Omit if count < MIN_STAR or position < min_mb.

    Label placement priority (first rule that applies wins):
      1. force_below=True  → always below the star (used for chr09 to avoid
                             colliding with the chr08 label above).
      2. Peak in top 70 % of y-axis → below (prevents overlap with panel title).
      3. Otherwise → above the star.
    """
    p = peak_on_chrom(df, chrom_name, offsets)
    if p is None or p["count"] < MIN_STAR:
        return
    if min_mb is not None and p["local_mb"] < min_mb:
        return
    ax.scatter(p["global_x"] / 1e6, p["count"],
               c=color, s=star_size, marker="*",
               zorder=7, linewidths=0.5, edgecolors="white")
    label = f"{short(chrom_name)}\n~{p['local_mb']:.1f} Mb ({sex_tag}, n={p['count']})"
    near_top = (y_ceil is not None) and (p["count"] / y_ceil > 0.70)
    below    = force_below or near_top
    offset   = -abs(y_pts) if below else abs(y_pts)
    va       = "top"        if below else "bottom"
    ax.annotate(label,
                xy=(p["global_x"] / 1e6, p["count"]),
                xytext=(0, offset), textcoords="offset points",
                ha="center", va=va, fontsize=5,
                color=color, fontweight="bold", zorder=8,
                arrowprops=dict(arrowstyle="-", color=color, lw=0.6))


# ── Legend (below panels) ─────────────────────────────────────────────────────
def add_legend(fig):
    handles = [
        mpatches.Patch(color=FEM_COL,  label="Female-specific SNPs"),
        mpatches.Patch(color=MALE_COL, label="Male-specific SNPs"),
        mpatches.Patch(color=CHR08_BG, alpha=0.6,
                       label="chr08 band (amber — primary SDR candidate)"),
        mpatches.Patch(color=CHR09_BG, alpha=0.5,
                       label="chr09 band (green — secondary candidate)"),
        plt.scatter([], [], c=CHR08_COL, s=STAR_SIZE_08, marker="*",
                    label="chr08 peak ★"),
        plt.scatter([], [], c=CHR09_COL, s=STAR_SIZE_09, marker="*",
                    label="chr09 peak ★"),
    ]
    fig.legend(handles=handles, loc="lower center",
               bbox_to_anchor=(0.5, 0.125),
               ncol=3, fontsize=7, frameon=True, framealpha=0.92,
               edgecolor="#CCCCCC", handlelength=1.4,
               columnspacing=1.2, handletextpad=0.5)


# ── Caption text ──────────────────────────────────────────────────────────────
def build_caption(panel_peaks):
    lines = ["Top female-specific peaks per panel (chr08 ★ and chr09 ★ labelled on plot when n ≥ 3):"]
    for label, peaks in panel_peaks:
        if peaks:
            parts = [f"{ch} ~{mb:.1f} Mb (n={n})" for ch, n, mb in peaks]
            lines.append(f"  {label}: " + "  |  ".join(parts))
        else:
            lines.append(f"  {label}: no signal")
    return "\n".join(lines)


# ── Combo definitions ─────────────────────────────────────────────────────────
COMBOS = [
    ("relaxed_max1",
     "Relaxed (MIN_ALT 7M/5F, MIN_CALLED 7M/5F) — MAX_OPP_SEX = 1",
     {"FH1": {"0-1": "fh1_analysis/0-1_run_new",
               "1-1": "fh1_analysis/1-1_run_new"},
      "MH1": {"0-1": "mh1_analysis/0-1_run_new",
               "1-1": "mh1_analysis/1-1_run_new"}}),
    ("relaxed_max0",
     "Relaxed (MIN_ALT 7M/5F, MIN_CALLED 7M/5F) — MAX_OPP_SEX = 0",
     {"FH1": {"0-1": "fh1_analysis/0-1_run_0allowance",
               "1-1": "fh1_analysis/1-1_run_0allowance"},
      "MH1": {"0-1": "mh1_analysis/0-1_run_0allowance",
               "1-1": "mh1_analysis/1-1_run_0allowance"}}),
    ("strict_max1",
     "Strict (MIN_ALT 8M/6F, MIN_CALLED 8M/6F) — MAX_OPP_SEX = 1",
     {"FH1": {"0-1": "fh1_analysis/0-1_run_strict_max1",
               "1-1": "fh1_analysis/1-1_run_strict_max1"},
      "MH1": {"0-1": "mh1_analysis/0-1_run_strict_max1",
               "1-1": "mh1_analysis/1-1_run_strict_max1"}}),
    ("strict_max0",
     "Strict (MIN_ALT 8M/6F, MIN_CALLED 8M/6F) — MAX_OPP_SEX = 0",
     {"FH1": {"0-1": "fh1_analysis/0-1_run_strict_max0",
               "1-1": "fh1_analysis/1-1_run_strict_max0"},
      "MH1": {"0-1": "mh1_analysis/0-1_run_strict_max0",
               "1-1": "mh1_analysis/1-1_run_strict_max0"}}),
]

GT_LABELS = {"0-1": "0001 (ref:ref:ref:alt)", "1-1": "0011 (ref:ref:alt:alt)"}
REFS      = ["FH1", "MH1"]
RUN_CODES = ["0-1", "1-1"]

for combo_name, title_str, dir_map in COMBOS:
    print(f"Plotting {combo_name} …")

    # ── Pass 1: load all panel data, find shared y-ceiling ───────────────────
    panel_data  = {}   # (ref, run_code) → (fem_df, mal_df, offsets, chroms, lengths)
    global_ymax = 0

    for ref in REFS:
        offsets, chroms, lengths = build_layout(ref)
        chrom_set = set(chroms)
        for run_code in RUN_CODES:
            rdir   = SNPDIR / dir_map[ref][run_code]
            fem_df = load_windows(rdir / "female_specific_windows_10kb_5kb.bed",
                                  offsets, chrom_set)
            mal_df = load_windows(rdir / "male_specific_windows_10kb_5kb.bed",
                                  offsets, chrom_set)
            panel_data[(ref, run_code)] = (fem_df, mal_df, offsets, chroms, lengths)
            for df in [fem_df, mal_df]:
                if not df.empty:
                    global_ymax = max(global_ymax, df["count"].max())

    y_ceil = global_ymax * 1.20   # 20 % headroom above tallest bar

    # ── Pass 2: draw ──────────────────────────────────────────────────────────
    fig, axes = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
    plt.subplots_adjust(hspace=0.52, wspace=0.22,
                        left=0.07, right=0.98,
                        top=0.91, bottom=0.28)

    fig.suptitle(
        f"SNP-based sex-specific site density — genome-wide\n{title_str}",
        fontsize=9, y=0.995, va="top", fontweight="bold"
    )

    panel_peaks = []

    for row_i, ref in enumerate(REFS):
        offsets, chroms, lengths = build_layout(ref)
        chrom_set  = set(chroms)
        chr08_name = next((c for c in chroms if "chr_08" in c), None)
        chr09_name = next((c for c in chroms if "chr_09" in c), None)

        for col_i, run_code in enumerate(RUN_CODES):
            ax = axes[row_i][col_i]
            fem_df, mal_df, _, _, _ = panel_data[(ref, run_code)]

            n_fem  = int(fem_df["count"].sum()) if not fem_df.empty else 0
            n_mal  = int(mal_df["count"].sum()) if not mal_df.empty else 0
            title  = (f"{ref} — genotype {GT_LABELS[run_code]}\n"
                      f"F = {n_fem:,} site-windows   M = {n_mal:,}")

            draw_panel(ax, fem_df, mal_df, offsets, chroms, lengths,
                       title, chr08_name, chr09_name,
                       y_ceil=y_ceil,
                       show_xlabel=(row_i == 1))

            top = top_n_by_chrom(fem_df, n=3, offsets=offsets)
            panel_peaks.append((f"{ref} {GT_LABELS[run_code][:4]}", top))

    add_legend(fig)

    caption = build_caption(panel_peaks)
    fig.text(0.5, 0.005, caption, ha="center", va="bottom",
             fontsize=8.5, color="#222222", wrap=False,
             fontfamily="monospace")

    for fmt in ("png", "pdf"):
        path = OUTDIR / f"snp_manhattan_{combo_name}.{fmt}"
        fig.savefig(path, dpi=DPI, bbox_inches="tight")
        print(f"  Saved: {path}")
    plt.close(fig)

print("Done.")
