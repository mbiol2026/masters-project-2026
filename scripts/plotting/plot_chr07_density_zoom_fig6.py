#!/usr/bin/env python3
"""
plot_chr07_density_zoom.py  (Task F)

Per-window female-specific and male-specific SNP density across chr07.
Shows the 26.8 Mb peak and compares 0001 (0-1 run) vs 0011 (1-1 run) classes.

Inputs (FH1 reference):
  snp_pipeline/fh1_analysis/{0-1,1-1}_run_strict_max{0,1}/
      female_specific_windows_10kb_5kb.bed
      male_specific_windows_10kb_5kb.bed

Outputs:
  plots/chr07_density_zoom.{pdf,png}
  summaries/chr07_26.8mb_localisation.tsv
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
SNP_DIR = DATA / "snp_pipeline" / "fh1_analysis"
OUT_DIR = DATA / "plots"
SUM_DIR = DATA / "summaries"

# Colour convention: female=blue, male=orange
COL_F = "#1f77b4"
COL_M = "#ff7f0e"

# Annotation: chr07 regions
CHR07_HETERO = (9.0, 17.0)       # heterochromatic, findZX artefact
CHR07_PEAK   = (26.0, 27.0)      # 26.8 Mb cluster of interest

# Window size in BED
WIN_BP = 10_000   # 10 kb windows

# Mapping of directory names to (combination_label, max_male_label)
# 0-1 = 0001 class; 1-1 = 0011 class
RUNS = [
    # (dir_0-1, dir_1-1, label, linestyle, alpha)
    ("0-1_run_strict_max0", "1-1_run_strict_max0", "strict max0", "-",    0.9),
    ("0-1_run_strict_max1", "1-1_run_strict_max1", "strict max1", "--",   0.7),
    ("0-1_run_new",         "1-1_run_new",         "relaxed max1",":",    0.5),
]


def load_chr07_windows(bed_path: Path) -> pd.DataFrame:
    """Load 10 kb window BED for chr07 only; returns start(Mb), count."""
    df = pd.read_csv(bed_path, sep="\t", header=None,
                     names=["chrom", "start", "end", "count"])
    # keep chr07 entries
    mask = df["chrom"].str.contains("chr_07", na=False)
    df = df[mask].copy()
    df["start_mb"] = df["start"] / 1e6
    df["mid_mb"]   = (df["start"] + df["end"]) / 2 / 1e6
    df["density"]  = df["count"] / (WIN_BP / 1e6)   # sites per Mb
    return df.reset_index(drop=True)


def make_plot(all_traces: list, out_stem: Path) -> None:
    """
    all_traces: list of dicts with keys:
        label, run_class, sex, mid_mb, density, ls, alpha
    """
    fig, axes = plt.subplots(2, 1, figsize=(14, 8), sharex=True)
    fig.patch.set_facecolor("white")

    classes = ["0001 (0-1 run)", "0011 (1-1 run)"]
    for ax_idx, cls in enumerate(classes):
        ax = axes[ax_idx]

        # Shade heterochromatic region
        ax.axvspan(*CHR07_HETERO, color="#DDDDDD", alpha=0.5, zorder=1,
                   label="9–17 Mb heterochromatin")
        # Shade 26.8 Mb region of interest
        ax.axvspan(*CHR07_PEAK, color="#E8D5F5", alpha=0.6, zorder=1,
                   label="26–27 Mb region")
        ax.axvline(26.8, color="#9B59B6", lw=1.0, ls=":", zorder=3)

        for tr in all_traces:
            if tr["run_class"] != cls:
                continue
            col = COL_F if tr["sex"] == "female" else COL_M
            ax.plot(tr["mid_mb"], tr["density"],
                    color=col, ls=tr["ls"], alpha=tr["alpha"],
                    lw=1.2, label=f"{tr['sex']} {tr['label']}")

        ax.set_ylabel("SNP sites / Mb", fontsize=10)
        ax.set_title(f"Chr07 — {cls} genotype class", fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)

        # Legend
        handles = [
            mpatches.Patch(facecolor=COL_F, label="Female-specific"),
            mpatches.Patch(facecolor=COL_M, label="Male-specific"),
            mpatches.Patch(facecolor="#DDDDDD", alpha=0.5, label="9–17 Mb heterochromatin"),
            mpatches.Patch(facecolor="#E8D5F5", alpha=0.6, label="26–27 Mb peak"),
        ]
        ax.legend(handles=handles, fontsize=8, loc="upper left", framealpha=0.8)

    axes[-1].set_xlabel("Chr07 position (Mb)", fontsize=11)

    # Get chr07 length for x limit (FH1: ~47.76 Mb)
    axes[-1].set_xlim(0, 50)

    fig.suptitle("Chr07 female- and male-specific SNP density (FH1 reference)",
                 fontsize=12, y=1.01)
    fig.tight_layout()
    fig.savefig(str(out_stem) + ".png", dpi=150, bbox_inches="tight")
    fig.savefig(str(out_stem) + ".pdf",           bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_stem}.{{png,pdf}}")


def extract_localisation_stats(all_traces: list) -> pd.DataFrame:
    """Extract sites/Mb at the 26–27 Mb window for each threshold cell."""
    rows = []
    for tr in all_traces:
        peak_mask = (tr["mid_mb"] >= 26.0) & (tr["mid_mb"] <= 27.0)
        sub = pd.Series(tr["density"])
        mb  = pd.Series(tr["mid_mb"])
        peak_density = float(sub[peak_mask].sum())   # summed density in 1 Mb region
        peak_density_per_mb = float(sub[peak_mask].mean())
        rows.append({
            "run_class":          tr["run_class"],
            "sex":                tr["sex"],
            "threshold":          tr["label"],
            "sites_in_26_27Mb":   int(peak_mask.sum()),   # windows counted
            "mean_density_sites_per_Mb": round(peak_density_per_mb, 1),
        })
    return pd.DataFrame(rows)


def main() -> None:
    all_traces = []
    localisation_rows = []

    for dir_01, dir_11, label, ls, alpha in RUNS:
        for run_cls, dir_name in [("0001 (0-1 run)", dir_01),
                                  ("0011 (1-1 run)", dir_11)]:
            run_dir = SNP_DIR / dir_name
            if not run_dir.exists():
                print(f"  [skip] {run_dir} not found", flush=True)
                continue

            for sex in ("female", "male"):
                bed_path = run_dir / f"{sex}_specific_windows_10kb_5kb.bed"
                if not bed_path.exists():
                    print(f"  [skip] {bed_path} not found", flush=True)
                    continue

                df = load_chr07_windows(bed_path)
                if df.empty:
                    print(f"  [empty] {bed_path}", flush=True)
                    continue

                all_traces.append({
                    "label":     label,
                    "run_class": run_cls,
                    "sex":       sex,
                    "mid_mb":    df["mid_mb"].values,
                    "density":   df["density"].values,
                    "ls":        ls,
                    "alpha":     alpha,
                })

                # Localisation stats at 26–27 Mb
                peak_mask = (df["mid_mb"] >= 26.0) & (df["mid_mb"] <= 27.0)
                total_sites = int(df.loc[peak_mask, "count"].sum())
                localisation_rows.append({
                    "reference":      "FH1",
                    "genotype_class": run_cls,
                    "sex":            sex,
                    "threshold":      label,
                    "total_sites_26_27Mb": total_sites,
                    "sites_per_Mb":   total_sites,  # 1 Mb window
                })
                print(f"  Loaded: {dir_name}/{sex} chr07 ({len(df)} windows, "
                      f"{total_sites} sites at 26–27 Mb)", flush=True)

    if not all_traces:
        print("ERROR: No traces loaded.", flush=True)
        return

    out_stem = OUT_DIR / "chr07_density_zoom"
    make_plot(all_traces, out_stem)

    loc_df = pd.DataFrame(localisation_rows)
    loc_path = SUM_DIR / "chr07_26.8mb_localisation.tsv"
    loc_df.to_csv(loc_path, sep="\t", index=False)
    print(f"  Saved localisation table: {loc_path}")

    # Print summary of peak
    print("\n--- Chr07 26–27 Mb sites/Mb by threshold cell ---")
    print(loc_df.to_string(index=False))


if __name__ == "__main__":
    main()
