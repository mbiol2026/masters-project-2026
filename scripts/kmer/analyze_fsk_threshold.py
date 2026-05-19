#!/usr/bin/env python3
"""
analyze_fsk_threshold.py  (Task G)

Define candidate FSK windows beyond simple "top N" selection.

Approaches:
  Option 1 (N-fold mean): threshold = N * genome-wide mean FSK count per window
    N ∈ {5, 10, 20}

  Option 2 (percentile): threshold = 99th / 99.5th / 99.9th percentile of
    all per-window FSK counts across the genome (on each reference separately)

For each threshold, report:
  - Total candidate windows genome-wide
  - Candidate windows on chr08 specifically
  - Peak interval coordinates on chr08 (contiguous candidate clusters)
  - Comparison with original "top-N merge" approach

All 4 references (FH1, FH2, MH1, MH2) analysed independently.

Output:
  ~/data/summaries/fsk_threshold_analysis.tsv
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from normalise_chrom_names import normalise_chrom, is_placed

DATA    = Path(__file__).parent.parent
WIN_DIR = DATA / "kmer_pipeline" / "windows"
OUT_TSV = DATA / "summaries" / "fsk_threshold_analysis.tsv"

REFS = ["FH1", "FH2", "MH1", "MH2"]

CHR_TAGS = {
    "FH1": "Urtica_dioica_female_chr_08",
    "FH2": "Urtica_dioica_female_chr_08",
    "MH1": "Urtica_dioica_male_H1_chr_08",
    "MH2": "Urtica_dioica_male_H2_chr_08",
}

# Known FSK peak coordinates on each reference (from top-200 merge; Task F context)
KNOWN_PEAKS = {
    "FH1": [(12_950_000, 13_950_000), (25_600_000, 26_600_000)],
    "FH2": [(16_400_000, 17_400_000)],
    "MH1": [(12_990_000, 13_990_000), (25_530_000, 26_530_000)],
    "MH2": [(26_990_000, 27_990_000)],
}

N_FOLD_VALUES = [5, 10, 20]
PERCENTILES   = [99.0, 99.5, 99.9]


def load_bed(ref: str) -> pd.DataFrame:
    path = WIN_DIR / f"genome.FSK_density.{ref}.bed"
    df = pd.read_csv(path, sep="\t", header=None,
                     names=["chrom", "start", "end", "count"])
    df = df[df["chrom"].apply(is_placed)].copy()
    return df


def find_candidate_clusters(df_chr08: pd.DataFrame, threshold: float,
                            gap_bp: int = 100_000) -> list:
    """Return list of (cluster_start, cluster_end, n_windows) for contiguous runs."""
    candidates = df_chr08[df_chr08["count"] >= threshold].copy().sort_values("start")
    if candidates.empty:
        return []
    clusters = []
    cs, ce, cn = candidates.iloc[0]["start"], candidates.iloc[0]["end"], 1
    for _, row in candidates.iloc[1:].iterrows():
        if row["start"] - ce <= gap_bp:
            ce = max(ce, row["end"])
            cn += 1
        else:
            clusters.append((int(cs), int(ce), cn))
            cs, ce, cn = row["start"], row["end"], 1
    clusters.append((int(cs), int(ce), cn))
    return clusters


def check_peak_recovery(clusters: list, known_peaks: list) -> str:
    """Return which known peaks are recovered by at least one cluster."""
    recovered = []
    for ps, pe in known_peaks:
        for cs, ce, _ in clusters:
            if cs < pe and ce > ps:   # overlap
                recovered.append(f"{ps/1e6:.2f}–{pe/1e6:.2f} Mb")
                break
    return "; ".join(recovered) if recovered else "none"


def main() -> None:
    rows = []
    for ref in REFS:
        df = load_bed(ref)
        chr08_tag = CHR_TAGS[ref]
        df_all  = df
        df_chr8 = df[df["chrom"] == chr08_tag].copy()

        all_counts = df_all["count"].values
        genome_mean = float(all_counts.mean())
        n_windows_total = len(all_counts)
        n_windows_chr8  = len(df_chr8)
        known = KNOWN_PEAKS.get(ref, [])

        # --- Option 1: N-fold mean thresholds ---
        for n in N_FOLD_VALUES:
            thresh = genome_mean * n
            n_cand_all  = int((all_counts >= thresh).sum())
            n_cand_chr8 = int((df_chr8["count"].values >= thresh).sum())
            clusters = find_candidate_clusters(df_chr8, thresh)
            cluster_str = " | ".join(
                f"{cs/1e6:.2f}–{ce/1e6:.2f} Mb ({cw} win)"
                for cs, ce, cw in clusters
            ) if clusters else "none"
            peak_rec = check_peak_recovery(clusters, known)
            rows.append({
                "reference":            ref,
                "threshold_method":     f"nfold_mean_N{n}",
                "threshold_value":      round(thresh, 2),
                "genome_mean":          round(genome_mean, 4),
                "n_windows_total":      n_windows_total,
                "n_candidate_genome":   n_cand_all,
                "pct_candidate":        round(100 * n_cand_all / n_windows_total, 2),
                "chr08_total_windows":  n_windows_chr8,
                "chr08_candidate_count":n_cand_chr8,
                "chr08_clusters":       cluster_str,
                "known_peaks_recovered":peak_rec,
            })

        # --- Option 2: percentile thresholds ---
        for pct in PERCENTILES:
            thresh = float(np.percentile(all_counts, pct))
            n_cand_all  = int((all_counts >= thresh).sum())
            n_cand_chr8 = int((df_chr8["count"].values >= thresh).sum())
            clusters = find_candidate_clusters(df_chr8, thresh)
            cluster_str = " | ".join(
                f"{cs/1e6:.2f}–{ce/1e6:.2f} Mb ({cw} win)"
                for cs, ce, cw in clusters
            ) if clusters else "none"
            peak_rec = check_peak_recovery(clusters, known)
            rows.append({
                "reference":            ref,
                "threshold_method":     f"percentile_{pct}",
                "threshold_value":      round(thresh, 2),
                "genome_mean":          round(genome_mean, 4),
                "n_windows_total":      n_windows_total,
                "n_candidate_genome":   n_cand_all,
                "pct_candidate":        round(100 * n_cand_all / n_windows_total, 2),
                "chr08_total_windows":  n_windows_chr8,
                "chr08_candidate_count":n_cand_chr8,
                "chr08_clusters":       cluster_str,
                "known_peaks_recovered":peak_rec,
            })

    df_out = pd.DataFrame(rows)
    df_out.to_csv(OUT_TSV, sep="\t", index=False)
    print(f"Saved: {OUT_TSV}")

    # Summary table for key thresholds
    print("\n=== Key results (99th percentile threshold) ===")
    key = df_out[df_out["threshold_method"] == "percentile_99.0"]
    print(key[["reference","threshold_value","chr08_candidate_count",
               "chr08_clusters","known_peaks_recovered"]].to_string(index=False))

    print("\n=== Key results (10-fold mean threshold) ===")
    key10 = df_out[df_out["threshold_method"] == "nfold_mean_N10"]
    print(key10[["reference","threshold_value","chr08_candidate_count",
                 "chr08_clusters","known_peaks_recovered"]].to_string(index=False))


if __name__ == "__main__":
    main()
