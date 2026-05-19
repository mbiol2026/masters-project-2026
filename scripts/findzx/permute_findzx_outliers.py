#!/usr/bin/env python3
"""
permute_findzx_outliers.py

Length-corrected permutation test for findZX per-chromosome outlier counts.
Parallel in design to kmer_length_perm: tests whether each chromosome has
more coverage outliers than expected for its size under a length-proportional null.

Algorithm:
  1. Load all 50 kb windows from the .out file (all windows, not just outliers).
  2. Identify outlier windows from the .outlier.out file.
  3. Permute outlier assignments 10,000 times, weighted by chromosome length.
  4. Compute empirical p-value and BH-corrected p-value for each chromosome.

Output:
  summaries/stats_test_outputs/findzx_length_perm/MH1_ZW_coverage_perm.tsv
  summaries/stats_test_outputs/findzx_length_perm/FH1_XY_coverage_perm.tsv
  summaries/stats_test_outputs/findzx_length_perm/run_log.txt

Note: This tests "does chromosome X have more findZX outliers than expected
for its length?" — not "does the signal indicate sex-linkage?" The positional
and directional analyses carry the discriminating interpretive weight.
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

sys.path.insert(0, str(Path(__file__).parent))
from normalise_chrom_names import normalise_chrom, is_placed

DATA    = Path(__file__).parent.parent
OUT_DIR = DATA / "summaries/stats_test_outputs/findzx_length_perm"
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOG     = OUT_DIR / "run_log.txt"

N_PERM = 10_000
RNG    = np.random.default_rng(42)

RUNS = {
    "MH1_ZW_coverage": (
        DATA / "findzx_results/MH1_ZW/tables/diffGenomeCoverage.mismatch.0.0.50000bp.out",
        DATA / "findzx_results/MH1_ZW/tables/diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out",
    ),
    "FH1_XY_coverage": (
        DATA / "findzx_results/XY_FH1/tables/diffGenomeCoverage.mismatch.0.0.50000bp.out",
        DATA / "findzx_results/XY_FH1/tables/diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out",
    ),
}


def run_permutation(run_label: str, all_path: Path, outlier_path: Path) -> pd.DataFrame:
    t0 = time.time()
    print(f"\n[{run_label}] Loading data...", flush=True)

    all_win     = pd.read_csv(all_path,     sep="\t")
    outlier_win = pd.read_csv(outlier_path, sep="\t")

    # Filter to placed chromosomes
    all_win     = all_win[all_win["chr"].apply(is_placed)].copy()
    outlier_win = outlier_win[outlier_win["chr"].apply(is_placed)].copy()

    # Normalise chromosome names
    all_win["chrom"]     = all_win["chr"].apply(normalise_chrom)
    outlier_win["chrom"] = outlier_win["chr"].apply(normalise_chrom)

    chroms       = sorted(all_win["chrom"].unique())
    n_total_win  = len(all_win)
    n_outliers   = len(outlier_win)

    # Per-chromosome window counts (used to build length-proportional weights)
    win_per_chr  = all_win.groupby("chrom").size()
    obs_per_chr  = outlier_win.groupby("chrom").size().reindex(chroms, fill_value=0)
    weights      = win_per_chr.reindex(chroms).fillna(0).values.astype(float)
    weights     /= weights.sum()

    print(f"  Total windows: {n_total_win}, outliers: {n_outliers}", flush=True)
    print(f"  Chromosomes: {chroms}", flush=True)
    print(f"  Running {N_PERM:,} permutations...", flush=True)

    # Permutation: for each replicate, draw n_outliers chromosome assignments
    # weighted by chromosome length (window count)
    null_counts = np.zeros((N_PERM, len(chroms)), dtype=np.int32)
    for i in range(N_PERM):
        assigned = RNG.choice(len(chroms), size=n_outliers, p=weights, replace=True)
        for j, _ in enumerate(chroms):
            null_counts[i, j] = (assigned == j).sum()

    # Compute empirical p-values
    rows = []
    for j, chrom in enumerate(chroms):
        obs  = int(obs_per_chr[chrom])
        null = null_counts[:, j]
        exp_mean = float(null.mean())
        exp_sd   = float(null.std())
        p_emp    = float((null >= obs).sum() + 1) / (N_PERM + 1)
        rows.append({
            "chrom":              chrom,
            "observed_outliers":  obs,
            "n_total_windows":    int(win_per_chr.get(chrom, 0)),
            "expected_by_length": round(n_outliers * weights[j], 2),
            "perm_mean":          round(exp_mean, 4),
            "perm_sd":            round(exp_sd, 4),
            "p_empirical":        round(p_emp, 6),
        })

    result = pd.DataFrame(rows)
    # BH correction
    result["p_BH"] = false_discovery_control(result["p_empirical"].values, method="bh").round(6)
    result["significant_FDR_0.05"] = result["p_BH"] < 0.05

    out_path = OUT_DIR / f"{run_label}.tsv"
    result.to_csv(out_path, sep="\t", index=False)
    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.1f}s. Wrote: {out_path}", flush=True)
    return result


def main() -> None:
    log_lines = [f"findZX outlier length-corrected permutation test",
                 f"N_PERM = {N_PERM}", f"RNG seed = 42", ""]
    all_results = {}
    for label, (all_p, out_p) in RUNS.items():
        res = run_permutation(label, all_p, out_p)
        all_results[label] = res
        log_lines.append(f"=== {label} ===")
        log_lines.append(res.to_string(index=False))
        log_lines.append("")

    LOG.write_text("\n".join(log_lines))
    print(f"\nLog written: {LOG}")

    print("\n=== MH1_ZW_coverage results ===")
    print(all_results["MH1_ZW_coverage"].to_string(index=False))
    print("\n=== FH1_XY_coverage results ===")
    print(all_results["FH1_XY_coverage"].to_string(index=False))


if __name__ == "__main__":
    main()
