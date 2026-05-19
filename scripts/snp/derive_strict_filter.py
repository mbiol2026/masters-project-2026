#!/usr/bin/env python3

"""
derive_strict_filter.py — Apply the 8M/6F strict threshold to sex_specific_sites.tsv.

Purpose:
    Filters an existing relaxed (7M/5F) sex_specific_sites.tsv to produce a strict
    (8M/6F) version by applying explicit column thresholds. Used to derive the
    strict_max1 and strict_max0 variants from the relaxed MAX=1 and MAX=0 source files
    respectively.

Inputs:
    Reads from:
        snp_pipeline/{fh1,mh1}_analysis/{run_dir}/sex_specific_sites.tsv
    Columns required: CLASS, male_alt, male_called, female_alt, female_called

Outputs:
    Writes filtered sex_specific_sites.tsv to the specified output path.
    If run as __main__, prints summary counts for all eight standard cells.

Strict filter thresholds (8M/6F):
    Male-specific:
        CLASS == "male_specific"  AND  male_alt >= 8  AND  male_called >= 8
        AND  female_called >= 6
    Female-specific:
        CLASS == "female_specific"  AND  female_alt >= 6  AND  female_called >= 6
        AND  male_called >= 8

Date: 30 April 2026
"""

import sys
sys.path.insert(0, "/path/to/data/scripts")

import pandas as pd
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent.parent
SNPDIR = BASE / "snp_pipeline"


def apply_strict_filter(df: pd.DataFrame) -> pd.DataFrame:
    """
    Apply 8M/6F strict threshold to a sex_specific_sites DataFrame.

    Parameters
    ----------
    df : DataFrame with columns CLASS, male_alt, male_called, female_alt, female_called

    Returns
    -------
    Filtered DataFrame containing only sites that pass the strict threshold.
    """
    male_mask = (
        (df["CLASS"] == "male_specific") &
        (df["male_alt"]      >= 8) &
        (df["male_called"]   >= 8) &
        (df["female_called"] >= 6)
    )
    fem_mask = (
        (df["CLASS"] == "female_specific") &
        (df["female_alt"]    >= 6) &
        (df["female_called"] >= 6) &
        (df["male_called"]   >= 8)
    )
    return df[male_mask | fem_mask].copy()


def filter_file(src_path: Path, dst_path: Path, verbose: bool = True) -> tuple[int, int]:
    """
    Read src_path, apply strict filter, write to dst_path.

    Returns
    -------
    (n_male, n_female) counts in filtered output.
    """
    df       = pd.read_csv(src_path, sep="\t")
    filtered = apply_strict_filter(df)
    dst_path.parent.mkdir(exist_ok=True, parents=True)
    filtered.to_csv(dst_path, sep="\t", index=False)
    n_m = (filtered["CLASS"] == "male_specific").sum()
    n_f = (filtered["CLASS"] == "female_specific").sum()
    if verbose:
        print(f"  {src_path.parent.name} → {dst_path.parent.name}: "
              f"{n_m}M / {n_f}F")
    return int(n_m), int(n_f)


# ── Standard cell definitions ─────────────────────────────────────────────────
# Each tuple: (source_dir, output_dir)
STRICT_CELLS = [
    ("fh1_analysis/0-1_run_new",          "fh1_analysis/0-1_run_strict_max1"),
    ("fh1_analysis/1-1_run_new",          "fh1_analysis/1-1_run_strict_max1"),
    ("mh1_analysis/0-1_run_new",          "mh1_analysis/0-1_run_strict_max1"),
    ("mh1_analysis/1-1_run_new",          "mh1_analysis/1-1_run_strict_max1"),
    ("fh1_analysis/0-1_run_0allowance",   "fh1_analysis/0-1_run_strict_max0"),
    ("fh1_analysis/1-1_run_0allowance",   "fh1_analysis/1-1_run_strict_max0"),
    ("mh1_analysis/0-1_run_0allowance",   "mh1_analysis/0-1_run_strict_max0"),
    ("mh1_analysis/1-1_run_0allowance",   "mh1_analysis/1-1_run_strict_max0"),
]


if __name__ == "__main__":
    print("Deriving strict (8M/6F) sex_specific_sites.tsv for all 8 cells …\n")
    for src_rel, dst_rel in STRICT_CELLS:
        src = SNPDIR / src_rel / "sex_specific_sites.tsv"
        dst = SNPDIR / dst_rel / "sex_specific_sites.tsv"
        if not src.exists():
            print(f"  WARNING: source not found: {src}")
            continue
        filter_file(src, dst)
    print("\nDone. Note: only sex_specific_sites.tsv is written.")
    print("Run regenerate_downstream_files.py to generate BED and window files.")
