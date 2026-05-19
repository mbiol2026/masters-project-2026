#!/usr/bin/env python3
"""
compute_regional_density.py

Regional TE and gene density analysis at haplotype-specific candidate peak
coordinates. For each (region, haplotype, feature_type) combination:
  - Selects 100 kb windows whose midpoint falls in the test interval
  - Computes mean / median for peak, chr_rest, and autosomal background
  - Runs Mann-Whitney U (two-sided, raw p-values, no correction)
  - Saves the peak window subset to per_window_candidate_regions/
  - Saves a combined comparison table to per_chrom/regional_peak_analysis.tsv

Test intervals are 1 Mb wide for chr08/chr11 peaks (~10 windows); the chr07
region is 8 Mb wide (~80 windows). chr09_chromosome_wide uses the entire
chromosome. MWU at n≈10 has limited power and should be read as supportive
rather than primary evidence.

MH1 TE data is absent (EDTA GFF3 uses contig IDs, not chromosome names).
All MH1 TE rows are skipped automatically via the TE_HAPS list.

Coordinates are empirically derived from
  summaries/peak_localisation_chr08_chr11.tsv
and are specified haplotype-specifically as given in the 2026-05-01 task.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

DATA = Path(__file__).parent.parent

IN_WINDOW          = DATA / "summaries/te_gene_density/per_window"
OUT_WINDOW_REGIONS = DATA / "summaries/te_gene_density/per_window_candidate_regions"
OUT_CHROM          = DATA / "summaries/te_gene_density/per_chrom"

# ── Candidate region definitions ──────────────────────────────────────────────
# Each entry: (region_label, region_status, chrom, haplotype,
#              centre_mb, start_mb, end_mb)
# centre_mb / start_mb / end_mb are None for chr09_chromosome_wide (whole chrom).
# chr07: no haplotype-specific centre; 13.0 Mb used (midpoint of 9–17 Mb interval).

REGIONS = [
    # ── chr08 Peak 1 (FSK primary candidate, all 4 haplotypes) ───────────────
    ("chr08_peak1", "primary_candidate", "chr08", "FH1", 13.45, 12.95, 13.95),
    ("chr08_peak1", "primary_candidate", "chr08", "FH2", 16.90, 16.40, 17.40),
    ("chr08_peak1", "primary_candidate", "chr08", "MH1", 13.49, 12.99, 13.99),
    ("chr08_peak1", "primary_candidate", "chr08", "MH2", 27.49, 26.99, 27.99),

    # ── chr08 Peak 2 (FSK primary candidate, FH1 and MH1 only) ──────────────
    # FH2 and MH2 have no well-defined Peak 2 in the top-5 ranks — omitted.
    ("chr08_peak2", "primary_candidate", "chr08", "FH1", 26.10, 25.60, 26.60),
    ("chr08_peak2", "primary_candidate", "chr08", "MH1", 26.03, 25.53, 26.53),

    # ── chr11 MSK peak (secondary candidate, all 4 haplotypes) ──────────────
    ("chr11_msk_peak", "secondary_candidate_robust", "chr11", "FH1", 20.04, 19.54, 20.54),
    ("chr11_msk_peak", "secondary_candidate_robust", "chr11", "FH2", 16.63, 16.13, 17.13),
    ("chr11_msk_peak", "secondary_candidate_robust", "chr11", "MH1", 16.63, 16.13, 17.13),
    ("chr11_msk_peak", "secondary_candidate_robust", "chr11", "MH2", 20.06, 19.56, 20.56),

    # ── chr09 chromosome-wide (scattered signal; no localised peak) ──────────
    # centre / start / end are None → whole chromosome used as peak set;
    # chr_rest comparison is not applicable.
    ("chr09_chromosome_wide",
     "secondary_candidate_reference_asymmetric_chrom_wide",
     "chr09", "FH1", None, None, None),
    ("chr09_chromosome_wide",
     "secondary_candidate_reference_asymmetric_chrom_wide",
     "chr09", "FH2", None, None, None),
    ("chr09_chromosome_wide",
     "secondary_candidate_reference_asymmetric_chrom_wide",
     "chr09", "MH1", None, None, None),
    ("chr09_chromosome_wide",
     "secondary_candidate_reference_asymmetric_chrom_wide",
     "chr09", "MH2", None, None, None),

    # ── chr07 method-discordant region (9–17 Mb, same interval all haplotypes)
    ("chr07_findzx_region",
     "method_discordant_under_investigation",
     "chr07", "FH1", 13.0, 9.0, 17.0),
    ("chr07_findzx_region",
     "method_discordant_under_investigation",
     "chr07", "FH2", 13.0, 9.0, 17.0),
    ("chr07_findzx_region",
     "method_discordant_under_investigation",
     "chr07", "MH1", 13.0, 9.0, 17.0),
    ("chr07_findzx_region",
     "method_discordant_under_investigation",
     "chr07", "MH2", 13.0, 9.0, 17.0),
]

# Haplotypes with available data for each feature type
GENE_HAPS = ["FH1", "FH2", "MH1", "MH2"]
TE_HAPS   = ["FH1", "FH2", "MH2"]          # MH1 absent — EDTA contig-ID issue

# The metric used for each feature type
METRIC = {"gene": "density", "TE": "bp_coverage_fraction"}

# Sort priority for region_status
STATUS_ORDER = {
    "primary_candidate":                                         0,
    "secondary_candidate_robust":                                1,
    "secondary_candidate_reference_asymmetric_chrom_wide":       2,
    "method_discordant_under_investigation":                     3,
}


# ── Helper: Mann-Whitney U (returns nan tuple if either array is empty) ───────

def safe_mwu(a, b):
    if len(a) < 1 or len(b) < 1:
        return np.nan, np.nan
    u, p = mannwhitneyu(a, b, alternative="two-sided")
    return float(u), float(p)


# ── Main ─────────────────────────────────────────────────────────────────────

def main() -> None:
    OUT_WINDOW_REGIONS.mkdir(parents=True, exist_ok=True)

    # Build lookup: (haplotype, feature_type) → list of matching region entries
    region_lookup: dict[tuple, list] = {}
    for entry in REGIONS:
        rl, rs, chrom, hap, centre, start, end = entry
        key = (hap, "gene")
        region_lookup.setdefault(key, []).append(entry)
        if hap in TE_HAPS:
            region_lookup.setdefault((hap, "TE"), []).append(entry)

    result_rows = []

    for feature_type in ["gene", "TE"]:
        haps = GENE_HAPS if feature_type == "gene" else TE_HAPS
        metric = METRIC[feature_type]
        prefix = "gene_density" if feature_type == "gene" else "te_density"

        for hap in haps:
            fname = IN_WINDOW / f"{prefix}_{hap}.tsv"
            df = pd.read_csv(fname, sep="\t")
            df["midpoint_mb"] = (df["window_start"] + df["window_end"]) / 2.0 / 1e6

            applicable = region_lookup.get((hap, feature_type), [])

            for (rl, rs, chrom, _, centre_mb, start_mb, end_mb) in applicable:
                chrom_df = df[df["chrom"] == chrom]
                is_chrom_wide = (start_mb is None)

                # ── Select peak and chr_rest windows ─────────────────────────
                if is_chrom_wide:
                    peak_win = chrom_df.copy()
                    rest_win = pd.DataFrame(columns=df.columns)
                else:
                    in_iv = (chrom_df["midpoint_mb"] >= start_mb) & \
                            (chrom_df["midpoint_mb"] <= end_mb)
                    peak_win = chrom_df[in_iv].copy()
                    rest_win = chrom_df[~in_iv].copy()

                # ── Autosomal background (chr01–chr13, exclude region chrom) ─
                auto_win = df[df["chrom"] != chrom].copy()

                peak_vals = peak_win[metric].values
                rest_vals = rest_win[metric].values
                auto_vals = auto_win[metric].values

                # ── Descriptive statistics ────────────────────────────────────
                def _stats(v):
                    if len(v) == 0:
                        return np.nan, np.nan, 0
                    return float(np.mean(v)), float(np.median(v)), len(v)

                mean_pk, med_pk, n_pk     = _stats(peak_vals)
                mean_cr, med_cr, n_cr     = _stats(rest_vals)
                mean_au, med_au, n_au     = _stats(auto_vals)

                ratio_cr = mean_pk / mean_cr if (not np.isnan(mean_cr) and mean_cr != 0 and n_cr > 0) else np.nan
                ratio_au = mean_pk / mean_au if (not np.isnan(mean_au) and mean_au != 0) else np.nan

                # ── Mann-Whitney U tests ──────────────────────────────────────
                u_cr, p_cr = safe_mwu(peak_vals, rest_vals)
                u_au, p_au = safe_mwu(peak_vals, auto_vals)

                # chr_rest fields → NaN for chromosome-wide regions
                if is_chrom_wide or n_cr == 0:
                    mean_cr = med_cr = ratio_cr = u_cr = p_cr = np.nan
                    n_cr = np.nan

                result_rows.append({
                    "region_label":            rl,
                    "region_status":           rs,
                    "haplotype":               hap,
                    "feature_type":            feature_type,
                    "region_chrom":            chrom,
                    "peak_centre_mb":          centre_mb if centre_mb is not None else np.nan,
                    "test_interval_start_mb":  start_mb  if start_mb  is not None else np.nan,
                    "test_interval_end_mb":    end_mb    if end_mb    is not None else np.nan,
                    "n_peak_windows":          int(n_pk),
                    "n_chr_rest_windows":      int(n_cr) if not np.isnan(n_cr) else np.nan,
                    "n_autosomal_windows":     int(n_au),
                    "mean_peak":               round(mean_pk, 6),
                    "mean_chr_rest":           round(mean_cr, 6) if not np.isnan(mean_cr) else np.nan,
                    "mean_autosomal":          round(mean_au, 6),
                    "median_peak":             round(med_pk, 6),
                    "median_chr_rest":         round(med_cr, 6) if not np.isnan(med_cr) else np.nan,
                    "median_autosomal":        round(med_au, 6),
                    "ratio_peak_to_chr_rest":  round(ratio_cr, 4) if not np.isnan(ratio_cr) else np.nan,
                    "ratio_peak_to_autosomal": round(ratio_au, 4) if not np.isnan(ratio_au) else np.nan,
                    "u_peak_vs_chr_rest":      round(u_cr, 1)    if not np.isnan(u_cr) else np.nan,
                    "p_peak_vs_chr_rest":      round(p_cr, 6)    if not np.isnan(p_cr) else np.nan,
                    "u_peak_vs_autosomal":     round(u_au, 1)    if not np.isnan(u_au) else np.nan,
                    "p_peak_vs_autosomal":     round(p_au, 6)    if not np.isnan(p_au) else np.nan,
                })

                # ── Write per-region per-window subset ────────────────────────
                out_cols = [
                    "chrom", "window_start", "window_end", "count",
                    "bp_covered", "density", "bp_coverage_fraction",
                ]
                pw_out = peak_win[out_cols].copy()
                pw_out["region_label"]               = rl
                pw_out["region_status"]              = rs
                pw_out["haplotype_specific_centre_mb"] = centre_mb if centre_mb is not None else np.nan
                pw_out["test_interval_start_mb"]     = start_mb  if start_mb  is not None else np.nan
                pw_out["test_interval_end_mb"]       = end_mb    if end_mb    is not None else np.nan

                out_fname = OUT_WINDOW_REGIONS / f"{rl}_{feature_type}_{hap}.tsv"
                pw_out.to_csv(out_fname, sep="\t", index=False)
                print(f"  Wrote: {out_fname.name} ({len(pw_out)} windows)", flush=True)

    # ── Save comparison table ─────────────────────────────────────────────────
    result_df = pd.DataFrame(result_rows)
    result_df["_sort"] = result_df["region_status"].map(STATUS_ORDER)
    result_df = (result_df
                 .sort_values(["_sort", "region_label", "haplotype", "feature_type"])
                 .drop(columns="_sort")
                 .reset_index(drop=True))

    out_table = OUT_CHROM / "regional_peak_analysis.tsv"
    result_df.to_csv(out_table, sep="\t", index=False, float_format="%.6g")
    print(f"\nWrote: {out_table}", flush=True)

    # ── Print to stdout with significance markers ─────────────────────────────
    pd.set_option("display.max_columns", None)
    pd.set_option("display.width", 200)
    pd.set_option("display.float_format", "{:.4f}".format)

    print("\n" + "=" * 110)
    print("regional_peak_analysis  (* = p_peak_vs_autosomal < 0.05  ** = p_peak_vs_autosomal < 0.01)")
    print("=" * 110)

    display_cols = [
        "region_label", "haplotype", "feature_type",
        "n_peak_windows",
        "mean_peak", "mean_chr_rest", "mean_autosomal",
        "ratio_peak_to_chr_rest", "ratio_peak_to_autosomal",
        "p_peak_vs_chr_rest", "p_peak_vs_autosomal",
    ]

    prev_status = None
    for _, row in result_df.iterrows():
        if row["region_status"] != prev_status:
            print(f"\n── {row['region_status']} ──")
            header = (f"{'region_label':<30} {'hap':<5} {'feat':<5} {'n_pk':>4}  "
                      f"{'mean_pk':>10} {'mean_cr':>10} {'mean_auto':>10}  "
                      f"{'r_cr':>6} {'r_auto':>6}  "
                      f"{'p_cr':>10} {'p_auto':>10}")
            print(header)
            print("-" * len(header))
            prev_status = row["region_status"]

        p_au = row["p_peak_vs_autosomal"]
        p_cr = row["p_peak_vs_chr_rest"]
        sig  = "**" if (not np.isnan(p_au) and p_au < 0.01) else \
               "*"  if (not np.isnan(p_au) and p_au < 0.05) else "  "

        def fmt(v, w=10, d=4):
            return f"{v:{w}.{d}f}" if not (isinstance(v, float) and np.isnan(v)) else f"{'NA':>{w}}"

        print(
            f"{row['region_label']:<30} {row['haplotype']:<5} {row['feature_type']:<5} "
            f"{int(row['n_peak_windows']):>4}  "
            f"{fmt(row['mean_peak'])} {fmt(row['mean_chr_rest'])} {fmt(row['mean_autosomal'])}  "
            f"{fmt(row['ratio_peak_to_chr_rest'], 6, 3)} {fmt(row['ratio_peak_to_autosomal'], 6, 3)}  "
            f"{fmt(row['p_peak_vs_chr_rest'])} {fmt(row['p_peak_vs_autosomal'])} {sig}"
        )

    print("=" * 110)


if __name__ == "__main__":
    main()
