#!/usr/bin/env python3
"""
regional_density_full.py

Regional TE and gene density for all five dissertation candidate regions.
Extends compute_regional_density.py with two new regions; test method is
identical (Mann-Whitney U, two-sided, peak windows vs autosomal background).

Regions:
  1. chr08 Peak 1 — FSK candidate (MH1/FH1/FH2/MH2)
  2. chr08 Peak 2 — FSK candidate (MH1/FH1 only; FH2/MH2 lack well-defined peak)
  3. chr08 29.65–30.85 Mb — findZX secondary cluster
       MH1/FH1: same coordinates (MH1-FH1 synteny is ~1:1 + strand)
       FH2: synteny-translated 8.89–9.87 Mb  (block FH1 27.064–31.044 → FH2 6.769–10.030)
       MH2: synteny-translated 12.20–13.41 Mb (block FH1 27.594–31.044 → MH2 10.124–13.609)
  4. chr07 26.5–27.0 Mb — SNP cluster (26.77–26.92 Mb original, extended from 75 kb
       because <2 windows at 100 kb resolution; extended to 500 kb = 5 windows)
  5. chr07 9–17 Mb — findZX coverage cluster (existing, 80 windows)

Test method:
  - Mann-Whitney U, two-sided (scipy.stats.mannwhitneyu)
  - Peak windows selected by 100 kb midpoint falling within test interval
  - Comparison: peak windows vs autosomal background (all chr01–chr13 except
    region chromosome)
  - No permutation; no multiple-testing correction (results are supportive)
  - MH1 TE absent (EDTA GFF3 uses contig IDs, not chromosome names)
  - H2 coordinates for region 3 are synteny-translated from H1

Outputs:
  ~/data/summaries/regional_density_full.tsv
  (confirmation of existing values printed to stdout)
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

DATA   = Path(__file__).parent.parent
WINDIR = DATA / "summaries/te_gene_density/per_window"
OUTDIR = DATA / "summaries"
OUTDIR.mkdir(parents=True, exist_ok=True)

GENE_HAPS = ["FH1", "FH2", "MH1", "MH2"]
TE_HAPS   = ["FH1", "FH2", "MH2"]        # MH1 absent — contig-ID issue

# ── Region definitions ────────────────────────────────────────────────────────
# (label, chrom, haplotype, start_mb, end_mb, coord_source)
# start/end are midpoint-inclusive bounds passed to the window filter.

REGIONS = [
    # 1. chr08 Peak 1
    ("chr08_peak1",        "chr08", "FH1", 12.95, 13.95, "FSK_haplotype_specific"),
    ("chr08_peak1",        "chr08", "FH2", 16.40, 17.40, "FSK_haplotype_specific"),
    ("chr08_peak1",        "chr08", "MH1", 12.99, 13.99, "FSK_haplotype_specific"),
    ("chr08_peak1",        "chr08", "MH2", 26.99, 27.99, "FSK_haplotype_specific"),

    # 2. chr08 Peak 2  (FH1/MH1 only; FH2/MH2 lack defined peak)
    ("chr08_peak2",        "chr08", "FH1", 25.60, 26.60, "FSK_haplotype_specific"),
    ("chr08_peak2",        "chr08", "MH1", 25.53, 26.53, "FSK_haplotype_specific"),

    # 3. chr08 findZX secondary cluster 29.65–30.85 Mb
    ("chr08_findzx_29.65_30.85", "chr08", "MH1", 29.65, 30.85, "H1_defined"),
    ("chr08_findzx_29.65_30.85", "chr08", "FH1", 29.65, 30.85, "H1_coordinates_applied_to_FH1"),
    ("chr08_findzx_29.65_30.85", "chr08", "FH2",  8.89,  9.87, "synteny_FH1_27.064-31.044_to_FH2_6.769-10.030"),
    ("chr08_findzx_29.65_30.85", "chr08", "MH2", 12.20, 13.41, "synteny_FH1_27.594-31.044_to_MH2_10.124-13.609"),

    # 4. chr07 SNP cluster (original 26.77–26.92 Mb; extended to 26.5–27.0 Mb)
    ("chr07_snp_cluster_26.5_27.0", "chr07", "FH1", 26.50, 27.00, "extended_from_75kb"),
    ("chr07_snp_cluster_26.5_27.0", "chr07", "FH2", 26.50, 27.00, "extended_from_75kb"),
    ("chr07_snp_cluster_26.5_27.0", "chr07", "MH1", 26.50, 27.00, "extended_from_75kb"),
    ("chr07_snp_cluster_26.5_27.0", "chr07", "MH2", 26.50, 27.00, "extended_from_75kb"),

    # 5. chr07 9–17 Mb findZX coverage cluster (existing)
    ("chr07_findzx_9_17",  "chr07", "FH1",  9.00, 17.00, "same_across_haplotypes"),
    ("chr07_findzx_9_17",  "chr07", "FH2",  9.00, 17.00, "same_across_haplotypes"),
    ("chr07_findzx_9_17",  "chr07", "MH1",  9.00, 17.00, "same_across_haplotypes"),
    ("chr07_findzx_9_17",  "chr07", "MH2",  9.00, 17.00, "same_across_haplotypes"),
]

METRIC = {"gene": "density", "TE": "bp_coverage_fraction"}


def safe_mwu(a, b):
    if len(a) < 1 or len(b) < 1:
        return np.nan, np.nan
    u, p = mannwhitneyu(a, b, alternative="two-sided")
    return float(u), float(p)


def run_analysis() -> pd.DataFrame:
    rows = []

    for feature_type in ["gene", "TE"]:
        haps   = GENE_HAPS if feature_type == "gene" else TE_HAPS
        metric = METRIC[feature_type]
        prefix = "gene_density" if feature_type == "gene" else "te_density"

        for hap in haps:
            df = pd.read_csv(WINDIR / f"{prefix}_{hap}.tsv", sep="\t")
            df["mid_mb"] = (df["window_start"] + df["window_end"]) / 2.0 / 1e6

            for (label, chrom, r_hap, s_mb, e_mb, coord_src) in REGIONS:
                if r_hap != hap:
                    continue

                chrom_df  = df[df["chrom"] == chrom]
                in_peak   = (chrom_df["mid_mb"] >= s_mb) & (chrom_df["mid_mb"] <= e_mb)
                peak_win  = chrom_df[in_peak]
                auto_win  = df[df["chrom"] != chrom]

                pk  = peak_win[metric].values
                au  = auto_win[metric].values

                n_pk  = len(pk)
                n_au  = len(au)
                mean_pk = float(np.mean(pk))   if n_pk else np.nan
                mean_au = float(np.mean(au))   if n_au else np.nan
                fold    = mean_pk / mean_au     if (mean_au and not np.isnan(mean_au)) else np.nan
                _, p_au = safe_mwu(pk, au)

                rows.append(dict(
                    region=label,
                    haplotype=hap,
                    statistic=feature_type,
                    coord_source=coord_src,
                    test_interval=f"{chrom}:{s_mb:.2f}-{e_mb:.2f} Mb",
                    n_peak_windows=n_pk,
                    n_autosomal_windows=n_au,
                    region_density=round(mean_pk, 6)   if not np.isnan(mean_pk) else np.nan,
                    autosomal_mean=round(mean_au, 6)   if not np.isnan(mean_au) else np.nan,
                    fold_change=round(fold, 4)          if not np.isnan(fold)    else np.nan,
                    p_value=round(p_au, 6)              if not np.isnan(p_au)    else np.nan,
                    significant=(p_au < 0.05)           if not np.isnan(p_au)    else False,
                ))

    df_out = pd.DataFrame(rows)
    # sort by region order, then haplotype
    region_order = {r[0]: i for i, r in enumerate(
        dict.fromkeys((x[0], x[2]) for x in REGIONS)
    )}
    hap_order = {"FH1": 0, "FH2": 1, "MH1": 2, "MH2": 3}
    stat_order = {"gene": 0, "TE": 1}
    region_label_order = list(dict.fromkeys(r[0] for r in REGIONS))
    df_out["_r"] = df_out["region"].map({v: i for i, v in enumerate(region_label_order)})
    df_out["_h"] = df_out["haplotype"].map(hap_order)
    df_out["_s"] = df_out["statistic"].map(stat_order)
    df_out = df_out.sort_values(["_r", "_h", "_s"]).drop(columns=["_r", "_h", "_s"])
    return df_out


def confirm_existing(df: pd.DataFrame) -> None:
    """Cross-check key values against the previously computed regional_peak_analysis.tsv."""
    prev_path = DATA / "summaries/te_gene_density/per_chrom/regional_peak_analysis.tsv"
    if not prev_path.exists():
        print("  [WARN] Cannot confirm: regional_peak_analysis.tsv not found")
        return
    prev = pd.read_csv(prev_path, sep="\t")

    checks = [
        # (region in new, hap, stat, old_region_label, field, tol)
        ("chr08_peak2",    "FH1", "gene", "chr08_peak2",        "ratio_peak_to_autosomal", 0.01),
        ("chr08_peak2",    "FH1", "gene", "chr08_peak2",        "p_peak_vs_autosomal",     0.0001),
        ("chr08_peak2",    "MH1", "gene", "chr08_peak2",        "ratio_peak_to_autosomal", 0.01),
        ("chr07_findzx_9_17", "FH1", "gene", "chr07_findzx_region", "ratio_peak_to_autosomal", 0.01),
        ("chr07_findzx_9_17", "FH1", "TE",  "chr07_findzx_region", "ratio_peak_to_autosomal", 0.01),
    ]

    print("\nTask 1 — Confirmation of existing values:")
    print(f"  {'Region':30s} {'Hap':4s} {'Feat':5s} {'Field':30s} {'New':>10} {'Old':>10} {'Match':>6}")
    print(f"  {'─'*30} {'─'*4} {'─'*5} {'─'*30} {'─'*10} {'─'*10} {'─'*6}")

    all_match = True
    for (new_lbl, hap, stat, old_lbl, field, tol) in checks:
        row_new = df[(df["region"] == new_lbl) & (df["haplotype"] == hap) & (df["statistic"] == stat)]
        row_old = prev[(prev["region_label"] == old_lbl) & (prev["haplotype"] == hap) & (prev["feature_type"] == stat)]

        if row_new.empty or row_old.empty:
            print(f"  {new_lbl:30s} {hap:4s} {stat:5s} {field:30s} {'MISSING':>10} {'MISSING':>10} {'—':>6}")
            continue

        # map field name
        new_field_map = {
            "ratio_peak_to_autosomal": "fold_change",
            "p_peak_vs_autosomal":     "p_value",
        }
        new_val = float(row_new.iloc[0][new_field_map.get(field, field)])
        old_val = float(row_old.iloc[0][field])
        match = abs(new_val - old_val) <= tol
        if not match:
            all_match = False
        tag = "OK" if match else "MISMATCH"
        print(f"  {new_lbl:30s} {hap:4s} {stat:5s} {field:30s} {new_val:>10.4f} {old_val:>10.4f} {tag:>6}")

    if all_match:
        print("  → All confirmed values match within tolerance.")
    else:
        print("  → WARNING: one or more values do not match — check methodology.")


def print_summary(df: pd.DataFrame) -> None:
    print("\n" + "=" * 90)
    print("regional_density_full — all five regions (* p<0.05  ** p<0.01)")
    print("Test: Mann-Whitney U, peak 100kb windows vs autosomal background, two-sided")
    print("MH1 TE absent (EDTA contig-ID issue). H2 region 3 coordinates synteny-translated.")
    print("=" * 90)

    for region in df["region"].unique():
        sub = df[df["region"] == region].copy()
        print(f"\n── {region} ──")
        print(f"  {'Hap':4s} {'Stat':5s} {'N_win':>5}  "
              f"{'Rgn_density':>12}  {'Auto_mean':>10}  "
              f"{'Fold':>6}  {'p_auto':>10}  {'Sig':>4}  {'Interval'}")
        print(f"  {'─'*4} {'─'*5} {'─'*5}  {'─'*12}  {'─'*10}  "
              f"{'─'*6}  {'─'*10}  {'─'*4}  {'─'*28}")
        for _, r in sub.iterrows():
            def f(v, w=10, d=4):
                return f"{v:{w}.{d}f}" if not (isinstance(v, float) and np.isnan(v)) else f"{'NA':>{w}}"
            sig = "**" if r["significant"] and r["p_value"] < 0.01 else \
                  "*"  if r["significant"] else ""
            if r["statistic"] == "TE" and r["haplotype"] == "MH1":
                continue   # not available — already noted in header
            print(f"  {r['haplotype']:4s} {r['statistic']:5s} {r['n_peak_windows']:>5d}  "
                  f"{f(r['region_density'], 12, 4)}  "
                  f"{f(r['autosomal_mean'], 10, 4)}  "
                  f"{f(r['fold_change'], 6, 3)}  "
                  f"{f(r['p_value'], 10, 4)}  "
                  f"{sig:>4s}  {r['test_interval']}")


def spot_checks(df: pd.DataFrame) -> None:
    print("\nSpot-checks:")
    checks = [
        # (region, hap, stat, field, expected, tol, description)
        ("chr08_peak2", "FH1", "gene", "fold_change",  2.24, 0.1,
         "chr08_Peak2 FH1 gene fold ~2.2×"),
        ("chr08_peak2", "FH1", "gene", "p_value",      0.0003, 0.001,
         "chr08_Peak2 FH1 gene p≈0.0003"),
        ("chr07_findzx_9_17", "FH1", "gene", "fold_change", 0.13, 0.05,
         "chr07 9–17 FH1 gene 0.09–0.16×"),
        ("chr07_findzx_9_17", "FH1", "TE",  "fold_change", 1.38, 0.15,
         "chr07 9–17 FH1 TE ~1.38×"),
    ]
    all_ok = True
    for (region, hap, stat, field, expected, tol, desc) in checks:
        row = df[(df["region"] == region) & (df["haplotype"] == hap) & (df["statistic"] == stat)]
        if row.empty:
            print(f"  [MISS] {desc}")
            continue
        val = float(row.iloc[0][field])
        ok = abs(val - expected) <= tol
        if not ok:
            all_ok = False
        tag = "PASS" if ok else f"FAIL (got {val:.4f}, expected {expected}±{tol})"
        print(f"  [{tag}] {desc}: {val:.4f}")

    # Direction check for chr08 29.65-30.85 FH1 (gene density direction)
    row = df[(df["region"] == "chr08_findzx_29.65_30.85") &
             (df["haplotype"] == "FH1") & (df["statistic"] == "gene")]
    if not row.empty:
        fc = float(row.iloc[0]["fold_change"])
        direction = "gene-poor (< 1×)" if fc < 1.0 else "gene-rich (> 1×)"
        print(f"  [INFO] chr08 29.65–30.85 Mb FH1 gene density fold = {fc:.3f} — {direction}")

    if all_ok:
        print("  → All spot-checks passed.")


def main() -> None:
    print("Running regional density analysis …")
    df = run_analysis()

    out_path = OUTDIR / "regional_density_full.tsv"
    df.to_csv(out_path, sep="\t", index=False, float_format="%.6g")
    print(f"Saved → {out_path}  ({len(df)} rows)")

    confirm_existing(df)
    spot_checks(df)
    print_summary(df)

    print(f"\n{'─'*90}")
    print("Notes:")
    print("  - Test: Mann-Whitney U, two-sided; no multiple-testing correction.")
    print("  - Comparison: 100 kb windows in peak interval vs all autosomal windows")
    print("    (chr01–chr13 excluding the region chromosome).")
    print("  - Window size: 100 kb; selection criterion: window midpoint in interval.")
    print("  - chr08 Peak 1/2: ~10 windows per region (MWU power limited, supportive).")
    print("  - chr08 29.65–30.85 Mb: ~12 windows on MH1/FH1; 10 on FH2 (8.89–9.87 Mb,")
    print("    synteny-translated); 12 on MH2 (12.20–13.41 Mb, synteny-translated).")
    print("  - chr07 SNP cluster: original interval 26.77–26.92 Mb (75 kb) contains")
    print("    <2 windows at 100 kb resolution; extended to 26.50–27.00 Mb (5 windows).")
    print("  - chr07 9–17 Mb: 80 windows; same coordinates used for all haplotypes.")
    print("  - MH1 TE data absent throughout (EDTA GFF3 uses contig IDs).")
    print("  - H2 coordinates for region 3 translated using GENESPACE synteny blocks")
    print("    from sdr_synteny_correspondence.tsv.")
    print(f"{'─'*90}")


if __name__ == "__main__":
    main()
