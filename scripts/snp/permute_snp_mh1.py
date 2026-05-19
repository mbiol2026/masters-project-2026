#!/usr/bin/env python3
"""
permute_snp_mh1.py — Permutation test for sex-specific SNP enrichment
=====================================================================

WHAT THIS SCRIPT DOES (in plain terms)
--------------------------------------
Tests whether each chromosome has more sex-specific SNPs than would be
expected if the labels "male" and "female" were assigned at random to the
16 samples.

For each of the 8 analysis cells (combinations of genotype class, threshold
strictness, and opposite-sex tolerance), and each of the 13 placed
chromosomes, it produces:
    - a p-value for chromosome-wide density of sex-specific SNPs
    - a p-value for the highest 100 kb windowed density on the chromosome
    - (chr08 only) a p-value for the second-highest 100 kb window
      (supports the two-peaks-on-chr08 dissertation claim)

INPUTS (all paths are absolute)
-------------------------------
- /path/to/data/snp_pipeline/mh1_analysis/0-1_run_0allowance/merged.genotypes.tsv
  (the same file is used for all 8 MH1 cells; per-sample tetraploid genotypes)
- vcf_samples.txt, males.txt, females.txt (in the same directory)
- /path/to/data/chr_sizes/MH1_chr_lengths.tsv

OUTPUTS
-------
- /path/to/data/cache/mh1_genotype_matrix.npz
    Cached parsed genotype matrix (created on first run, reused thereafter)
- /path/to/data/summaries/permutation_observed_mh1.tsv
    Real (un-shuffled) per-chromosome statistics for all 8 cells
- /path/to/data/summaries/permutation_results_mh1.tsv
    Final p-values with BH correction
- /path/to/data/cache/permutation_checkpoint_mh1.npz
    Saved every 500 shuffles so a crash loses at most 500 shuffles
- /path/to/data/plots/permutation_null_distributions_mh1.pdf
    Diagnostic plot: shuffled-count distributions with observed values marked

DESIGN NOTES
------------
- Genotypes are encoded as int8 codes per (site, sample):
    -1 = not called (any "." in GT string)
     0 = called but neither 0001 nor 0011 (e.g. 0/0/0/0, 0/1/1/1, 1/1/1/1)
     1 = exactly one alt allele (the 0001 class)
     2 = exactly two alt alleles (the 0011 class)
- Each shuffle preserves the 9M / 7F balance (stratified label permutation)
- Both 0001 and 0011 classes are scored separately within each shuffle
- The four MAX/strictness filters are applied to the same shuffled counts
  (cheap; no need to re-recount per filter)
- 100 kb windows are non-overlapping; chromosome-density uses chromosome
  length from MH1_chr_lengths.tsv

USAGE
-----
$ python3 scripts/permute_snp_mh1.py
"""

import sys
sys.path.insert(0, "/path/to/data/scripts")

import json
import re
import time
from pathlib import Path
from multiprocessing import Pool, cpu_count

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from normalise_chrom_names import normalise_chrom, is_placed


# ─────────────────────────────────────────────────────────────────────────────
# CONFIGURATION
# ─────────────────────────────────────────────────────────────────────────────
BASE = Path(__file__).resolve().parent.parent.parent
SNPDIR     = BASE / "snp_pipeline" / "mh1_analysis"
CACHE_DIR  = BASE / "cache"
SUMM_DIR      = BASE / "summaries"
STATS_OUT_DIR = SUMM_DIR / "stats_test_outputs"
PLOT_DIR      = BASE / "plots"

# Use the 0allowance directory because the genotype matrix is identical
# across all four run directories (confirmed in inventory)
GENOTYPE_TSV  = SNPDIR / "0-1_run_0allowance" / "merged.genotypes.tsv"
SAMPLES_FILE  = SNPDIR / "0-1_run_0allowance" / "vcf_samples.txt"
MALES_FILE    = SNPDIR / "0-1_run_0allowance" / "males.txt"
FEMALES_FILE  = SNPDIR / "0-1_run_0allowance" / "females.txt"
CHR_LENGTHS   = BASE / "chr_sizes" / "MH1_chr_lengths.tsv"

CACHE_MATRIX  = CACHE_DIR / "mh1_genotype_matrix.npz"
CHECKPOINT    = CACHE_DIR / "permutation_checkpoint_mh1.npz"
OBS_TSV       = STATS_OUT_DIR / "permutation_observed_mh1.tsv"
RESULTS_TSV   = STATS_OUT_DIR / "permutation_results_mh1.tsv"
DIAG_PDF      = PLOT_DIR / "permutation_null_distributions_mh1.pdf"

N_PERMUTATIONS = 10_000
N_CORES        = 4
CHECKPOINT_EVERY = 500
WINDOW_SIZE    = 100_000     # 100 kb non-overlapping windows
RNG_SEED       = 42

# Filter thresholds (same as classification scripts)
MIN_CALLED_M = 7
MIN_CALLED_F = 5
RELAXED_MIN_ALT_M = 7
RELAXED_MIN_ALT_F = 5
STRICT_MIN_ALT_M  = 8
STRICT_MIN_ALT_F  = 6
STRICT_MIN_CALLED_M = 8
STRICT_MIN_CALLED_F = 6

# The 8 cells: (cell_name, gt_class, max_opp_sex, strictness)
CELLS = [
    ("relaxed_max1_0001", 1, 1, "relaxed"),
    ("relaxed_max0_0001", 1, 0, "relaxed"),
    ("strict_max1_0001",  1, 1, "strict"),
    ("strict_max0_0001",  1, 0, "strict"),
    ("relaxed_max1_0011", 2, 1, "relaxed"),
    ("relaxed_max0_0011", 2, 0, "relaxed"),
    ("strict_max1_0011",  2, 1, "strict"),
    ("strict_max0_0011",  2, 0, "strict"),
]


# ─────────────────────────────────────────────────────────────────────────────
# 1. PARSE GENOTYPE FILE (or load cache)
# ─────────────────────────────────────────────────────────────────────────────
def parse_gt_to_code(gt: str) -> int:
    """
    Convert a tetraploid GT string to an int8 code.
        -1 = not called
         0 = called, not 0001 or 0011
         1 = exactly 0001 (one alt allele)
         2 = exactly 0011 (two alt alleles)
    """
    if gt is None or gt == "":
        return -1
    if "." in gt:
        return -1
    # Split on / or |
    alleles = re.split(r"[\/|]", gt)
    if len(alleles) != 4:
        return -1
    alt_count = 0
    for a in alleles:
        if a == "":
            return -1
        if a != "0":
            alt_count += 1
    if alt_count == 1:
        return 1
    if alt_count == 2:
        return 2
    return 0


def parse_genotype_file():
    """Parse merged.genotypes.tsv into compact arrays. Cache on disk."""
    if CACHE_MATRIX.exists():
        print(f"[parse] Loading cached genotype matrix: {CACHE_MATRIX}")
        d = np.load(CACHE_MATRIX, allow_pickle=True)
        return d["chrom"], d["pos"], d["gt"], d["samples"].tolist()

    print(f"[parse] Reading {GENOTYPE_TSV} ...")
    t0 = time.time()

    samples = [s.strip() for s in open(SAMPLES_FILE) if s.strip()]
    n_samples = len(samples)
    print(f"[parse]   {n_samples} samples: {samples}")

    chroms = []
    positions = []
    gt_rows = []

    with open(GENOTYPE_TSV) as fh:
        for i, line in enumerate(fh, 1):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            chrom = parts[0]
            try:
                pos = int(parts[1])
            except ValueError:
                continue
            gts = parts[2:]
            if len(gts) != n_samples:
                sys.exit(f"ERROR line {i}: expected {n_samples} GT cols, got {len(gts)}")
            row = [parse_gt_to_code(g) for g in gts]
            chroms.append(chrom)
            positions.append(pos)
            gt_rows.append(row)
            if i % 1_000_000 == 0:
                elapsed = time.time() - t0
                print(f"[parse]   {i:,} lines parsed ({elapsed:.0f}s)")

    chrom_arr = np.array(chroms)
    pos_arr   = np.asarray(positions, dtype=np.int64)
    gt_arr    = np.asarray(gt_rows, dtype=np.int8)

    print(f"[parse] Done. {len(positions):,} sites in {time.time()-t0:.0f}s")
    print(f"[parse] Genotype matrix shape: {gt_arr.shape}, dtype {gt_arr.dtype}")
    print(f"[parse] Memory: {gt_arr.nbytes / 1e6:.1f} MB")

    CACHE_DIR.mkdir(exist_ok=True)
    np.savez_compressed(CACHE_MATRIX, chrom=chrom_arr, pos=pos_arr,
                        gt=gt_arr, samples=np.array(samples))
    print(f"[parse] Cached to {CACHE_MATRIX}")

    return chrom_arr, pos_arr, gt_arr, samples


# ─────────────────────────────────────────────────────────────────────────────
# 2. CORE COMPUTATION: counts under labels, filter, per-chrom statistics
# ─────────────────────────────────────────────────────────────────────────────
def compute_chrom_window_indices(chrom_arr_short, pos_arr, chr_lengths_bp):
    """
    Pre-compute, for each placed chromosome:
      - mask of which sites are on that chromosome
      - window index of each site (which 100 kb window it falls into)
      - number of windows on the chromosome
    Returns dict: chrom -> {"mask": bool array, "win_idx": int array,
                            "n_windows": int}
    """
    out = {}
    chrom_set = set(c for c in np.unique(chrom_arr_short) if c.startswith("chr"))
    for chrom in sorted(chrom_set):
        if chrom not in chr_lengths_bp:
            continue
        mask = chrom_arr_short == chrom
        chrom_pos = pos_arr[mask]
        win_idx = (chrom_pos - 1) // WINDOW_SIZE  # 0-based windows
        n_windows = int(chr_lengths_bp[chrom] // WINDOW_SIZE) + 1
        out[chrom] = {"mask": mask,
                      "win_idx": win_idx.astype(np.int64),
                      "n_windows": n_windows}
    return out


def compute_filtered_sites_for_class(gt, male_idx, female_idx,
                                     gt_class, max_opp, strictness):
    """
    Given the genotype matrix and current label indices, compute a boolean
    mask over all sites: True if the site passes the (female_specific OR
    male_specific) filter under (gt_class, max_opp, strictness).

    Also returns separate masks for female_specific and male_specific.

    gt_class: 1 (0001) or 2 (0011)
    max_opp:  0 or 1
    strictness: "relaxed" (7M/5F) or "strict" (8M/6F)
    """
    is_alt = (gt == gt_class)        # True only if exactly the target class
    is_called = (gt != -1)

    # Per-site counts in male and female columns
    male_alt    = is_alt[:, male_idx].sum(axis=1)
    female_alt  = is_alt[:, female_idx].sum(axis=1)
    male_called = is_called[:, male_idx].sum(axis=1)
    female_called = is_called[:, female_idx].sum(axis=1)

    if strictness == "relaxed":
        min_alt_m = RELAXED_MIN_ALT_M
        min_alt_f = RELAXED_MIN_ALT_F
        min_called_m = MIN_CALLED_M
        min_called_f = MIN_CALLED_F
    else:
        min_alt_m = STRICT_MIN_ALT_M
        min_alt_f = STRICT_MIN_ALT_F
        min_called_m = STRICT_MIN_CALLED_M
        min_called_f = STRICT_MIN_CALLED_F

    male_mask = (
        (male_alt >= min_alt_m) &
        (male_called >= min_called_m) &
        (female_called >= min_called_f) &
        (female_alt <= max_opp)
    )
    female_mask = (
        (female_alt >= min_alt_f) &
        (female_called >= min_called_f) &
        (male_called >= min_called_m) &
        (male_alt <= max_opp)
    )
    return female_mask, male_mask


def per_chrom_statistics(site_mask, chrom_window_info, chr_lengths_bp,
                         track_chr08_two_peaks=True):
    """
    Given a boolean mask over all sites, compute:
      - density = count / chromosome_length_Mb
      - peak_top1 = highest 100 kb window count
      - peak_top2 = second-highest 100 kb window count (chr08 only)
    Returns dict: chrom -> {"density": float, "peak_top1": int, "peak_top2": int}
    """
    out = {}
    for chrom, info in chrom_window_info.items():
        mask = info["mask"]
        win_idx = info["win_idx"]
        n_windows = info["n_windows"]

        # Count sex-specific sites on this chrom
        chrom_sites = site_mask[mask]
        n_sites = int(chrom_sites.sum())

        length_mb = chr_lengths_bp[chrom] / 1e6
        density = n_sites / length_mb if length_mb > 0 else 0.0

        if n_sites == 0:
            peak_top1 = 0
            peak_top2 = 0
        else:
            # Bincount over window indices
            site_windows = win_idx[chrom_sites]
            counts = np.bincount(site_windows, minlength=n_windows)
            # Top-1 and top-2
            if counts.size >= 2:
                top2 = np.partition(counts, -2)[-2:]
                peak_top1 = int(top2.max())
                peak_top2 = int(top2.min())
            else:
                peak_top1 = int(counts.max()) if counts.size else 0
                peak_top2 = 0

        rec = {"density": density, "peak_top1": peak_top1}
        if chrom == "chr08" and track_chr08_two_peaks:
            rec["peak_top2"] = peak_top2
        out[chrom] = rec
    return out


# ─────────────────────────────────────────────────────────────────────────────
# 3. SINGLE-PERMUTATION WORKER (called in parallel)
# ─────────────────────────────────────────────────────────────────────────────
# These are populated in the main process and accessed by workers via fork.
_GT = None
_CHROM_WINDOWS = None
_CHR_LEN_BP = None
_N_SAMPLES = None
_N_FEMALES = None


def _worker_init(gt, chrom_windows, chr_len_bp):
    global _GT, _CHROM_WINDOWS, _CHR_LEN_BP, _N_SAMPLES, _N_FEMALES
    _GT = gt
    _CHROM_WINDOWS = chrom_windows
    _CHR_LEN_BP = chr_len_bp
    _N_SAMPLES = gt.shape[1]
    _N_FEMALES = 7   # always 7 females in any permutation


def _run_one_permutation(seed):
    """
    One permutation: shuffle the 9M/7F labels across 16 sample columns,
    recompute statistics for all 8 cells × 13 chromosomes.
    Returns dict: {cell_name: {sex_class: {chrom: {stat_name: value}}}}
    """
    rng = np.random.default_rng(seed)
    perm = rng.permutation(_N_SAMPLES)
    female_idx = perm[:_N_FEMALES]
    male_idx   = perm[_N_FEMALES:]

    out = {}
    for cell_name, gt_class, max_opp, strictness in CELLS:
        female_mask, male_mask = compute_filtered_sites_for_class(
            _GT, male_idx, female_idx, gt_class, max_opp, strictness)

        f_stats = per_chrom_statistics(female_mask, _CHROM_WINDOWS, _CHR_LEN_BP)
        m_stats = per_chrom_statistics(male_mask,   _CHROM_WINDOWS, _CHR_LEN_BP)

        out[cell_name] = {"female_specific": f_stats,
                          "male_specific":   m_stats}
    return out


# ─────────────────────────────────────────────────────────────────────────────
# 4. OBSERVED STATISTICS UNDER REAL LABELS
# ─────────────────────────────────────────────────────────────────────────────
def compute_observed(gt, samples, males, females,
                     chrom_windows, chr_len_bp):
    male_idx   = np.array([samples.index(s) for s in males])
    female_idx = np.array([samples.index(s) for s in females])

    rows = []
    for cell_name, gt_class, max_opp, strictness in CELLS:
        female_mask, male_mask = compute_filtered_sites_for_class(
            gt, male_idx, female_idx, gt_class, max_opp, strictness)

        for sex_class, mask in [("female_specific", female_mask),
                                ("male_specific",   male_mask)]:
            stats = per_chrom_statistics(mask, chrom_windows, chr_len_bp)
            for chrom, st in stats.items():
                rows.append({
                    "cell": cell_name,
                    "sex_class": sex_class,
                    "chrom": chrom,
                    "n_sites": int(mask[chrom_windows[chrom]["mask"]].sum()),
                    "density": st["density"],
                    "peak_top1": st["peak_top1"],
                    "peak_top2": st.get("peak_top2", np.nan),
                })

    return pd.DataFrame(rows)


# ─────────────────────────────────────────────────────────────────────────────
# 5. AGGREGATION — empirical p-values + BH correction
# ─────────────────────────────────────────────────────────────────────────────
def benjamini_hochberg(pvals):
    """Standard BH FDR correction. Returns adjusted p-values."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = ranked * n / (np.arange(n) + 1)
    # Enforce monotonicity
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.minimum(adj, 1.0)
    out = np.empty_like(adj)
    out[order] = adj
    return out


def aggregate_results(observed_df, perm_stats, chroms_ordered):
    """
    perm_stats: dict[(cell, sex_class, chrom, stat_name)] -> 1D array of
                shuffled values, length N_permutations
    """
    rows = []
    for _, obs in observed_df.iterrows():
        cell      = obs["cell"]
        sex_class = obs["sex_class"]
        chrom     = obs["chrom"]
        for stat_name in ["density", "peak_top1", "peak_top2"]:
            obs_val = obs[stat_name]
            if pd.isna(obs_val):
                continue
            null = perm_stats.get((cell, sex_class, chrom, stat_name))
            if null is None:
                continue
            # One-sided: p = (1 + #null >= obs) / (1 + N)
            n_ge = int(np.sum(null >= obs_val))
            p_emp = (1 + n_ge) / (1 + len(null))
            rows.append({
                "cell": cell,
                "sex_class": sex_class,
                "chrom": chrom,
                "statistic": stat_name,
                "observed": obs_val,
                "mean_null": float(np.mean(null)),
                "median_null": float(np.median(null)),
                "max_null": float(np.max(null)),
                "n_perm_ge_observed": n_ge,
                "n_permutations": len(null),
                "p_empirical": p_emp,
            })
    df = pd.DataFrame(rows)

    # BH within each (cell, sex_class, statistic) group across 13 chromosomes
    df["p_BH"] = np.nan
    for key, group in df.groupby(["cell", "sex_class", "statistic"]):
        idx = group.index
        adj = benjamini_hochberg(group["p_empirical"].values)
        df.loc[idx, "p_BH"] = adj

    df["significant_FDR_0.05"] = df["p_BH"] < 0.05
    return df


# ─────────────────────────────────────────────────────────────────────────────
# 6. DIAGNOSTIC PLOT
# ─────────────────────────────────────────────────────────────────────────────
def make_diagnostic_plot(observed_df, perm_stats):
    """One panel per cell, showing chr08 density null vs observed."""
    fig, axes = plt.subplots(2, 4, figsize=(16, 8), sharey=True)
    axes = axes.flatten()
    for ax, (cell_name, _, _, _) in zip(axes, CELLS):
        for sx, color in [("female_specific", "C3"), ("male_specific", "C0")]:
            null = perm_stats.get((cell_name, sx, "chr08", "density"))
            if null is None:
                continue
            obs = observed_df.query("cell == @cell_name and sex_class == @sx "
                                    "and chrom == 'chr08'")["density"].iloc[0]
            ax.hist(null, bins=40, alpha=0.5, color=color,
                    label=f"{sx[:6]} null")
            ax.axvline(obs, color=color, linestyle="--", linewidth=2,
                       label=f"{sx[:6]} obs={obs:.2f}")
        ax.set_title(cell_name, fontsize=9)
        ax.set_xlabel("chr08 density (sites/Mb)")
        ax.legend(fontsize=7)
    fig.suptitle("Permutation null distributions for chr08 density (MH1)",
                 fontsize=12)
    fig.tight_layout()
    PLOT_DIR.mkdir(exist_ok=True)
    fig.savefig(DIAG_PDF)
    print(f"[plot] Saved diagnostic plot to {DIAG_PDF}")


# ─────────────────────────────────────────────────────────────────────────────
# 7. MAIN
# ─────────────────────────────────────────────────────────────────────────────
def main():
    CACHE_DIR.mkdir(exist_ok=True)
    SUMM_DIR.mkdir(exist_ok=True)
    STATS_OUT_DIR.mkdir(exist_ok=True)

    # --- Step 1: parse or load genotype matrix ---
    chrom_arr_long, pos_arr, gt, samples = parse_genotype_file()

    # Normalise chrom names (keep placed only)
    placed = np.array([is_placed(c) for c in chrom_arr_long])
    chrom_arr_long = chrom_arr_long[placed]
    pos_arr        = pos_arr[placed]
    gt             = gt[placed]
    chrom_arr_short = np.array([normalise_chrom(c) for c in chrom_arr_long])
    print(f"[main] {len(pos_arr):,} sites on placed chromosomes")
    print(f"[main] Genotype matrix shape: {gt.shape}")

    # --- Load chromosome lengths ---
    chr_df = pd.read_csv(CHR_LENGTHS, sep="\t")
    chr_df = chr_df[chr_df["CHROM"].apply(is_placed)].copy()
    chr_df["chr"] = chr_df["CHROM"].apply(normalise_chrom)
    chr_len_bp = dict(zip(chr_df["chr"], chr_df["length_bp"]))

    # --- Load sample metadata ---
    males   = [s.strip() for s in open(MALES_FILE) if s.strip()]
    females = [s.strip() for s in open(FEMALES_FILE) if s.strip()]
    print(f"[main] {len(males)} males, {len(females)} females")
    assert len(males) == 9 and len(females) == 7

    # --- Pre-compute window indices per chromosome ---
    chrom_windows = compute_chrom_window_indices(
        chrom_arr_short, pos_arr, chr_len_bp)
    chroms_ordered = sorted(chrom_windows.keys())
    print(f"[main] {len(chroms_ordered)} placed chromosomes: {chroms_ordered}")

    # --- Step 2: observed statistics ---
    print("[main] Computing observed statistics under real labels ...")
    observed_df = compute_observed(gt, samples, males, females,
                                   chrom_windows, chr_len_bp)
    observed_df.to_csv(OBS_TSV, sep="\t", index=False)
    print(f"[main] Saved observed stats to {OBS_TSV}")

    # Sanity print: chr08 in canonical cell
    canon = observed_df.query(
        "cell == 'relaxed_max1_0001' and sex_class == 'female_specific' "
        "and chrom == 'chr08'")
    if not canon.empty:
        r = canon.iloc[0]
        print(f"[main] Sanity check — canonical chr08 female-specific "
              f"(relaxed_max1, 0001): {r['n_sites']} sites, "
              f"density {r['density']:.2f}/Mb, "
              f"top1 peak {r['peak_top1']}, top2 peak {r['peak_top2']}")

    # --- Step 3: load checkpoint or start fresh ---
    if CHECKPOINT.exists():
        print(f"[main] Loading checkpoint: {CHECKPOINT}")
        ckpt = np.load(CHECKPOINT, allow_pickle=True)
        completed = int(ckpt["completed"])
        all_results = ckpt["results"].item()  # dict
        print(f"[main] Resuming from {completed} permutations")
    else:
        completed = 0
        all_results = {}

    # --- Step 4: parallel permutation loop ---
    print(f"[main] Running {N_PERMUTATIONS - completed} permutations on "
          f"{N_CORES} cores ...")
    rng = np.random.default_rng(RNG_SEED)
    seeds_all = rng.integers(0, 2**32 - 1, size=N_PERMUTATIONS)
    seeds_remaining = seeds_all[completed:]

    t0 = time.time()
    batch_results = []

    with Pool(N_CORES, initializer=_worker_init,
              initargs=(gt, chrom_windows, chr_len_bp)) as pool:
        for i, result in enumerate(pool.imap_unordered(
                _run_one_permutation, seeds_remaining, chunksize=4), 1):
            batch_results.append(result)
            if i % 100 == 0:
                rate = i / (time.time() - t0)
                eta_min = (len(seeds_remaining) - i) / rate / 60
                print(f"[perm] {completed + i}/{N_PERMUTATIONS} "
                      f"({rate:.1f}/s, ETA {eta_min:.1f} min)")
            if i % CHECKPOINT_EVERY == 0 or i == len(seeds_remaining):
                # Append to all_results
                for res in batch_results:
                    for cell_name, sx_dict in res.items():
                        for sx, ch_dict in sx_dict.items():
                            for chrom, stats in ch_dict.items():
                                for stat_name, val in stats.items():
                                    key = (cell_name, sx, chrom, stat_name)
                                    if key not in all_results:
                                        all_results[key] = []
                                    all_results[key].append(val)
                batch_results = []
                completed += CHECKPOINT_EVERY if i % CHECKPOINT_EVERY == 0 \
                             else (i % CHECKPOINT_EVERY)
                completed = min(completed, N_PERMUTATIONS)
                np.savez_compressed(CHECKPOINT,
                                    completed=completed,
                                    results=np.array(all_results, dtype=object))
                print(f"[ckpt] Saved at {completed} permutations")

    # Convert lists to arrays for aggregation
    perm_stats = {k: np.asarray(v) for k, v in all_results.items()}
    print(f"[main] Permutations complete in {(time.time()-t0)/60:.1f} min")

    # --- Step 5: aggregate p-values ---
    print("[main] Computing empirical p-values and BH correction ...")
    results_df = aggregate_results(observed_df, perm_stats, chroms_ordered)
    results_df = results_df.sort_values(
        ["cell", "sex_class", "statistic", "p_empirical"])
    results_df.to_csv(RESULTS_TSV, sep="\t", index=False)
    print(f"[main] Saved results to {RESULTS_TSV}")

    # --- Step 6: print key findings ---
    print("\n" + "=" * 72)
    print("KEY RESULTS — chr08, chr09, chr11 (MH1 reference)")
    print("=" * 72)
    keys = results_df[results_df["chrom"].isin(["chr08", "chr09", "chr11"])]
    for _, r in keys.iterrows():
        sig = "***" if r["p_BH"] < 0.001 else \
              "**"  if r["p_BH"] < 0.01  else \
              "*"   if r["p_BH"] < 0.05  else "  "
        print(f"  {sig} {r['cell']:20s} {r['sex_class']:16s} "
              f"{r['chrom']} {r['statistic']:10s}: "
              f"obs={r['observed']:7.2f}, p_emp={r['p_empirical']:.4g}, "
              f"p_BH={r['p_BH']:.4g}")

    # --- Step 7: diagnostic plot ---
    make_diagnostic_plot(observed_df, perm_stats)

    # --- Step 8: save run parameters ---
    params = {
        "n_permutations": N_PERMUTATIONS,
        "n_cores": N_CORES,
        "rng_seed": RNG_SEED,
        "window_size": WINDOW_SIZE,
        "n_males": len(males),
        "n_females": len(females),
        "samples_male": males,
        "samples_female": females,
        "cells": [c[0] for c in CELLS],
        "reference": "MH1",
        "genotype_file": str(GENOTYPE_TSV),
    }
    with open(STATS_OUT_DIR / "permutation_run_params_mh1.json", "w") as fh:
        json.dump(params, fh, indent=2)
    print(f"[main] Saved run parameters to {STATS_OUT_DIR}/permutation_run_params_mh1.json")

    print("\n[main] All done.")


if __name__ == "__main__":
    main()
