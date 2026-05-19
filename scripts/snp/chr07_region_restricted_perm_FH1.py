#!/usr/bin/env python3
"""
chr07_region_restricted_perm_FH1.py

Region-restricted sex-label permutation test for chr07 26.77–26.845 Mb on FH1.

Framework copied from: ~/data/scripts/permute_snp_chr07_region.py  (MH1 version)
MH1 result for comparison: strict_max0_0011 p_BH = 0.0008 (34 observed, null_mean 0.28)

FH1 cluster coordinates: 26,770,000–26,845,000 bp on FH1 chr07
  (equivalent of MH1 26,850,000–26,925,000 bp cluster; same signal on syntenic FH1)

Source data:
  ~/data/snp_pipeline/fh1_analysis/0-1_run_0allowance/merged.genotypes.tsv
  Sample lists from the same directory (males.txt, females.txt, vcf_samples.txt)

Algorithm (identical to MH1 script):
  1. Load chr07 sites from FH1 merged.genotypes.tsv (24–30 Mb window).
  2. Parse tetraploid genotypes → int8 codes (0/1/2/-1).
  3. For each of 8 cells, compute observed counts in 26.77–26.845 Mb.
  4. Permute sex labels (9M/7F balance) 10,000 times.
  5. Compute empirical p-value: (1 + n_ge) / (1 + N_PERM).
  6. BH correction within 8 cells (same scope as MH1 test).

Number of permutations: 10,000  Seed: 42

Output: ~/data/summaries/chr07_region_restricted_perm_FH1.tsv
"""

import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

BASE = Path(__file__).resolve().parent.parent.parent
SNPDIR   = BASE / "snp_pipeline" / "fh1_analysis"
GENO_TSV = SNPDIR / "0-1_run_0allowance" / "merged.genotypes.tsv"
MALES_F  = SNPDIR / "0-1_run_0allowance" / "males.txt"
FEMALES_F= SNPDIR / "0-1_run_0allowance" / "females.txt"
SAMPLES_F= SNPDIR / "0-1_run_0allowance" / "vcf_samples.txt"

OUT_DIR  = BASE / "summaries"
OUT_DIR.mkdir(parents=True, exist_ok=True)

N_PERM    = 10_000
RNG_SEED  = 42
CHR07_TAG = "Urtica_dioica_female_chr_07"
WIN_START = 26_770_000   # FH1 cluster start
WIN_END   = 26_845_000   # FH1 cluster end (75 kb)
LOAD_START= 24_000_000   # wider load window (same as MH1 script)
LOAD_END  = 30_000_000

# Threshold definitions (verbatim from permute_snp_chr07_region.py)
RELAXED_MIN_ALT_F = 5;  RELAXED_MIN_ALT_M = 7
STRICT_MIN_ALT_F  = 6;  STRICT_MIN_ALT_M  = 8
MIN_CALLED_M = 7;        MIN_CALLED_F = 5
STRICT_MIN_CALLED_M = 8; STRICT_MIN_CALLED_F = 6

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

# Spot-check expected values (verified prior)
SPOTCHECKS = {
    "strict_max0_0011": 34,   # 34 female-specific sites in FH1 cluster
    "relaxed_max1_0001": 0,   # 0001 class always 0 in this cluster
    "strict_max0_0001":  0,
}


def parse_gt_to_code(gt: str) -> int:
    """Matches the classifier's callability logic:
      -1 = completely missing (all alleles are '.')
       0 = called but not matching target pattern (including non-tetraploid calls)
       1 = called, exactly 1 alt allele (0001)
       2 = called, exactly 2 alt alleles (0011)
    Non-tetraploid genotypes (e.g. '0/1/1', '0/0/1') are treated as CALLED
    with 0 alt alleles, matching gt_called() in the original classifier which
    counts any non-missing genotype string as callable. This matters when
    some samples produce triploid VCF calls at a site."""
    gt = gt.strip() if gt else ""
    if not gt or gt in {".", "./.", ".|.", "./././.", ".|.|.|.", "././././.", ".|.|.|.|."}:
        return -1  # completely missing
    alleles = re.split(r"[/|]", gt)
    if len(alleles) != 4:
        return 0   # called but non-tetraploid → counts as called, 0-alt for all classes
    alt = sum(1 for a in alleles if a and a != "0")
    if alt == 1: return 1
    if alt == 2: return 2
    return 0


def load_chr07_region() -> tuple:
    samples = [s.strip() for s in open(SAMPLES_F) if s.strip()]
    males   = [s.strip() for s in open(MALES_F)   if s.strip()]
    females = [s.strip() for s in open(FEMALES_F)  if s.strip()]
    n = len(samples)
    male_idx   = np.array([samples.index(s) for s in males])
    female_idx = np.array([samples.index(s) for s in females])

    print(f"Samples: {n} ({len(males)} M, {len(females)} F)")
    print(f"Loading FH1 chr07 positions {LOAD_START:,}–{LOAD_END:,} …")

    positions, gt_rows = [], []
    t0 = time.time()
    with open(GENO_TSV) as fh:
        for line in fh:
            parts = line.split("\t")
            if parts[0] != CHR07_TAG:
                continue
            try:
                pos = int(parts[1])
            except ValueError:
                continue
            if pos < LOAD_START or pos > LOAD_END:
                continue
            positions.append(pos)
            gt_rows.append([parse_gt_to_code(g.strip()) for g in parts[2:2+n]])

    pos_arr = np.array(positions, dtype=np.int64)
    gt_arr  = np.array(gt_rows,  dtype=np.int8)
    win_mask = (pos_arr >= WIN_START) & (pos_arr < WIN_END)

    elapsed = time.time() - t0
    print(f"Loaded {len(pos_arr):,} sites ({elapsed:.1f}s)")
    print(f"  of which {int(win_mask.sum()):,} are in {WIN_START/1e6:.3f}–{WIN_END/1e6:.3f} Mb cluster window")
    return pos_arr, gt_arr, male_idx, female_idx, win_mask


def compute_female_specific(gt, male_idx, female_idx,
                            gt_class, max_opp, strictness) -> np.ndarray:
    is_alt    = (gt == gt_class)
    is_called = (gt >= 0)
    f_alt     = is_alt[:, female_idx].sum(axis=1)
    m_alt     = is_alt[:, male_idx].sum(axis=1)
    f_called  = is_called[:, female_idx].sum(axis=1)
    m_called  = is_called[:, male_idx].sum(axis=1)
    min_f = STRICT_MIN_ALT_F if strictness == "strict" else RELAXED_MIN_ALT_F
    min_m = STRICT_MIN_ALT_M if strictness == "strict" else RELAXED_MIN_ALT_M
    mc_f  = STRICT_MIN_CALLED_F if strictness == "strict" else MIN_CALLED_F
    mc_m  = STRICT_MIN_CALLED_M if strictness == "strict" else MIN_CALLED_M
    return ((f_alt >= min_f) & (f_called >= mc_f) &
            (m_alt <= max_opp) & (m_called >= mc_m))


def main() -> None:
    print(f"chr07 FH1 region-restricted permutation")
    print(f"N_PERM={N_PERM}, seed={RNG_SEED}")
    print(f"Cluster window: {WIN_START:,}–{WIN_END:,} bp (FH1 chr07, {(WIN_END-WIN_START)/1e3:.0f} kb)\n")

    pos_arr, gt_arr, male_idx, female_idx, win_mask = load_chr07_region()
    n_samples = gt_arr.shape[1]
    n_females = len(female_idx)

    # Observed counts
    print("\nObserved female-specific sites in cluster window:")
    obs = {}
    spotcheck_ok = True
    for cell_name, gt_class, max_opp, strictness in CELLS:
        f_mask = compute_female_specific(gt_arr, male_idx, female_idx,
                                        gt_class, max_opp, strictness)
        n_obs = int((f_mask & win_mask).sum())
        obs[cell_name] = n_obs
        exp = SPOTCHECKS.get(cell_name)
        if exp is not None:
            tag = "PASS" if n_obs == exp else f"FAIL (expected {exp})"
            print(f"  [{tag}] {cell_name:25s}: {n_obs}")
            if "FAIL" in tag:
                spotcheck_ok = False
        else:
            print(f"  {cell_name:25s}: {n_obs}")

    if not spotcheck_ok:
        print("\nSTOPPING: spot-check(s) failed.")
        sys.exit(1)

    # Permutations
    print(f"\nRunning {N_PERM:,} permutations …")
    rng = np.random.default_rng(RNG_SEED)
    null = {c: [] for c, *_ in CELLS}
    t0 = time.time()
    for i in range(N_PERM):
        perm    = rng.permutation(n_samples)
        f_idx_p = perm[:n_females]
        m_idx_p = perm[n_females:]
        for cell_name, gt_class, max_opp, strictness in CELLS:
            f_mask = compute_female_specific(gt_arr, m_idx_p, f_idx_p,
                                            gt_class, max_opp, strictness)
            null[cell_name].append(int((f_mask & win_mask).sum()))
        if (i + 1) % 1000 == 0:
            rate = (i + 1) / (time.time() - t0)
            print(f"  [{i+1}/{N_PERM}] {rate:.0f} perm/s", flush=True)

    elapsed = time.time() - t0
    print(f"Done: {N_PERM:,} permutations in {elapsed:.1f}s")
    null = {k: np.array(v) for k, v in null.items()}

    # Results
    p_raw_all = []
    rows = []
    for cell_name, gt_class, max_opp, strictness in CELLS:
        obs_n = obs[cell_name]
        nd    = null[cell_name]
        n_ge  = int((nd >= obs_n).sum())
        p_emp = (1 + n_ge) / (1 + N_PERM)
        fold  = round(obs_n / nd.mean(), 2) if nd.mean() > 0 else float("inf")
        threshold = ("relaxed" if strictness == "relaxed" else "strict") + f"_max{max_opp}"
        cls = "0001" if gt_class == 1 else "0011"
        rows.append({
            "cell":           cell_name,
            "threshold":      threshold,
            "class":          cls,
            "observed":       obs_n,
            "null_mean":      round(float(nd.mean()), 4),
            "null_sd":        round(float(nd.std()),  4),
            "p_raw":          round(p_emp, 6),
            "fold_enrichment": fold,
        })
        p_raw_all.append(p_emp)

    df = pd.DataFrame(rows)
    df["p_BH"] = false_discovery_control(np.array(p_raw_all), method="bh").round(6)
    df["significant_FDR_0.05"] = df["p_BH"] < 0.05

    out_path = OUT_DIR / "chr07_region_restricted_perm_FH1.tsv"
    df[["threshold", "class", "observed", "null_mean", "null_sd",
        "p_raw", "p_BH", "fold_enrichment"]].to_csv(out_path, sep="\t", index=False)
    print(f"\nSaved → {out_path}")

    # Summary
    print("\n" + "=" * 65)
    print("FH1 chr07 cluster (26.770–26.845 Mb) — region-restricted results")
    print("=" * 65)
    print(f"\n  {'cell':25s}  {'obs':>4}  {'null_mean':>9}  {'p_raw':>8}  {'p_BH':>8}  sig")
    print(f"  {'-'*25}  {'----':>4}  {'-'*9}  {'-'*8}  {'-'*8}  ---")
    for _, r in df.iterrows():
        sig = "YES" if r["significant_FDR_0.05"] else "no"
        print(f"  {r['cell']:25s}  {int(r['observed']):>4}  {r['null_mean']:>9.4f}  "
              f"{r['p_raw']:>8.4f}  {r['p_BH']:>8.4f}  {sig}")

    # Comparison with MH1
    best_fh1 = df["p_BH"].min()
    best_fh1_cell = df.loc[df["p_BH"].idxmin(), "cell"]
    mh1_best = 0.0008
    print(f"\n  Best FH1 p_BH = {best_fh1:.4f} ({best_fh1_cell})")
    print(f"  Best MH1 p_BH = {mh1_best:.4f} (strict_max0_0011)")
    if best_fh1 < mh1_best:
        verdict = "FH1 is MORE significant than MH1"
    elif best_fh1 > mh1_best:
        verdict = "FH1 is LESS significant than MH1"
    else:
        verdict = "FH1 and MH1 are equally significant"
    print(f"  → {verdict}")


if __name__ == "__main__":
    main()
