#!/usr/bin/env python3
"""
chr08_region_restricted_perm.py

Region-restricted sex-label permutation test for chr08 Peak 1 and Peak 2.

Applies the identical framework as permute_snp_chr07_region.py (Task J),
adapted from that script, so the two candidates can be compared on the
same statistical metric.

Algorithm (copied from chr07 script):
  1. Load chr08 sites from merged.genotypes.tsv (only chr08 lines in
     a window covering both peaks).
  2. Parse tetraploid genotypes → int8 codes (0/1/2/-1).
  3. For each of 8 cells, compute observed counts in Peak 1, Peak 2,
     and Peak 1+2 combined.
  4. Permute sex labels (9M/7F balance) 10,000 times.
  5. For each permutation, recount sites in each interval.
  6. Compute empirical p-value: (1 + n_ge) / (1 + N_PERM).
  7. BH correction within 8 cells (same scope as chr07 test).

Run for two references (MH1, FH1) independently; BH applied separately
within each reference's 8 cells per interval type.

Source data:
  MH1: ~/data/snp_pipeline/mh1_analysis/0-1_run_0allowance/merged.genotypes.tsv
  FH1: ~/data/snp_pipeline/fh1_analysis/0-1_run_0allowance/merged.genotypes.tsv
  Sample lists: same directory (males.txt, females.txt, vcf_samples.txt)

Reference to chr07 script:
  ~/data/scripts/permute_snp_chr07_region.py  (framework source)

Peak interval coordinates (1 Mb each):
  MH1  Peak 1: 12,990,000 – 13,990,000 bp
  MH1  Peak 2: 25,530,000 – 26,530,000 bp
  FH1  Peak 1: 12,950,000 – 13,950,000 bp
  FH1  Peak 2: 25,600,000 – 26,600,000 bp

Number of permutations: 10,000

Output: ~/data/summaries/chr08_region_restricted_perm.tsv
"""

import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

BASE = Path(__file__).resolve().parent.parent.parent
OUTDIR  = BASE / "summaries"
OUTDIR.mkdir(parents=True, exist_ok=True)

N_PERM   = 10_000
RNG_SEED = 42

# ── Reference-specific config ─────────────────────────────────────────────────
REFS = [
    {
        "name":       "MH1",
        "geno_dir":   BASE / "snp_pipeline" / "mh1_analysis" / "0-1_run_0allowance",
        "chr08_tag":  "Urtica_dioica_male_H1_chr_08",
        "peak1":      (12_990_000, 13_990_000),
        "peak2":      (25_530_000, 26_530_000),
        "load_start": 12_000_000,
        "load_end":   27_000_000,
    },
    {
        "name":       "FH1",
        "geno_dir":   BASE / "snp_pipeline" / "fh1_analysis" / "0-1_run_0allowance",
        "chr08_tag":  "Urtica_dioica_female_chr_08",
        "peak1":      (12_950_000, 13_950_000),
        "peak2":      (25_600_000, 26_600_000),
        "load_start": 12_000_000,
        "load_end":   27_000_000,
    },
]

# ── Threshold definitions (verbatim from permute_snp_chr07_region.py) ─────────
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

# ── Spot-check expected values (from verification_chr08_chr07_threshold_grid.tsv) ──
SPOTCHECKS_MH1 = {
    ("strict_max0_0001",  "combined"): 10,
    ("relaxed_max1_0001", "combined"): 64,
}
SPOTCHECKS_FH1 = {
    ("strict_max0_0001",  "combined"):  0,
}

# ── Genotype parsing (verbatim from chr07 script) ────────────────────────────
def parse_gt_to_code(gt: str) -> int:
    if not gt or "." in gt:
        return -1
    alleles = re.split(r"[/|]", gt)
    if len(alleles) != 4:
        return -1
    alt = sum(1 for a in alleles if a and a != "0")
    if alt == 1: return 1
    if alt == 2: return 2
    return 0


def load_chr08(ref_cfg: dict) -> tuple:
    """Load chr08 sites in the peak window from merged.genotypes.tsv."""
    geno_dir  = ref_cfg["geno_dir"]
    geno_tsv  = geno_dir / "merged.genotypes.tsv"
    samples_f = geno_dir / "vcf_samples.txt"
    males_f   = geno_dir / "males.txt"
    females_f = geno_dir / "females.txt"

    samples = [s.strip() for s in open(samples_f) if s.strip()]
    males   = [s.strip() for s in open(males_f)   if s.strip()]
    females = [s.strip() for s in open(females_f)  if s.strip()]
    n = len(samples)
    male_idx   = np.array([samples.index(s) for s in males])
    female_idx = np.array([samples.index(s) for s in females])

    chr8_tag   = ref_cfg["chr08_tag"]
    load_start = ref_cfg["load_start"]
    load_end   = ref_cfg["load_end"]

    print(f"  Loading {ref_cfg['name']} chr08 {load_start//1_000_000}–"
          f"{load_end//1_000_000} Mb ...", flush=True)
    t0 = time.time()

    positions = []
    gt_rows   = []
    with open(geno_tsv) as fh:
        for line in fh:
            parts = line.split("\t")
            if parts[0] != chr8_tag:
                continue
            try:
                pos = int(parts[1])
            except ValueError:
                continue
            if pos < load_start or pos > load_end:
                continue
            row = [parse_gt_to_code(g.strip()) for g in parts[2:2+n]]
            positions.append(pos)
            gt_rows.append(row)

    pos_arr = np.array(positions, dtype=np.int64)
    gt_arr  = np.array(gt_rows,  dtype=np.int8)

    p1lo, p1hi = ref_cfg["peak1"]
    p2lo, p2hi = ref_cfg["peak2"]
    peak1_mask = (pos_arr >= p1lo) & (pos_arr <= p1hi)
    peak2_mask = (pos_arr >= p2lo) & (pos_arr <= p2hi)

    elapsed = time.time() - t0
    print(f"  Loaded {len(pos_arr):,} sites ({elapsed:.1f}s)", flush=True)
    print(f"  Peak1 range [{p1lo:,}–{p1hi:,}]: {peak1_mask.sum():,} sites", flush=True)
    print(f"  Peak2 range [{p2lo:,}–{p2hi:,}]: {peak2_mask.sum():,} sites", flush=True)

    return pos_arr, gt_arr, male_idx, female_idx, peak1_mask, peak2_mask


# ── Classification (verbatim from chr07 script) ──────────────────────────────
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


# ── Spot-check observed counts ───────────────────────────────────────────────
def spot_check(ref_name, cell_name, p1, p2):
    combined = p1 + p2
    expected_combined = (SPOTCHECKS_MH1 if ref_name == "MH1" else SPOTCHECKS_FH1).get(
        (cell_name, "combined"))
    if expected_combined is None:
        return True
    if combined != expected_combined:
        print(f"\n  SPOT-CHECK FAIL: {ref_name} {cell_name} combined="
              f"{combined} (expected {expected_combined})", flush=True)
        return False
    print(f"  [PASS] {ref_name} {cell_name} combined={combined}", flush=True)
    return True


# ── Run permutations for one reference ───────────────────────────────────────
def run_one_reference(ref_cfg: dict, chr07_df: pd.DataFrame) -> list[dict]:
    ref_name = ref_cfg["name"]
    print(f"\n{'='*60}\nReference: {ref_name}\n{'='*60}", flush=True)

    _, gt_arr, male_idx, female_idx, p1_mask, p2_mask = load_chr08(ref_cfg)
    combined_mask = p1_mask | p2_mask

    # Observed counts
    print(f"\n  Observed counts:", flush=True)
    obs = {}
    spotcheck_ok = True
    for cell_name, gt_class, max_opp, strictness in CELLS:
        f_mask = compute_female_specific(gt_arr, male_idx, female_idx,
                                        gt_class, max_opp, strictness)
        n_p1 = int((f_mask & p1_mask).sum())
        n_p2 = int((f_mask & p2_mask).sum())
        n_cb = n_p1 + n_p2
        obs[cell_name] = (n_p1, n_p2, n_cb)
        print(f"    {cell_name:25s}: P1={n_p1:>4}  P2={n_p2:>4}  Combined={n_cb:>4}",
              flush=True)
        if not spot_check(ref_name, cell_name, n_p1, n_p2):
            spotcheck_ok = False

    if not spotcheck_ok:
        print("\nSTOPPING: spot-check(s) failed.", flush=True)
        sys.exit(1)

    # Null distributions
    n_samples = gt_arr.shape[1]
    n_females = len(female_idx)
    rng = np.random.default_rng(RNG_SEED)

    null_p1 = {c: [] for c, *_ in CELLS}
    null_p2 = {c: [] for c, *_ in CELLS}
    null_cb = {c: [] for c, *_ in CELLS}

    print(f"\n  Running {N_PERM:,} permutations ...", flush=True)
    t0 = time.time()
    for i in range(N_PERM):
        perm    = rng.permutation(n_samples)
        f_idx_p = perm[:n_females]
        m_idx_p = perm[n_females:]
        for cell_name, gt_class, max_opp, strictness in CELLS:
            f_mask = compute_female_specific(gt_arr, m_idx_p, f_idx_p,
                                            gt_class, max_opp, strictness)
            null_p1[cell_name].append(int((f_mask & p1_mask).sum()))
            null_p2[cell_name].append(int((f_mask & p2_mask).sum()))
            null_cb[cell_name].append(int((f_mask & combined_mask).sum()))
        if (i + 1) % 1000 == 0:
            rate = (i + 1) / (time.time() - t0)
            print(f"    [{i+1}/{N_PERM}] {rate:.0f} perm/s", flush=True)
    elapsed = time.time() - t0
    print(f"  Done: {N_PERM:,} permutations in {elapsed:.1f}s", flush=True)

    null_p1 = {k: np.array(v) for k, v in null_p1.items()}
    null_p2 = {k: np.array(v) for k, v in null_p2.items()}
    null_cb = {k: np.array(v) for k, v in null_cb.items()}

    # Build rows
    rows = []
    for interval_label, null_dict, obs_key in [
        ("Peak1",    null_p1, 0),
        ("Peak2",    null_p2, 1),
        ("Combined", null_cb, 2),
    ]:
        p_raw_vals = []
        obs_vals   = []
        for cell_name, *_ in CELLS:
            obs_n  = obs[cell_name][obs_key]
            null   = null_dict[cell_name]
            n_ge   = int((null >= obs_n).sum())
            p_emp  = (1 + n_ge) / (1 + N_PERM)
            obs_vals.append(obs_n)
            p_raw_vals.append(round(p_emp, 6))

        p_bh = false_discovery_control(np.array(p_raw_vals), method="bh")

        for j, (cell_name, gt_class, max_opp, strictness) in enumerate(CELLS):
            threshold = ("relaxed" if strictness == "relaxed" else "strict") + \
                        f"_max{max_opp}"
            cls = "0001" if gt_class == 1 else "0011"
            obs_n = obs_vals[j]
            null  = null_dict[cell_name]
            fold  = round(obs_n / float(null.mean()), 2) if null.mean() > 0 else float("inf")

            # chr07 comparison (MH1 only)
            chr07_obs = chr07_p_bh = chr07_null_mean = ""
            if ref_name == "MH1" and interval_label == "Combined":
                c7_row = chr07_df[chr07_df["cell"] == cell_name]
                if not c7_row.empty:
                    chr07_obs      = int(c7_row.iloc[0]["observed_sites"])
                    chr07_null_mean= round(float(c7_row.iloc[0]["mean_null"]), 2)
                    chr07_p_bh     = float(c7_row.iloc[0]["p_BH"])

            rows.append({
                "reference":       ref_name,
                "threshold":       threshold,
                "class":           cls,
                "interval":        interval_label,
                "observed":        obs_n,
                "null_mean":       round(float(null.mean()), 2),
                "null_sd":         round(float(null.std()),  2),
                "p_raw":           p_raw_vals[j],
                "p_BH":            round(float(p_bh[j]),    6),
                "fold_enrichment": fold,
                "chr07_observed":  chr07_obs,
                "chr07_null_mean": chr07_null_mean,
                "chr07_p_BH":      chr07_p_bh,
            })

    return rows


# ── Main ──────────────────────────────────────────────────────────────────────
def main() -> None:
    # Load chr07 results for comparison
    chr07_path = (BASE / "summaries" / "stats_test_outputs" /
                  "snp_label_perm_chr07" / "chr07_26.8mb_perm_results.tsv")
    chr07_df = pd.read_csv(chr07_path, sep="\t")

    # Spot-check chr07 p_BH for strict_max0_0011
    c7_check = chr07_df[chr07_df["cell"] == "strict_max0_0011"]["p_BH"].values
    if len(c7_check) == 0 or abs(c7_check[0] - 0.0008) > 0.0001:
        print(f"SPOT-CHECK FAIL: chr07 strict_max0_0011 p_BH = "
              f"{c7_check[0] if len(c7_check) else 'MISSING'} (expected 0.0008)")
        sys.exit(1)
    print(f"[PASS] chr07 strict_max0_0011 p_BH = {c7_check[0]}")

    all_rows = []
    for ref_cfg in REFS:
        all_rows.extend(run_one_reference(ref_cfg, chr07_df))

    out_df = pd.DataFrame(all_rows, columns=[
        "reference", "threshold", "class", "interval",
        "observed", "null_mean", "null_sd", "p_raw", "p_BH", "fold_enrichment",
        "chr07_observed", "chr07_null_mean", "chr07_p_BH",
    ])
    out_path = OUTDIR / "chr08_region_restricted_perm.tsv"
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"\nSaved → {out_path}  ({len(out_df)} rows)", flush=True)

    # ── Stdout summary ─────────────────────────────────────────────────────────
    print("\n" + "="*72)
    print("SUMMARY: chr08 Peak1+Peak2 (Combined) region-restricted permutation")
    print("="*72)

    combined = out_df[out_df["interval"] == "Combined"]
    print(f"\n{'ref':>4}  {'threshold':16s}  {'cls':5s}  "
          f"{'obs':>5}  {'null_mean':>9}  {'p_BH':>8}  "
          f"{'c7_obs':>6}  {'c7_p_BH':>8}")
    print("-" * 75)
    for _, r in combined.iterrows():
        c7o = str(r["chr07_observed"]) if r["chr07_observed"] != "" else "—"
        c7p = f"{r['chr07_p_BH']:.4f}" if r["chr07_p_BH"] != "" else "—"
        print(f"  {r.reference:>4}  {r.threshold:16s}  {r['class']:5s}  "
              f"{r.observed:>5}  {r.null_mean:>9.2f}  {r.p_BH:>8.4f}  "
              f"{c7o:>6}  {c7p:>8}")

    print("\n" + "="*72)
    print("Comparison: best chr08 p_BH vs best chr07 p_BH (same metric)")
    print("="*72)
    best_chr08 = combined.loc[combined["p_BH"].idxmin()]
    c7_best    = chr07_df.loc[chr07_df["p_BH"].idxmin()]
    print(f"\n  Best chr08: {best_chr08.reference} {best_chr08.threshold} "
          f"{best_chr08['class']}  obs={int(best_chr08.observed)}  "
          f"p_BH={best_chr08.p_BH:.6f}")
    print(f"  Best chr07: {c7_best['cell']}  obs={int(c7_best.observed_sites)}  "
          f"p_BH={c7_best['p_BH']:.6f}")
    chr08_wins = best_chr08["p_BH"] < c7_best["p_BH"]
    winner = "chr08" if chr08_wins else ("chr07" if best_chr08["p_BH"] > c7_best["p_BH"] else "tie")
    print(f"\n  → Comparison favours: {winner} (lower p_BH = stronger enrichment)")
    print(f"\n  Note: chr07 test uses 1 Mb window (26–27 Mb, MH1 only).")
    print(f"  chr08 Combined test uses two 1 Mb peaks summed (Peak1 + Peak2).")
    print(f"  Direct p_BH comparison is valid; intervals differ in size.")


if __name__ == "__main__":
    main()
