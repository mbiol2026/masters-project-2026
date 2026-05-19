#!/usr/bin/env python3
"""
permute_snp_chr07_region.py  (Task J)

Region-specific sex-label permutation test for chr07 26–27 Mb.

Tests whether the female-specific 0011-class enrichment observed at chr07
26–27 Mb (68–234 sites/Mb) is consistent with random sex-label assignment,
or whether it reflects a genuine label-dependent signal.

Algorithm:
  1. Load chr07 sites from MH1 merged.genotypes.tsv (only chr07 lines).
  2. Parse tetraploid genotypes → int8 codes (0/1/2/-1).
  3. Restrict to positions 24,000,000–30,000,000 Mb for fast iteration.
  4. For each of 8 cells, compute observed counts in 26–27 Mb region.
  5. Permute sex labels (9M/7F balance) 10,000 times.
  6. Compute empirical p-value: fraction of permutations ≥ observed.

Test statistics (per permutation × cell):
  - sites_in_26_27Mb: raw count of female-specific sites in 26–27 Mb
  - density_26_27Mb:  sites / 1 Mb (same as raw count since window = 1 Mb)
  - chr07_background: sites/Mb on full chr07

Outputs:
  ~/data/summaries/stats_test_outputs/snp_label_perm_chr07/
      chr07_26.8mb_perm_results.tsv
      chr07_26.8mb_perm_results.md
      run_log.txt
"""

import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from normalise_chrom_names import normalise_chrom

BASE = Path(__file__).resolve().parent.parent.parent
SNPDIR   = BASE / "snp_pipeline" / "mh1_analysis"
GENO_TSV = SNPDIR / "0-1_run_0allowance" / "merged.genotypes.tsv"
MALES_F  = SNPDIR / "0-1_run_0allowance" / "males.txt"
FEMALES_F= SNPDIR / "0-1_run_0allowance" / "females.txt"
SAMPLES_F= SNPDIR / "0-1_run_0allowance" / "vcf_samples.txt"
CHR_LEN  = BASE / "chr_sizes" / "MH1_chr_lengths.tsv"

OUT_DIR  = BASE / "summaries" / "stats_test_outputs" / "snp_label_perm_chr07"
OUT_DIR.mkdir(parents=True, exist_ok=True)

N_PERM    = 10_000
RNG_SEED  = 42
CHR07_TAG = "Urtica_dioica_male_H1_chr_07"
WIN_START = 26_000_000
WIN_END   = 27_000_000
LOAD_START= 24_000_000   # wider window for chromosome-background comparison
LOAD_END  = 30_000_000

# Filter thresholds (same as main permutation script)
RELAXED_MIN_ALT_F = 5; RELAXED_MIN_ALT_M = 7
STRICT_MIN_ALT_F  = 6; STRICT_MIN_ALT_M  = 8
MIN_CALLED_M = 7;  MIN_CALLED_F = 5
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


def load_chr07_region(log_lines):
    """Read merged.genotypes.tsv for chr07 positions in LOAD_START–LOAD_END."""
    samples = [s.strip() for s in open(SAMPLES_F) if s.strip()]
    males   = [s.strip() for s in open(MALES_F)   if s.strip()]
    females = [s.strip() for s in open(FEMALES_F)  if s.strip()]
    n = len(samples)
    male_idx   = np.array([samples.index(s) for s in males])
    female_idx = np.array([samples.index(s) for s in females])

    log_lines.append(f"Samples: {n} ({len(males)} M, {len(females)} F)")
    log_lines.append(f"Loading chr07 positions {LOAD_START:,}–{LOAD_END:,} ...")

    positions = []
    gt_rows   = []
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
            row = [parse_gt_to_code(g.strip()) for g in parts[2:2+n]]
            positions.append(pos)
            gt_rows.append(row)

    pos_arr = np.array(positions, dtype=np.int64)
    gt_arr  = np.array(gt_rows,  dtype=np.int8)
    elapsed = time.time() - t0
    _msg = f"(loaded {len(pos_arr):,} sites)"
    # compute the count again correctly
    win_mask = (pos_arr >= WIN_START) & (pos_arr < WIN_END)
    log_lines.append(f"Loaded {len(pos_arr):,} sites in LOAD window ({elapsed:.1f}s)")
    log_lines.append(f"  of which {int(win_mask.sum()):,} are in 26–27 Mb test window")
    print(log_lines[-2], flush=True)
    print(log_lines[-1], flush=True)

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


def observed_counts(gt, male_idx, female_idx, win_mask, all_mask):
    rows = []
    for cell_name, gt_class, max_opp, strictness in CELLS:
        f_mask = compute_female_specific(gt, male_idx, female_idx,
                                        gt_class, max_opp, strictness)
        n_win  = int((f_mask & win_mask).sum())
        n_all  = int((f_mask & all_mask).sum())
        chr_len_mb = 47.76   # MH1 chr07 length
        rows.append({
            "cell":              cell_name,
            "n_in_26_27Mb":      n_win,
            "density_26_27Mb":   float(n_win),     # 1 Mb window
            "n_in_load_window":  n_all,
            "load_window_Mb":    (LOAD_END - LOAD_START) / 1e6,
            "load_density":      n_all / ((LOAD_END - LOAD_START) / 1e6),
        })
    return pd.DataFrame(rows)


def run_permutations(gt, win_mask, all_mask, obs_df, log_lines):
    n_samples = gt.shape[1]
    n_females = 7
    rng = np.random.default_rng(RNG_SEED)

    # Null distributions: n_in_26_27Mb per cell per permutation
    null = {row["cell"]: [] for _, row in obs_df.iterrows()}

    t0 = time.time()
    for i in range(N_PERM):
        perm      = rng.permutation(n_samples)
        f_idx_p   = perm[:n_females]
        m_idx_p   = perm[n_females:]
        for cell_name, gt_class, max_opp, strictness in CELLS:
            f_mask = compute_female_specific(gt, m_idx_p, f_idx_p,
                                            gt_class, max_opp, strictness)
            null[cell_name].append(int((f_mask & win_mask).sum()))
        if (i+1) % 1000 == 0:
            rate = (i+1) / (time.time()-t0)
            print(f"  [{i+1}/{N_PERM}] ({rate:.0f}/s)", flush=True)

    elapsed = time.time()-t0
    log_lines.append(f"Permutations complete: {N_PERM:,} in {elapsed:.1f}s")
    return {k: np.array(v) for k, v in null.items()}


def build_results(obs_df, null_dists, log_lines):
    rows = []
    for _, obs in obs_df.iterrows():
        cell  = obs["cell"]
        obs_n = int(obs["n_in_26_27Mb"])
        null  = null_dists[cell]
        n_ge  = int((null >= obs_n).sum())
        p_emp = (1 + n_ge) / (1 + N_PERM)
        rows.append({
            "cell":            cell,
            "observed_sites":  obs_n,
            "mean_null":       round(float(null.mean()), 2),
            "sd_null":         round(float(null.std()),  2),
            "max_null":        int(null.max()),
            "p_empirical":     round(p_emp, 6),
            "note":            "female-specific sites in chr07 26–27 Mb",
        })
    df = pd.DataFrame(rows)

    # BH correction within this test (8 cells = 8 hypotheses)
    from scipy.stats import false_discovery_control
    df["p_BH"] = false_discovery_control(df["p_empirical"].values, method="bh").round(6)
    df["significant_FDR_0.05"] = df["p_BH"] < 0.05
    return df


def write_markdown(df, path: Path, log_lines):
    lines = [
        "# Chr07 26–27 Mb SNP label-permutation results",
        "",
        f"**N_PERM:** {N_PERM:,}  |  **Seed:** {RNG_SEED}  |  **Reference:** MH1",
        "",
        "Test: female-specific sites in chr07 26,000,000–27,000,000 bp",
        "under permuted 9M/7F sex labels (10,000 replicates).",
        "",
        "| Cell | Observed | Mean null | SD null | Max null | p_emp | p_BH | Sig |",
        "|------|----------|-----------|---------|----------|-------|------|-----|",
    ]
    for _, r in df.iterrows():
        sig = "**Yes**" if r["significant_FDR_0.05"] else "No"
        lines.append(
            f"| {r['cell']} | {int(r['observed_sites'])} | "
            f"{r['mean_null']:.1f} | {r['sd_null']:.1f} | "
            f"{int(r['max_null'])} | {r['p_empirical']:.4f} | "
            f"{r['p_BH']:.4f} | {sig} |"
        )
    lines += ["", "## Key finding", ""]
    # Identify which cells are significant
    sig_cells = df[df["significant_FDR_0.05"]]["cell"].tolist()
    non_sig   = df[~df["significant_FDR_0.05"]]["cell"].tolist()
    if sig_cells:
        lines.append(f"**Significant (p_BH < 0.05):** {', '.join(sig_cells)}")
        lines.append("")
        lines.append("The chr07 26.8 Mb enrichment survives label permutation in these cells.")
    else:
        lines.append("**No cells reach significance (p_BH < 0.05) after correction.**")
        lines.append("")
        lines.append(
            "The chr07 26.8 Mb enrichment does NOT survive label permutation. "
            "This is consistent with the 0011-class signal being a haplotype-sex "
            "confound rather than a genuine sex-specific locus."
        )
    path.write_text("\n".join(lines) + "\n")
    log_lines.append(f"Markdown written: {path}")


def main():
    log_lines = [
        "chr07 26–27 Mb SNP label-permutation test",
        f"N_PERM={N_PERM}, seed={RNG_SEED}",
        f"Test window: {WIN_START:,}–{WIN_END:,} (chr07, MH1 reference)",
        "",
    ]
    print("\n".join(log_lines), flush=True)

    pos_arr, gt_arr, male_idx, female_idx, win_mask = load_chr07_region(log_lines)
    all_mask = np.ones(len(pos_arr), dtype=bool)   # all sites in load window

    print("Computing observed statistics ...", flush=True)
    obs_df = observed_counts(gt_arr, male_idx, female_idx, win_mask, all_mask)

    print("Observed counts in 26–27 Mb:")
    for _, r in obs_df.iterrows():
        print(f"  {r['cell']:25s}: {int(r['n_in_26_27Mb'])} sites")

    print(f"\nRunning {N_PERM:,} permutations ...", flush=True)
    null_dists = run_permutations(gt_arr, win_mask, all_mask, obs_df, log_lines)

    print("Building results ...", flush=True)
    results = build_results(obs_df, null_dists, log_lines)

    tsv_path = OUT_DIR / "chr07_26.8mb_perm_results.tsv"
    md_path  = OUT_DIR / "chr07_26.8mb_perm_results.md"
    log_path = OUT_DIR / "run_log.txt"

    results.to_csv(tsv_path, sep="\t", index=False)
    log_lines.append(f"TSV written: {tsv_path}")

    write_markdown(results, md_path, log_lines)

    log_path.write_text("\n".join(log_lines))

    print("\n=== RESULTS ===")
    print(results[["cell","observed_sites","mean_null","p_empirical","p_BH",
                   "significant_FDR_0.05"]].to_string(index=False))
    print(f"\nOutputs in: {OUT_DIR}")


if __name__ == "__main__":
    main()
