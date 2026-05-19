#!/usr/bin/env python3
"""
findzx_clusters_independent.py

Independent, region-first characterisation of findZX outlier clusters.
No conditioning on SNP or k-mer candidates.

Configurations:
  FH1+XY  — XY_FH1  run (heterogametic = males)
  MH1+ZW  — MH1_ZW  run (heterogametic = females)

Statistics:
  coverage      — diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out
  heterozygosity — diffHeterozygosity.50000bp.outlier.out

Clustering rules:
  - ≥3 outlier windows
  - Adjacent or within 100 kb gap (end-to-start)
  - Same direction (positive / negative) — mixed-direction NOT merged

Cross-statistic concordance: same config, ±100 kb overlap with cluster
  in other statistic.

Cross-config concordance: same statistic, ±100 kb overlap (matched by
  chromosome number) in other configuration.

Outputs:
  ~/data/summaries/findzx_clusters_independent.tsv
  ~/data/summaries/findzx_clusters_concordance.tsv
  ~/data/summaries/findzx_clusters_cross_config.tsv
"""

from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent.parent.parent
FZDIR  = BASE / "findzx_results"
OUTDIR = BASE / "summaries"
OUTDIR.mkdir(parents=True, exist_ok=True)

WINDOW_BP = 50_000
GAP_MAX   = 100_000   # max end-to-start gap to extend cluster
MIN_WIN   = 3

CONFIGS = [
    dict(config="FH1+XY", run_dir=FZDIR / "XY_FH1",
         cov_file="diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out",
         het_file="diffHeterozygosity.50000bp.outlier.out"),
    dict(config="MH1+ZW", run_dir=FZDIR / "MH1_ZW",
         cov_file="diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out",
         het_file="diffHeterozygosity.50000bp.outlier.out"),
]


# ── Data loading ──────────────────────────────────────────────────────────────

def load_outliers(path: Path, config: str, statistic: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df["config"]    = config
    df["statistic"] = statistic
    df["chr_num"]   = df["chr"].str.extract(r"chr_(\d+)").astype(int)
    df["direction"] = np.where(df["diff"] > 0, "positive", "negative")
    return df[["config", "statistic", "chr_num", "chr",
               "start", "end", "diff", "direction"]].copy()


# ── Clustering ────────────────────────────────────────────────────────────────

def find_clusters(df: pd.DataFrame) -> list[dict]:
    """
    Within each (chr_num, direction) group, merge windows where
    the gap between consecutive windows (start_next - end_prev) ≤ GAP_MAX.
    Keep clusters with ≥ MIN_WIN windows.
    """
    clusters = []
    config    = df["config"].iloc[0]
    statistic = df["statistic"].iloc[0]

    for (chr_num, direction), grp in df.groupby(["chr_num", "direction"]):
        grp = grp.sort_values("start").reset_index(drop=True)
        starts = grp["start"].values
        ends   = grp["end"].values
        diffs  = grp["diff"].values
        chr_tag = grp["chr"].iloc[0]

        # greedy merge
        cs, ce, cd = [starts[0]], [ends[0]], [diffs[0]]
        for i in range(1, len(starts)):
            gap = starts[i] - ce[-1]
            if gap <= GAP_MAX:
                cs.append(starts[i]); ce.append(ends[i]); cd.append(diffs[i])
            else:
                if len(cs) >= MIN_WIN:
                    clusters.append(_make_cluster(
                        config, statistic, chr_num, chr_tag,
                        direction, cs, ce, cd))
                cs, ce, cd = [starts[i]], [ends[i]], [diffs[i]]
        if len(cs) >= MIN_WIN:
            clusters.append(_make_cluster(
                config, statistic, chr_num, chr_tag,
                direction, cs, ce, cd))

    return clusters


def _make_cluster(config, statistic, chr_num, chr_tag,
                  direction, starts, ends, diffs) -> dict:
    return dict(
        config=config,
        statistic=statistic,
        chromosome=f"chr{chr_num:02d}",
        chr_tag=chr_tag,
        chr_num=chr_num,
        cluster_start_bp=int(starts[0]),
        cluster_end_bp=int(ends[-1]),
        n_windows=len(starts),
        direction=direction,
        mean_diff=round(float(np.mean(diffs)), 6),
        max_abs_diff=round(float(np.max(np.abs(diffs))), 6),
        span_kb=round((ends[-1] - starts[0]) / 1e3, 1),
    )


# ── Concordance helpers ───────────────────────────────────────────────────────

def clusters_overlap(s1, e1, s2, e2, margin=100_000) -> bool:
    """True if [s1,e1] and [s2,e2] are within margin bp of each other."""
    return (s1 - margin <= e2) and (s2 - margin <= e1)


def find_concordant(cluster: dict, other_clusters: list[dict],
                    match_chr_by: str = "chr_tag") -> dict | None:
    """Return the best (largest) overlapping cluster from other_clusters, or None."""
    best = None
    for oc in other_clusters:
        if match_chr_by == "chr_num":
            same_chr = (cluster["chr_num"] == oc["chr_num"])
        else:
            same_chr = (cluster["chr_tag"] == oc["chr_tag"])
        if not same_chr:
            continue
        if clusters_overlap(cluster["cluster_start_bp"], cluster["cluster_end_bp"],
                            oc["cluster_start_bp"], oc["cluster_end_bp"]):
            if best is None or oc["n_windows"] > best["n_windows"]:
                best = oc
    return best


# ── Main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    # ── Load all outlier data ─────────────────────────────────────────────────
    all_outliers: dict[tuple, pd.DataFrame] = {}
    for cfg in CONFIGS:
        tdir = cfg["run_dir"] / "tables"
        cov = load_outliers(tdir / cfg["cov_file"], cfg["config"], "coverage")
        het = load_outliers(tdir / cfg["het_file"],  cfg["config"], "heterozygosity")
        all_outliers[(cfg["config"], "coverage")]       = cov
        all_outliers[(cfg["config"], "heterozygosity")] = het

    # ── Task 1: find all clusters ─────────────────────────────────────────────
    all_clusters: dict[tuple, list[dict]] = {}
    for key, df in all_outliers.items():
        clust = find_clusters(df)
        all_clusters[key] = clust
        print(f"  {key[0]:8s} / {key[1]:15s}  →  {len(clust)} clusters")

    flat_clusters = [c for lst in all_clusters.values() for c in lst]
    clust_df = pd.DataFrame(flat_clusters)

    cols_out = ["config", "statistic", "chromosome",
                "cluster_start_bp", "cluster_end_bp",
                "n_windows", "direction",
                "mean_diff", "max_abs_diff", "span_kb"]
    out1 = OUTDIR / "findzx_clusters_independent.tsv"
    clust_df[cols_out].sort_values(
        ["config", "statistic", "chromosome", "cluster_start_bp"]
    ).to_csv(out1, sep="\t", index=False)
    print(f"\nSaved → {out1}  ({len(clust_df)} clusters total)")

    # ── Task 2: top-10 per config × statistic ─────────────────────────────────
    print("\n" + "=" * 72)
    print("Top-10 clusters by n_windows per configuration × statistic")
    print("=" * 72)
    for (config, stat), clust in all_clusters.items():
        ranked = sorted(clust, key=lambda c: c["n_windows"], reverse=True)[:10]
        print(f"\n  {config} / {stat}")
        print(f"  {'Chr':6s}  {'Start(Mb)':>9}  {'End(Mb)':>8}  "
              f"{'Span(kb)':>8}  {'N_win':>5}  {'Dir':>8}  {'mean_diff':>10}")
        print(f"  {'─'*6}  {'─'*9}  {'─'*8}  {'─'*8}  {'─'*5}  {'─'*8}  {'─'*10}")
        for c in ranked:
            print(f"  {c['chromosome']:6s}  "
                  f"{c['cluster_start_bp']/1e6:>9.3f}  "
                  f"{c['cluster_end_bp']/1e6:>8.3f}  "
                  f"{c['span_kb']:>8.1f}  "
                  f"{c['n_windows']:>5d}  "
                  f"{c['direction']:>8s}  "
                  f"{c['mean_diff']:>10.5f}")

    # ── Task 3: cross-statistic concordance ───────────────────────────────────
    conc_rows = []
    for (config, stat), clust in all_clusters.items():
        other_stat = "heterozygosity" if stat == "coverage" else "coverage"
        other_clust = all_clusters.get((config, other_stat), [])
        for c in clust:
            best = find_concordant(c, other_clust, match_chr_by="chr_tag")
            conc_rows.append(dict(
                config=config,
                primary_statistic=stat,
                chromosome=c["chromosome"],
                cluster_start_bp=c["cluster_start_bp"],
                cluster_end_bp=c["cluster_end_bp"],
                primary_n_windows=c["n_windows"],
                primary_direction=c["direction"],
                has_concordant_other_statistic=("yes" if best else "no"),
                other_statistic_n_windows=(best["n_windows"] if best else 0),
                other_statistic_direction=(best["direction"] if best else ""),
            ))

    conc_df = pd.DataFrame(conc_rows)
    out2 = OUTDIR / "findzx_clusters_concordance.tsv"
    conc_df.to_csv(out2, sep="\t", index=False)
    print(f"\nSaved → {out2}  ({len(conc_df)} rows)")

    # ── Task 4: cross-config concordance ─────────────────────────────────────
    cross_rows = []
    for (config, stat), clust in all_clusters.items():
        other_config = "MH1+ZW" if config == "FH1+XY" else "FH1+XY"
        other_clust  = all_clusters.get((other_config, stat), [])
        for c in clust:
            best = find_concordant(c, other_clust, match_chr_by="chr_num")
            if best:
                dir_match = (c["direction"] == best["direction"])
                dir_note  = "same_sign" if dir_match else "opposite_sign"
            else:
                dir_note = ""
            cross_rows.append(dict(
                config=config,
                statistic=stat,
                chromosome=c["chromosome"],
                cluster_start_bp=c["cluster_start_bp"],
                cluster_end_bp=c["cluster_end_bp"],
                primary_n_windows=c["n_windows"],
                primary_direction=c["direction"],
                has_concordant_other_config=("yes" if best else "no"),
                other_config_n_windows=(best["n_windows"] if best else 0),
                other_config_direction=(best["direction"] if best else ""),
                direction_sign_comparison=dir_note,
            ))

    cross_df = pd.DataFrame(cross_rows)
    out3 = OUTDIR / "findzx_clusters_cross_config.tsv"
    cross_df.to_csv(out3, sep="\t", index=False)
    print(f"Saved → {out3}  ({len(cross_df)} rows)")

    # ── Stdout summary ────────────────────────────────────────────────────────
    _print_summary(all_clusters, conc_df, cross_df, clust_df)


def _print_summary(all_clusters, conc_df, cross_df, clust_df) -> None:
    print("\n" + "=" * 72)
    print("findZX independent summary — region-first characterisation")
    print("=" * 72)

    # (a) cluster counts
    print("\n(a) Clusters identified (≥3 windows, gap ≤100 kb, same direction):")
    total = 0
    for (config, stat), clust in all_clusters.items():
        n = len(clust)
        total += n
        print(f"    {config:8s} / {stat:15s}: {n} clusters")
    print(f"    Total: {total}")

    # (b) top 5 across all configs/stats by n_windows
    print("\n(b) Top 5 clusters genome-wide by n_windows (all configurations):")
    top5 = clust_df.nlargest(5, "n_windows")[
        ["config", "statistic", "chromosome",
         "cluster_start_bp", "cluster_end_bp",
         "n_windows", "direction", "span_kb"]
    ]
    print(f"  {'Config':8s}  {'Stat':15s}  {'Chr':6s}  "
          f"{'Start(Mb)':>9}  {'End(Mb)':>8}  {'Span(kb)':>8}  "
          f"{'N_win':>5}  {'Dir':>8}")
    print(f"  {'─'*8}  {'─'*15}  {'─'*6}  {'─'*9}  {'─'*8}  {'─'*8}  {'─'*5}  {'─'*8}")
    for _, r in top5.iterrows():
        print(f"  {r['config']:8s}  {r['statistic']:15s}  {r['chromosome']:6s}  "
              f"{r['cluster_start_bp']/1e6:>9.3f}  "
              f"{r['cluster_end_bp']/1e6:>8.3f}  "
              f"{r['span_kb']:>8.1f}  "
              f"{r['n_windows']:>5d}  "
              f"{r['direction']:>8s}")

    # (c) cross-statistic concordance
    yes_conc = conc_df[conc_df["has_concordant_other_statistic"] == "yes"]
    print(f"\n(c) Cross-statistic concordance (coverage AND heterozygosity, same config):")
    print(f"    {len(yes_conc)} of {len(conc_df)} clusters have a concordant cluster "
          f"in the other statistic (±100 kb)")
    # show by config
    for config in ["FH1+XY", "MH1+ZW"]:
        sub = yes_conc[yes_conc["config"] == config]
        print(f"    {config}: {len(sub)} concordant (coverage+het at same location)")
    # list the largest concordant ones
    big = yes_conc.nlargest(8, "primary_n_windows")[
        ["config", "primary_statistic", "chromosome",
         "cluster_start_bp", "cluster_end_bp",
         "primary_n_windows", "other_statistic_n_windows", "primary_direction"]
    ]
    if not big.empty:
        print(f"\n    Largest concordant clusters (primary_n_windows ≥ threshold):")
        print(f"    {'Config':8s}  {'Stat':8s}  {'Chr':6s}  "
              f"{'Start(Mb)':>9}  {'End(Mb)':>8}  "
              f"{'N_prim':>6}  {'N_other':>7}  {'Dir':>8}")
        print(f"    {'─'*8}  {'─'*8}  {'─'*6}  {'─'*9}  {'─'*8}  {'─'*6}  {'─'*7}  {'─'*8}")
        for _, r in big.iterrows():
            print(f"    {r['config']:8s}  {r['primary_statistic']:8s}  "
                  f"{r['chromosome']:6s}  "
                  f"{r['cluster_start_bp']/1e6:>9.3f}  "
                  f"{r['cluster_end_bp']/1e6:>8.3f}  "
                  f"{r['primary_n_windows']:>6d}  "
                  f"{r['other_statistic_n_windows']:>7d}  "
                  f"{r['primary_direction']:>8s}")

    # (d) cross-config concordance
    yes_cross = cross_df[cross_df["has_concordant_other_config"] == "yes"]
    print(f"\n(d) Cross-config concordance (FH1+XY AND MH1+ZW, same statistic, ±100 kb):")
    print(f"    {len(yes_cross)} of {len(cross_df)} clusters have a concordant "
          f"counterpart in the other configuration")
    same_sign   = yes_cross[yes_cross["direction_sign_comparison"] == "same_sign"]
    opp_sign    = yes_cross[yes_cross["direction_sign_comparison"] == "opposite_sign"]
    print(f"    Same raw sign: {len(same_sign)}   Opposite raw sign: {len(opp_sign)}")
    big_cross = yes_cross.nlargest(8, "primary_n_windows")[
        ["config", "statistic", "chromosome",
         "cluster_start_bp", "cluster_end_bp",
         "primary_n_windows", "other_config_n_windows",
         "primary_direction", "other_config_direction",
         "direction_sign_comparison"]
    ]
    if not big_cross.empty:
        print(f"\n    Largest cross-config concordant clusters:")
        print(f"    {'Config':8s}  {'Stat':8s}  {'Chr':6s}  "
              f"{'Start(Mb)':>9}  {'End(Mb)':>8}  "
              f"{'N_prim':>6}  {'N_other':>7}  "
              f"{'Dir_prim':>8}  {'Dir_oth':>8}  {'Sign':>9}")
        print(f"    {'─'*8}  {'─'*8}  {'─'*6}  {'─'*9}  {'─'*8}  "
              f"{'─'*6}  {'─'*7}  {'─'*8}  {'─'*8}  {'─'*9}")
        for _, r in big_cross.iterrows():
            print(f"    {r['config']:8s}  {r['statistic']:8s}  "
                  f"{r['chromosome']:6s}  "
                  f"{r['cluster_start_bp']/1e6:>9.3f}  "
                  f"{r['cluster_end_bp']/1e6:>8.3f}  "
                  f"{r['primary_n_windows']:>6d}  "
                  f"{r['other_config_n_windows']:>7d}  "
                  f"{r['primary_direction']:>8s}  "
                  f"{r['other_config_direction']:>8s}  "
                  f"{r['direction_sign_comparison']:>9s}")

    # (e) Most robust: concordant across BOTH statistics AND BOTH configs
    # A cluster is "doubly concordant" if it has concordant other-statistic AND
    # concordant other-config. Identify by merging conc and cross tables.
    cross_for_merge = cross_df[["config", "statistic", "chromosome",
                                "cluster_start_bp", "has_concordant_other_config",
                                "other_config_n_windows", "direction_sign_comparison"]
                               ].rename(columns={"statistic": "primary_statistic"})
    merged = conc_df.merge(
        cross_for_merge,
        on=["config", "primary_statistic", "chromosome", "cluster_start_bp"],
    )
    robust = merged[
        (merged["has_concordant_other_statistic"] == "yes") &
        (merged["has_concordant_other_config"]    == "yes")
    ].copy()

    print(f"\n(e) Most robust clusters: concordant across BOTH statistics AND "
          f"BOTH configurations:")
    if robust.empty:
        print("    None found at ±100 kb overlap threshold.")
    else:
        robust_sorted = robust.sort_values("primary_n_windows", ascending=False)
        seen = set()
        print(f"    {'Config':8s}  {'Stat':8s}  {'Chr':6s}  "
              f"{'Start(Mb)':>9}  {'End(Mb)':>8}  "
              f"{'N_win':>5}  {'Dir':>8}  {'Cross_sign':>10}")
        print(f"    {'─'*8}  {'─'*8}  {'─'*6}  {'─'*9}  {'─'*8}  "
              f"{'─'*5}  {'─'*8}  {'─'*10}")
        for _, r in robust_sorted.iterrows():
            key = (r["chromosome"], r["cluster_start_bp"])
            if key in seen:
                continue
            seen.add(key)
            print(f"    {r['config']:8s}  {r['primary_statistic']:8s}  "
                  f"{r['chromosome']:6s}  "
                  f"{r['cluster_start_bp']/1e6:>9.3f}  "
                  f"{r['cluster_end_bp']/1e6:>8.3f}  "
                  f"{r['primary_n_windows']:>5d}  "
                  f"{r['primary_direction']:>8s}  "
                  f"{r['direction_sign_comparison']:>10s}")

    print()


if __name__ == "__main__":
    print("Finding clusters …")
    main()
