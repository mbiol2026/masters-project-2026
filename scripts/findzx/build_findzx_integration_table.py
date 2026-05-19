#!/usr/bin/env python3
"""
build_findzx_integration_table.py

Combines findZX FH1+XY and MH1+ZW run results into a single
dissertation-ready per-chromosome integration table.

Outputs:
  summaries/findzx_integration_table.tsv
  summaries/findzx_integration_table.md
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from normalise_chrom_names import normalise_chrom, is_placed

DATA    = Path(__file__).parent.parent
XY_DIR  = DATA / "findzx_results/XY_FH1/tables"
ZW_DIR  = DATA / "findzx_results/MH1_ZW/tables"
OUT_TSV = DATA / "summaries/findzx_integration_table.tsv"
OUT_MD  = DATA / "summaries/findzx_integration_table.md"

# Chromosome lengths — use MH1 as canonical
CHR_LENGTHS_MH1 = DATA / "chr_sizes/MH1_chr_lengths.tsv"

# Chr08 FSK peak intervals on MH1 (Mb)
CHR08_FSK_PEAK1 = (12.0, 14.0)
CHR08_FSK_PEAK2 = (25.0, 27.0)

# Interpretive notes per chromosome (based on all evidence)
NOTES = {
    "chr01": "chr01 outlier clusters gene-poor, TE-rich (heterochromatic mapping artefact)",
    "chr02": "no notable signal in any method",
    "chr03": "no notable signal",
    "chr04": "no notable signal",
    "chr05": "male-biased coverage in ZW (ratio_neg dominant); no sex-association support",
    "chr06": "no notable signal",
    "chr07": "XY: dominant outlier (het.chromatin artefact); ZW: 123 female-biased outliers "
             "in 4.7-9.1 Mb (overlaps known heterochromatic region)",
    "chr08": "primary SDR candidate; ZW outliers spatially concordant with FSK peaks "
             "(12-14 Mb and 25-27 Mb); XY run did not corroborate chr08",
    "chr09": "scattered signal; not supported by k-mer/SNP permutation tests",
    "chr10": "male-biased ZW coverage (87% negative diff); likely non-sex-linked "
             "structural variation",
    "chr11": "secondary k-mer candidate (MSK rank 1); no ZW/XY findZX support",
    "chr12": "no notable signal",
    "chr13": "no notable signal",
}


def load_outliers(tables_dir: Path, cov_file: str, het_file: str, all_file: str):
    """Load outlier counts and median diff from a findZX run."""
    cov = pd.read_csv(tables_dir / cov_file, sep="\t")
    het = pd.read_csv(tables_dir / het_file, sep="\t")
    all_win = pd.read_csv(tables_dir / all_file, sep="\t")

    cov_g = cov.groupby("chr").agg(
        cov_outliers=("diff", "count"),
        cov_pos=("diff", lambda x: (x > 0).sum()),
        cov_neg=("diff", lambda x: (x < 0).sum()),
    ).reset_index()
    het_g = het.groupby("chr").size().reset_index(name="het_outliers")
    med   = all_win.groupby("chr")["diff"].median().reset_index(name="median_diff_all")
    tot   = all_win.groupby("chr").size().reset_index(name="n_windows")

    df = (cov_g
          .merge(het_g, on="chr", how="outer")
          .merge(med, on="chr", how="left")
          .merge(tot, on="chr", how="left")
          .fillna(0))
    df["chrom"] = df["chr"].apply(normalise_chrom)
    df = df[df["chr"].apply(is_placed)].reset_index(drop=True)
    return df


def concordant_with_chr08_fsk(cov_outlier_df: pd.DataFrame) -> bool:
    """True if any coverage outliers on chr08 fall in FSK peak intervals."""
    c8 = cov_outlier_df[cov_outlier_df["chr"].str.contains("chr_08")]
    if c8.empty:
        return False
    starts_mb = c8["start"] / 1e6
    p1 = ((starts_mb >= CHR08_FSK_PEAK1[0]) & (starts_mb <= CHR08_FSK_PEAK1[1])).any()
    p2 = ((starts_mb >= CHR08_FSK_PEAK2[0]) & (starts_mb <= CHR08_FSK_PEAK2[1])).any()
    return bool(p1 or p2)


def main() -> None:
    # Chromosome lengths
    cl = pd.read_csv(CHR_LENGTHS_MH1, sep="\t")
    cl = cl[cl["CHROM"].apply(is_placed)].copy()
    cl["chrom"] = cl["CHROM"].apply(normalise_chrom)
    cl = cl[["chrom", "length_Mb"]].rename(columns={"length_Mb": "chr_length_mb"})

    # XY FH1 run
    xy = load_outliers(XY_DIR,
                       "diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out",
                       "diffHeterozygosity.50000bp.outlier.out",
                       "diffGenomeCoverage.mismatch.0.0.50000bp.out")
    xy = xy.rename(columns={
        "cov_outliers": "xy_cov_outliers",
        "cov_pos": "xy_cov_pos",
        "cov_neg": "xy_cov_neg",
        "het_outliers": "xy_het_outliers",
        "median_diff_all": "xy_median_diff",
        "n_windows": "xy_n_windows",
    })

    # ZW MH1 run — also load raw coverage outlier rows for concordance check
    zw = load_outliers(ZW_DIR,
                       "diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out",
                       "diffHeterozygosity.50000bp.outlier.out",
                       "diffGenomeCoverage.mismatch.0.0.50000bp.out")
    zw = zw.rename(columns={
        "cov_outliers": "zw_cov_outliers",
        "cov_pos": "zw_cov_pos",
        "cov_neg": "zw_cov_neg",
        "het_outliers": "zw_het_outliers",
        "median_diff_all": "zw_median_diff",
        "n_windows": "zw_n_windows",
    })

    zw_raw = pd.read_csv(
        ZW_DIR / "diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out", sep="\t"
    )

    # Concordance flag per chromosome
    concordance = {}
    for chrom in cl["chrom"]:
        long_name = f"Urtica_dioica_male_H1_{chrom.replace('chr', 'chr_')}"
        c8_sub = zw_raw[zw_raw["chr"] == long_name]
        concordance[chrom] = concordant_with_chr08_fsk(c8_sub) if chrom == "chr08" else False

    # Merge everything
    df = (cl
          .merge(xy[["chrom", "xy_cov_outliers", "xy_cov_pos", "xy_cov_neg",
                      "xy_het_outliers", "xy_median_diff"]], on="chrom", how="left")
          .merge(zw[["chrom", "zw_cov_outliers", "zw_cov_pos", "zw_cov_neg",
                      "zw_het_outliers", "zw_median_diff", "zw_n_windows"]], on="chrom", how="left")
          .fillna(0))

    df["zw_cov_per_mb"] = (df["zw_cov_outliers"] / df["chr_length_mb"]).round(2)
    df["zw_concordant_with_fsk"] = df["chrom"].map(concordance).fillna(False)
    df["notes"] = df["chrom"].map(NOTES).fillna("")
    df = df.sort_values("chrom").reset_index(drop=True)

    col_order = [
        "chrom", "chr_length_mb",
        "xy_cov_outliers", "xy_het_outliers", "xy_median_diff",
        "zw_cov_outliers", "zw_cov_pos", "zw_cov_neg",
        "zw_het_outliers", "zw_cov_per_mb", "zw_median_diff",
        "zw_concordant_with_fsk", "notes",
    ]
    df = df[col_order]
    df.to_csv(OUT_TSV, sep="\t", index=False, float_format="%.4g")
    print(f"Wrote TSV: {OUT_TSV}")

    # Markdown table
    md_lines = [
        "# findZX Integration Table",
        "",
        "**Run 1 (FH1+XY):** males heterogametic, FH1 reference, 9M/7F.",
        "**Run 2 (MH1+ZW):** females heterogametic, MH1 reference, 9M/7F.",
        "Coverage outliers from `diffGenomeCoverage.mismatch.0.0.50000bp.outlier.out`.",
        "ZW positive diff = female > male coverage.",
        "",
        "| Chrom | Len (Mb) | XY cov | XY het | XY med_diff"
        " | ZW cov | ZW pos | ZW neg | ZW het | ZW /Mb | ZW med_diff"
        " | FSK concordant | Notes |",
        "|-------|----------|--------|--------|------------|"
        "--------|--------|--------|--------|--------|------------|"
        "----------------|-------|",
    ]
    for _, r in df.iterrows():
        md_lines.append(
            f"| {r.chrom} | {r.chr_length_mb:.1f} | {int(r.xy_cov_outliers)}"
            f" | {int(r.xy_het_outliers)} | {r.xy_median_diff:.4f}"
            f" | {int(r.zw_cov_outliers)} | {int(r.zw_cov_pos)} | {int(r.zw_cov_neg)}"
            f" | {int(r.zw_het_outliers)} | {r.zw_cov_per_mb:.2f} | {r.zw_median_diff:.4f}"
            f" | {'Yes' if r.zw_concordant_with_fsk else 'No'} | {r.notes} |"
        )
    OUT_MD.write_text("\n".join(md_lines) + "\n")
    print(f"Wrote MD:  {OUT_MD}")
    print("\nIntegration table preview:")
    print(df[["chrom", "xy_cov_outliers", "zw_cov_outliers", "zw_cov_pos",
              "zw_cov_neg", "zw_median_diff", "zw_concordant_with_fsk"]].to_string(index=False))


if __name__ == "__main__":
    main()
