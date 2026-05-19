#!/usr/bin/env python3
"""
Chr08 vs chr11 peak localisation diagnostic.

For each of the 8 k-mer runs (FSK/MSK × FH1/FH2/MH1/MH2), extracts the
top 10 windows by count on chromosome 8 and chromosome 11 separately.
Reports position as local chromosome Mb (midpoint of window).

This allows assessment of whether the chr08 FSK and chr11 MSK signals
are tight localised peaks or diffuse across the chromosome.

Output: summaries/peak_localisation_chr08_chr11.tsv
"""

import pandas as pd
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent.parent
KMERDIR = BASE / "kmer_pipeline" / "windows"
OUTDIR  = BASE / "summaries"

kmer_runs = [
    ("FSK_FH1", "FH1", "FSK", "genome.FSK_density.FH1.bed"),
    ("FSK_FH2", "FH2", "FSK", "genome.FSK_density.FH2.bed"),
    ("FSK_MH1", "MH1", "FSK", "genome.FSK_density.MH1.bed"),
    ("FSK_MH2", "MH2", "FSK", "genome.FSK_density.MH2.bed"),
    ("MSK_FH1", "FH1", "MSK", "genome.MSK_density.FH1.bed"),
    ("MSK_FH2", "FH2", "MSK", "genome.MSK_density.FH2.bed"),
    ("MSK_MH1", "MH1", "MSK", "genome.MSK_density.MH1.bed"),
    ("MSK_MH2", "MH2", "MSK", "genome.MSK_density.MH2.bed"),
]

# Full chromosome name patterns per reference
chr_patterns = {
    "FH1": {"chr08": "Urtica_dioica_female_chr_08",    "chr11": "Urtica_dioica_female_chr_11"},
    "FH2": {"chr08": "Urtica_dioica_female_chr_08",    "chr11": "Urtica_dioica_female_chr_11"},
    "MH1": {"chr08": "Urtica_dioica_male_H1_chr_08",   "chr11": "Urtica_dioica_male_H1_chr_11"},
    "MH2": {"chr08": "Urtica_dioica_male_H2_chr_08",   "chr11": "Urtica_dioica_male_H2_chr_11"},
}

rows = []
for run_id, ref, sex_spec, fname in kmer_runs:
    bed = pd.read_csv(KMERDIR / fname, sep="\t", header=None,
                      names=["chrom","start","end","count"])
    for short, full in chr_patterns[ref].items():
        sub = bed[bed["chrom"] == full].copy()
        top = sub.sort_values("count", ascending=False).head(10).reset_index(drop=True)
        top["rank"]        = top.index + 1
        top["midpoint_Mb"] = ((top["start"] + top["end"]) / 2 / 1e6).round(3)
        for _, r in top.iterrows():
            rows.append(dict(
                run_id=run_id,
                sex_specificity=sex_spec,
                reference=ref,
                chrom=short,
                rank=int(r["rank"]),
                start=int(r["start"]),
                end=int(r["end"]),
                midpoint_Mb=r["midpoint_Mb"],
                count=int(r["count"]),
            ))

out = pd.DataFrame(rows)
outpath = OUTDIR / "peak_localisation_chr08_chr11.tsv"
out.to_csv(outpath, sep="\t", index=False)
print(f"Saved: {outpath}  ({len(out):,} rows)\n")

pd.set_option("display.width", 160)
for chrom_short in ["chr08", "chr11"]:
    sub = out[out["chrom"] == chrom_short]
    print(f"{'='*65}")
    print(f"  {chrom_short.upper()} — top 10 windows per run")
    print(f"{'='*65}")
    print(sub[["run_id","sex_specificity","rank",
               "midpoint_Mb","count"]].to_string(index=False))
    print()
