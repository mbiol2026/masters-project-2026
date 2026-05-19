#!/usr/bin/env python3
"""
Build k-mer pipeline run summary table.

Counts total k-mer hits and nonzero windows from density BED files.
Library sizes are read from the local library text dump files.

Subsampling note (from run_FSK_map_all.sh / run_MSK_genomewide_one_ref.sh):
  seqtk sample -s100 <library.fasta> 200000
  Both FSK (111,899 k-mers) and MSK (16,009 k-mers) are smaller than the
  200,000 subsample target, so the full library was mapped in both cases
  (subsample_fraction = 1.000 for all runs).

Output: summaries/kmer_pipeline_run_summary.tsv
"""

import pandas as pd
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent.parent
KMERDIR  = BASE / "kmer_pipeline" / "windows"
LIBDIR   = BASE / "kmer_pipeline" / "library"
OUTDIR   = BASE / "summaries"

SUBSAMPLE_TARGET = 200_000

# Library sizes from local text dump files (one k-mer per line)
lib_sizes = {
    "FSK": sum(1 for _ in open(LIBDIR / "FSK.k31.ci2.txt")),
    "MSK": sum(1 for _ in open(LIBDIR / "MSK.k31.ci2.txt")),
}
print(f"Library sizes — FSK: {lib_sizes['FSK']:,}  MSK: {lib_sizes['MSK']:,}")

runs = [
    ("FH1", "FSK", "genome.FSK_density.FH1.bed"),
    ("FH2", "FSK", "genome.FSK_density.FH2.bed"),
    ("MH1", "FSK", "genome.FSK_density.MH1.bed"),
    ("MH2", "FSK", "genome.FSK_density.MH2.bed"),
    ("FH1", "MSK", "genome.MSK_density.FH1.bed"),
    ("FH2", "MSK", "genome.MSK_density.FH2.bed"),
    ("MH1", "MSK", "genome.MSK_density.MH1.bed"),
    ("MH2", "MSK", "genome.MSK_density.MH2.bed"),
]

rows = []
for ref, sex_spec, fname in runs:
    df = pd.read_csv(KMERDIR / fname, sep="\t", header=None,
                     names=["chrom","start","end","count"])
    lib_size   = lib_sizes[sex_spec]
    actual_n   = lib_size          # seqtk capped at library size
    frac       = round(actual_n / lib_size, 3)   # always 1.000
    rows.append(dict(
        reference=ref,
        sex_specificity=sex_spec,
        total_kmer_hits=int(df["count"].sum()),
        n_nonzero_windows=int((df["count"] > 0).sum()),
        total_unique_kmers_in_library=lib_size,
        subsample_n_actual=actual_n,
        subsample_fraction=frac,
    ))

out = pd.DataFrame(rows)
outpath = OUTDIR / "kmer_pipeline_run_summary.tsv"
out.to_csv(outpath, sep="\t", index=False)
print(f"Saved: {outpath}  ({len(out)} rows)")

pd.set_option("display.width", 160)
print("\n", out.to_string(index=False))
