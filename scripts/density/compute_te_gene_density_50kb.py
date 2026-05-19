#!/usr/bin/env python3
"""
compute_te_gene_density_50kb.py  (Task P)

Recompute per-window TE and gene density at 50 kb resolution
for chr07 and chr08 only, on all 4 references.

Adapts compute_te_gene_density.py with:
  - WINDOW_SIZE = 50,000 bp
  - Restricted to chr07 and chr08
  - Output to summaries/te_gene_density/per_window_50kb/

Same exclusion rules as the 100kb script:
  - EDTA sub-elements (long_terminal_repeat, target_site_duplication) excluded
  - MH1 TE annotation skipped (contig-naming issue unchanged)
"""

import gc
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from normalise_chrom_names import normalise_chrom, is_placed

WINDOW_SIZE = 50_000   # 50 kb
TARGET_CHROMS = {"chr07", "chr08"}

DATA = Path(__file__).parent.parent

GENE_GTFS = {
    "FH1": DATA / "external_annotations/hirabayashi_2025/gene_annotations"
           / "braker3.Nettle_female_H1_v2_RNA_ProtsViridiplantaeOrthoDB.gtf",
    "FH2": DATA / "external_annotations/hirabayashi_2025/gene_annotations"
           / "braker3.Nettle_female_H2_v2_RNA_ProtsViridiplantaeOrthoDB.gtf",
    "MH1": DATA / "external_annotations/hirabayashi_2025/gene_annotations"
           / "braker3.Nettle_male_H1_v2_RNA_ProtsViridiplantaeOrthoDB.gtf",
    "MH2": DATA / "external_annotations/hirabayashi_2025/gene_annotations"
           / "braker3.Nettle_male_H2_v2_RNA_ProtsViridiplantaeOrthoDB.gtf",
}

TE_GFF3S = {
    "FH1": DATA / "external_annotations/hirabayashi_2025/te_annotations"
           / "Nettle_female_H1.chr.fa.mod.EDTA.TEanno.gff3",
    "FH2": DATA / "external_annotations/hirabayashi_2025/te_annotations"
           / "Nettle_female_H2.chr.fa.mod.EDTA.TEanno.gff3",
    "MH2": DATA / "external_annotations/hirabayashi_2025/te_annotations"
           / "Nettle_male_H2_Round_3_genome_reoriented_no_contamination_for_EDTA.fa.mod.EDTA.TEanno.gff3",
}

CHR_LENGTHS = {
    "FH1": DATA / "chr_sizes" / "FH1_chr_lengths.tsv",
    "FH2": DATA / "chr_sizes" / "FH2_chr_lengths.tsv",
    "MH1": DATA / "chr_sizes" / "MH1_chr_lengths.tsv",
    "MH2": DATA / "chr_sizes" / "MH2_chr_lengths.tsv",
}

TE_SUBFEATURES = {"long_terminal_repeat", "target_site_duplication"}

OUT_DIR = DATA / "summaries" / "te_gene_density" / "per_window_50kb"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def load_chr_lengths(haplotype: str) -> pd.DataFrame:
    df = pd.read_csv(CHR_LENGTHS[haplotype], sep="\t")
    df = df[df["CHROM"].apply(is_placed)].copy()
    df["chrom"] = df["CHROM"].apply(normalise_chrom)
    df = df[df["chrom"].isin(TARGET_CHROMS)]
    return df[["chrom", "length_bp", "length_Mb"]].reset_index(drop=True)


def te_seqid_to_chrom(seqid: str, haplotype: str) -> str:
    if haplotype in ("FH1", "FH2"):
        return normalise_chrom("Urtica_dioica_female_chr_" + seqid)
    return normalise_chrom(seqid)


def load_gene_gtf(haplotype: str, valid_chroms: set) -> pd.DataFrame:
    t0 = time.time()
    rows = []
    with open(GENE_GTFS[haplotype]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            chrom = normalise_chrom(parts[0])
            if chrom not in valid_chroms:
                continue
            rows.append((chrom, int(parts[3]), int(parts[4])))
    df = pd.DataFrame(rows, columns=["chrom", "start", "end"])
    print(f"    Gene GTF: {len(df):,} genes in target chroms ({time.time()-t0:.1f}s)",
          flush=True)
    return df


def load_te_gff3(haplotype: str, valid_chroms: set) -> pd.DataFrame:
    t0 = time.time()
    rows = []
    with open(TE_GFF3S[haplotype]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            feature = parts[2]
            if feature in TE_SUBFEATURES:
                continue
            seqid = parts[0]
            chrom = te_seqid_to_chrom(seqid, haplotype)
            if chrom not in valid_chroms:
                continue
            rows.append((chrom, int(parts[3]), int(parts[4])))
    df = pd.DataFrame(rows, columns=["chrom", "start", "end"])
    print(f"    TE GFF3:  {len(df):,} features in target chroms ({time.time()-t0:.1f}s)",
          flush=True)
    return df


def _coverage_array(starts: np.ndarray, ends: np.ndarray, chr_len: int) -> np.ndarray:
    if len(starts) == 0:
        return np.zeros(chr_len, dtype=np.bool_)
    s0 = np.clip(starts.astype(np.int64) - 1, 0, chr_len)
    e0 = np.clip(ends.astype(np.int64),       0, chr_len)
    valid = s0 < e0
    s0, e0 = s0[valid], e0[valid]
    all_pos   = np.concatenate([s0, e0])
    all_delta = np.concatenate([np.ones(len(s0), dtype=np.float32),
                                -np.ones(len(e0), dtype=np.float32)])
    diff = np.bincount(all_pos, weights=all_delta, minlength=chr_len + 1)
    return np.cumsum(diff[:chr_len]) > 0


def compute_window_density(features: pd.DataFrame,
                           chr_lengths: pd.DataFrame) -> pd.DataFrame:
    records = []
    for _, row in chr_lengths.iterrows():
        chrom   = row["chrom"]
        chr_len = int(row["length_bp"])
        n_win   = (chr_len + WINDOW_SIZE - 1) // WINDOW_SIZE

        feat   = features[features["chrom"] == chrom]
        starts = feat["start"].values.astype(np.int64)
        ends   = feat["end"].values.astype(np.int64)

        win_idx = np.clip((starts - 1) // WINDOW_SIZE, 0, n_win - 1)
        counts  = np.bincount(win_idx, minlength=n_win).astype(np.int32)

        cov = _coverage_array(starts, ends, chr_len)
        padded_len = n_win * WINDOW_SIZE
        cov_pad = np.zeros(padded_len, dtype=np.bool_)
        cov_pad[:chr_len] = cov
        bp_cov = cov_pad.reshape(n_win, WINDOW_SIZE).sum(axis=1).astype(np.int32)
        del cov, cov_pad

        win_starts = np.arange(n_win, dtype=np.int64) * WINDOW_SIZE + 1
        win_ends   = np.minimum(win_starts + WINDOW_SIZE - 1, chr_len)
        win_bp     = (win_ends - win_starts + 1).astype(np.float64)
        density    = counts / (win_bp / 1e6)
        bp_frac    = bp_cov.astype(np.float64) / win_bp

        for w in range(n_win):
            records.append({
                "chrom":                chrom,
                "window_start":         int(win_starts[w]),
                "window_end":           int(win_ends[w]),
                "count":                int(counts[w]),
                "bp_covered":           int(bp_cov[w]),
                "density":              float(density[w]),
                "bp_coverage_fraction": float(bp_frac[w]),
            })
    return pd.DataFrame(records)


def main() -> None:
    for haplotype in ["FH1", "FH2", "MH1", "MH2"]:
        print(f"\n{'='*50}", flush=True)
        print(f"  {haplotype} (chr07 + chr08, 50 kb windows)", flush=True)
        t_hap = time.time()

        chr_lengths  = load_chr_lengths(haplotype)
        valid_chroms = set(chr_lengths["chrom"])
        print(f"  Target: {sorted(valid_chroms)}", flush=True)

        # Gene density
        print(f"\n  [Gene — {haplotype}]", flush=True)
        genes  = load_gene_gtf(haplotype, valid_chroms)
        win_df = compute_window_density(genes, chr_lengths)
        out = OUT_DIR / f"gene_density_{haplotype}.tsv"
        win_df.to_csv(out, sep="\t", index=False)
        print(f"  Wrote: {out.name}", flush=True)
        del genes, win_df
        gc.collect()

        # TE density
        if haplotype not in TE_GFF3S:
            print(f"\n  [TE — {haplotype}] SKIPPED (no chromosome-level GFF3)", flush=True)
        else:
            print(f"\n  [TE — {haplotype}]", flush=True)
            tes    = load_te_gff3(haplotype, valid_chroms)
            win_df = compute_window_density(tes, chr_lengths)
            out = OUT_DIR / f"te_density_{haplotype}.tsv"
            win_df.to_csv(out, sep="\t", index=False)
            print(f"  Wrote: {out.name}", flush=True)
            del tes, win_df
            gc.collect()

        print(f"  [{haplotype} done in {time.time()-t_hap:.1f}s]", flush=True)

    print("\nDone — outputs in:", OUT_DIR)


if __name__ == "__main__":
    main()
