#!/usr/bin/env python3

"""
Classify sex-specific SNPs from a merged tetraploid multi-sample VCF genotype table.

This version counts ALT as present ONLY if the genotype is exactly:
- 0/0/1/1
or phased equivalent:
- 0|0|1|1

All other genotypes are treated as ALT-absent, including:
- 0/0/0/0
- 0/0/0/1
- 0/1/1/1
- 1/1/1/1

Expected inputs:
1. vcf_samples.txt
2. males.txt
3. females.txt
4. merged.genotypes.tsv

Output:
- sex_specific_sites.tsv
"""

import re
import sys
import pandas as pd

VCF_SAMPLES_FILE = "vcf_samples.txt"
GENOTYPE_TSV = "merged.genotypes.tsv"
MALE_LIST = "males.txt"
FEMALE_LIST = "females.txt"
OUTPUT_TSV = "sex_specific_sites.tsv"

# ---- Thresholds you can adjust ----
MIN_CALLED_MALES = 7
MIN_CALLED_FEMALES = 5
MIN_ALT_MALES = 7
MIN_ALT_FEMALES = 5
MAX_ALT_IN_OPPOSITE_SEX = 1
# -----------------------------------

def read_list(path: str):
    with open(path) as f:
        return [x.strip() for x in f if x.strip()]

def gt_called(gt: str) -> bool:
    if gt is None:
        return False
    gt = gt.strip()
    return gt not in {
        ".", "./.", ".|.",
        "./././.", ".|.|.|.",
        "././././.", ".|.|.|.|."
    }

def gt_is_0011_only(gt: str) -> bool:
    """
    Returns True only for fully called tetraploid genotypes with exactly
    2 REF alleles and 2 ALT alleles:
      0/0/1/1 -> True
      0|0|1|1 -> True

    Returns False for:
      0/0/0/0
      0/0/0/1
      0/1/1/1
      1/1/1/1
      partially missing / non-tetraploid genotypes
    """
    if not gt_called(gt):
        return False

    alleles = [a for a in re.split(r"[\/|]", gt.strip()) if a not in {"", "."}]
    if len(alleles) != 4:
        return False

    ref_count = sum(1 for a in alleles if a == "0")
    alt_count = sum(1 for a in alleles if a != "0")

    return ref_count == 2 and alt_count == 2

def main():
    vcf_samples = read_list(VCF_SAMPLES_FILE)
    male_samples = set(read_list(MALE_LIST))
    female_samples = set(read_list(FEMALE_LIST))

    if len(vcf_samples) == 0:
        sys.exit("ERROR: vcf_samples.txt is empty")

    if len(male_samples) == 0 or len(female_samples) == 0:
        sys.exit("ERROR: males.txt or females.txt is empty")

    overlap = male_samples & female_samples
    if overlap:
        sys.exit(f"ERROR: overlapping samples in males/females lists: {sorted(overlap)}")

    missing_from_vcf = [s for s in list(male_samples | female_samples) if s not in vcf_samples]
    if missing_from_vcf:
        sys.exit(f"ERROR: these samples are in males/females lists but not in vcf_samples.txt: {missing_from_vcf}")

    sample_idx = {i: s for i, s in enumerate(vcf_samples)}

    rows = []
    total_sites = 0
    male_specific_count = 0
    female_specific_count = 0

    with open(GENOTYPE_TSV) as f:
        for line in f:
            total_sites += 1
            parts = line.rstrip("\n").split("\t")

            if len(parts) < 3:
                continue

            chrom = parts[0]
            try:
                pos = int(parts[1])
            except ValueError:
                continue

            gts = parts[2:]

            if len(gts) != len(vcf_samples):
                sys.exit(
                    f"ERROR at {chrom}:{pos} - number of genotype columns ({len(gts)}) "
                    f"does not match number of samples in vcf_samples.txt ({len(vcf_samples)})"
                )

            male_called = 0
            female_called = 0
            male_alt = 0
            female_alt = 0

            for i, gt in enumerate(gts):
                sample = sample_idx[i]
                called = gt_called(gt)
                alt = gt_is_0011_only(gt)

                if sample in male_samples:
                    if called:
                        male_called += 1
                    if alt:
                        male_alt += 1

                elif sample in female_samples:
                    if called:
                        female_called += 1
                    if alt:
                        female_alt += 1

            sex_class = None

            if (
                male_called >= MIN_CALLED_MALES and
                female_called >= MIN_CALLED_FEMALES and
                male_alt >= MIN_ALT_MALES and
                female_alt <= MAX_ALT_IN_OPPOSITE_SEX
            ):
                sex_class = "male_specific"
                male_specific_count += 1

            elif (
                male_called >= MIN_CALLED_MALES and
                female_called >= MIN_CALLED_FEMALES and
                female_alt >= MIN_ALT_FEMALES and
                male_alt <= MAX_ALT_IN_OPPOSITE_SEX
            ):
                sex_class = "female_specific"
                female_specific_count += 1

            if sex_class is not None:
                rows.append([
                    chrom, pos, sex_class,
                    male_called, female_called,
                    male_alt, female_alt
                ])

    df = pd.DataFrame(rows, columns=[
        "CHROM", "POS", "CLASS",
        "male_called", "female_called",
        "male_alt", "female_alt"
    ])

    df.to_csv(OUTPUT_TSV, sep="\t", index=False)

    print("Finished.")
    print("Mode: 0/0/1/1 only")
    print(f"Total sites scanned: {total_sites}")
    print(f"Male-specific sites: {male_specific_count}")
    print(f"Female-specific sites: {female_specific_count}")
    print(f"Output written to: {OUTPUT_TSV}")

    if not df.empty:
        print("\nCounts by class:")
        print(df["CLASS"].value_counts())
    else:
        print("\nNo sex-specific sites found with current thresholds.")

if __name__ == "__main__":
    main()
