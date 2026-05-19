#!/usr/bin/env bash
set -euo pipefail

rm -rf wd
mkdir -p wd/peptide wd/bed

FEM=~/project/gene_data/Annotated_genomes/Annotated_female
MAL=~/project/gene_data/Annotated_genomes/Annotated_male

# -------------------------
# FH1
# -------------------------
cp "$FEM/braker3.Nettle_female_H1_v2_RNA_ProtsViridiplantaeOrthoDB.faa" \
   wd/peptide/FH1.fa

awk '$3=="transcript"' \
  "$FEM/braker3.Nettle_female_H1_v2_RNA_ProtsViridiplantaeOrthoDB.gtf" \
| awk 'BEGIN{OFS="\t"} $1 ~ /chr_0[1-9]$|chr_1[0-3]$/ {print $1,$4,$5,$9}' \
| sed 's/Urtica_dioica_female_//g' \
> wd/bed/FH1.bed

# -------------------------
# FH2
# -------------------------
cp "$FEM/braker3.Nettle_female_H2_v2_RNA_ProtsViridiplantaeOrthoDB.faa" \
   wd/peptide/FH2.fa

awk '$3=="transcript"' \
  "$FEM/braker3.Nettle_female_H2_v2_RNA_ProtsViridiplantaeOrthoDB.gtf" \
| awk 'BEGIN{OFS="\t"} $1 ~ /chr_0[1-9]$|chr_1[0-3]$/ {print $1,$4,$5,$9}' \
| sed 's/Urtica_dioica_female_//g' \
> wd/bed/FH2.bed

# -------------------------
# MH1
# -------------------------
cp "$MAL/braker3.Nettle_male_H1_v2_RNA_ProtsViridiplantaeOrthoDB.faa" \
   wd/peptide/MH1.fa

awk '$3=="transcript"' \
  "$MAL/braker3.Nettle_male_H1_v2_RNA_ProtsViridiplantaeOrthoDB.gtf" \
| awk 'BEGIN{OFS="\t"} $1 ~ /chr_0[1-9]$|chr_1[0-3]$/ {print $1,$4,$5,$9}' \
| sed 's/Urtica_dioica_male_H1_//g' \
> wd/bed/MH1.bed

# -------------------------
# MH2
# -------------------------
cp "$MAL/braker3.Nettle_male_H2_v2_RNA_ProtsViridiplantaeOrthoDB.faa" \
   wd/peptide/MH2.fa

awk '$3=="transcript"' \
  "$MAL/braker3.Nettle_male_H2_v2_RNA_ProtsViridiplantaeOrthoDB.gtf" \
| awk 'BEGIN{OFS="\t"} $1 ~ /chr_0[1-9]$|chr_1[0-3]$/ {print $1,$4,$5,$9}' \
| sed 's/Urtica_dioica_male_H2_//g' \
> wd/bed/MH2.bed

Rscript genespace.R
