#!/usr/bin/env bash
# Required environment variables:
#   READS_DIR  - directory containing raw FASTQ reads
#   BASE_DIR   - root of the analysis working directory
set -euo pipefail

cd ${READS_DIR}/snpanalysis_16samples/kmer_based_female

# =========================
# CONFIG
# =========================
K=31
CI=2
T=16
SUBSAMPLE_N=200000
WIN=25000
STEP=5000

SETDIR="$PWD/kmer_SDR/sets"
FADIR="$PWD/kmer_SDR/fa"
MAPDIR="$PWD/kmer_SDR/map"
WINDIR="$PWD/kmer_SDR/windows"

REF=~/project/gene_data/Phased_diploid_data/Nettle_female_H2_genome.fa
TAG=FH2

mkdir -p "$FADIR" "$MAPDIR" "$WINDIR"

echo "Working directory: $PWD"
echo "Reference: $REF"
echo "Tag: $TAG"

# =========================
# CHECK MSK EXISTS
# =========================
if [ ! -f "${SETDIR}/MSK.k${K}.ci${CI}.kmc_pre" ] || [ ! -f "${SETDIR}/MSK.k${K}.ci${CI}.kmc_suf" ]; then
  echo "Missing MSK database:"
  echo "  ${SETDIR}/MSK.k${K}.ci${CI}"
  echo
  echo "Copy it here first or point SETDIR to the folder containing it."
  exit 1
fi

# =========================
# DUMP / SUBSAMPLE IF NEEDED
# =========================
if [ ! -f "${FADIR}/MSK.k${K}.ci${CI}.txt" ]; then
  echo "Dumping MSK database..."
  kmc_dump "${SETDIR}/MSK.k${K}.ci${CI}" "${FADIR}/MSK.k${K}.ci${CI}.txt"
else
  echo "MSK dump exists, skipping"
fi

if [ ! -f "${FADIR}/MSK.k${K}.ci${CI}.fasta" ]; then
  echo "Converting MSK dump to FASTA..."
  awk '{print ">kmer_" NR "\n" $1}' "${FADIR}/MSK.k${K}.ci${CI}.txt" > "${FADIR}/MSK.k${K}.ci${CI}.fasta"
else
  echo "MSK FASTA exists, skipping"
fi

if [ ! -f "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta" ]; then
  echo "Subsampling ${SUBSAMPLE_N} MSKs..."
  seqtk sample -s100 "${FADIR}/MSK.k${K}.ci${CI}.fasta" ${SUBSAMPLE_N} > "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta"
else
  echo "MSK subsampled FASTA exists, skipping"
fi

echo "Subsample count:"
grep -c '^>' "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta"

# =========================
# BUILD REFERENCE INDEXES IF NEEDED
# =========================
if [ ! -f "${REF}.bwt" ]; then
  echo "Building bwa index..."
  bwa index "$REF"
else
  echo "bwa index exists, skipping"
fi

if [ ! -f "${REF}.fai" ]; then
  echo "Building samtools faidx..."
  samtools faidx "$REF"
else
  echo "faidx exists, skipping"
fi

# =========================
# MAP TO FH2
# =========================
if [ ! -f "${MAPDIR}/MSK_${TAG}.bam" ]; then
  echo "Running bwa mem..."
  bwa mem -t ${T} "$REF" "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta" \
    | samtools sort -@ ${T} -o "${MAPDIR}/MSK_${TAG}.bam"
  samtools index "${MAPDIR}/MSK_${TAG}.bam"
else
  echo "MSK_${TAG}.bam exists, skipping bwa mem"
fi

if [ ! -f "${MAPDIR}/MSK_${TAG}.mapq20.bam" ]; then
  echo "Filtering MAPQ>=20..."
  samtools view -b -q 20 "${MAPDIR}/MSK_${TAG}.bam" > "${MAPDIR}/MSK_${TAG}.mapq20.bam"
  samtools index "${MAPDIR}/MSK_${TAG}.mapq20.bam"
else
  echo "MSK_${TAG}.mapq20.bam exists, skipping MAPQ filter"
fi

if [ ! -f "${MAPDIR}/MSK_${TAG}.mapq20.bed" ]; then
  echo "Converting BAM to BED..."
  bedtools bamtobed -i "${MAPDIR}/MSK_${TAG}.mapq20.bam" > "${MAPDIR}/MSK_${TAG}.mapq20.bed"
else
  echo "MSK_${TAG}.mapq20.bed exists, skipping"
fi

echo "Mapping counts:"
echo -n "All mapped: "
samtools view -c "${MAPDIR}/MSK_${TAG}.bam"
echo -n "MAPQ>=20 mapped: "
samtools view -c "${MAPDIR}/MSK_${TAG}.mapq20.bam"

# =========================
# GENOME-WIDE WINDOWS
# =========================
if [ ! -f "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed" ]; then
  echo "Making genome windows..."
  bedtools makewindows -g "${REF}.fai" -w ${WIN} -s ${STEP} > "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed"
else
  echo "Genome windows exist, skipping"
fi

if [ ! -f "${WINDIR}/genome.MSK_density.${TAG}.bed" ]; then
  echo "Intersecting windows with mapped MSKs..."
  bedtools intersect \
    -a "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed" \
    -b "${MAPDIR}/MSK_${TAG}.mapq20.bed" \
    -c \
    > "${WINDIR}/genome.MSK_density.${TAG}.bed"
else
  echo "genome.MSK_density.${TAG}.bed exists, skipping"
fi

if [ ! -s "${WINDIR}/genome.MSK_density.${TAG}.bed" ]; then
  echo "Error: genome.MSK_density.${TAG}.bed is empty"
  exit 1
fi

if [ ! -f "${WINDIR}/genome.MSK_density.${TAG}.sorted.bed" ]; then
  echo "Sorting density table..."
  sort -k4,4nr "${WINDIR}/genome.MSK_density.${TAG}.bed" > "${WINDIR}/genome.MSK_density.${TAG}.sorted.bed"
else
  echo "Sorted density file exists, skipping"
fi

if [ ! -f "${WINDIR}/genome.MSK_density.${TAG}.top200.tsv" ]; then
  echo "Writing top200 table..."
  {
    echo -e "CHROM\tSTART\tEND\tCOUNT"
    head -n 200 "${WINDIR}/genome.MSK_density.${TAG}.sorted.bed"
  } > "${WINDIR}/genome.MSK_density.${TAG}.top200.tsv"
else
  echo "Top200 table exists, skipping"
fi

if [ ! -f "${WINDIR}/genome.MSK_density.${TAG}.nonzero.bed" ]; then
  echo "Extracting nonzero windows..."
  awk '$4>0{print $1"\t"$2"\t"$3"\t"$4}' "${WINDIR}/genome.MSK_density.${TAG}.bed" \
    | sort -k1,1 -k2,2n > "${WINDIR}/genome.MSK_density.${TAG}.nonzero.bed"
else
  echo "Nonzero windows file exists, skipping"
fi

if [ ! -f "${WINDIR}/kmer_MSK_candidates.${TAG}.bed" ]; then
  if [ -s "${WINDIR}/genome.MSK_density.${TAG}.nonzero.bed" ]; then
    echo "Merging adjacent nonzero windows..."
    bedtools merge -i "${WINDIR}/genome.MSK_density.${TAG}.nonzero.bed" -c 4 -o max \
      > "${WINDIR}/kmer_MSK_candidates.${TAG}.bed"
  else
    echo "Warning: no nonzero windows for ${TAG}"
    : > "${WINDIR}/kmer_MSK_candidates.${TAG}.bed"
  fi
else
  echo "Merged candidate BED exists, skipping"
fi

if [ ! -f "${WINDIR}/MSK_${TAG}.chrom_counts.tsv" ]; then
  echo "Writing chromosome counts..."
  cut -f1 "${MAPDIR}/MSK_${TAG}.mapq20.bed" | sort | uniq -c | sort -nr > "${WINDIR}/MSK_${TAG}.chrom_counts.tsv"
else
  echo "Chromosome counts file exists, skipping"
fi

echo
echo "Top windows:"
head "${WINDIR}/genome.MSK_density.${TAG}.top200.tsv"

echo
echo "Done."
echo "Key outputs:"
echo "  ${MAPDIR}/MSK_${TAG}.mapq20.bed"
echo "  ${WINDIR}/genome.MSK_density.${TAG}.bed"
echo "  ${WINDIR}/genome.MSK_density.${TAG}.top200.tsv"
echo "  ${WINDIR}/kmer_MSK_candidates.${TAG}.bed"
echo "  ${WINDIR}/MSK_${TAG}.chrom_counts.tsv"
