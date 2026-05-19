#!/usr/bin/env bash
# Required environment variables:
#   READS_DIR  - directory containing raw FASTQ reads
#   BASE_DIR   - root of the analysis working directory
set -euo pipefail

cd ${READS_DIR}/snpanalysis_16samples/kmer_based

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

REF_MH1=~/project/gene_data/Phased_diploid_data/Nettle_male_H1_genome.fa
REF_MH2=~/project/gene_data/Phased_diploid_data/Nettle_male_H2_genome.fa

mkdir -p "$FADIR" "$MAPDIR" "$WINDIR"

# =========================
# CHECK MSK EXISTS
# =========================
if [ ! -f "${SETDIR}/MSK.k${K}.ci${CI}.kmc_pre" ] || [ ! -f "${SETDIR}/MSK.k${K}.ci${CI}.kmc_suf" ]; then
  echo "Missing MSK database:"
  echo "  ${SETDIR}/MSK.k${K}.ci${CI}"
  exit 1
fi

# =========================
# DUMP / SUBSAMPLE IF NEEDED
# =========================
if [ ! -f "${FADIR}/MSK.k${K}.ci${CI}.txt" ]; then
  echo "Dumping MSK database..."
  kmc_dump "${SETDIR}/MSK.k${K}.ci${CI}" "${FADIR}/MSK.k${K}.ci${CI}.txt"
fi

if [ ! -f "${FADIR}/MSK.k${K}.ci${CI}.fasta" ]; then
  echo "Converting dumped MSKs to FASTA..."
  awk '{print ">kmer_" NR "\n" $1}' "${FADIR}/MSK.k${K}.ci${CI}.txt" > "${FADIR}/MSK.k${K}.ci${CI}.fasta"
fi

if [ ! -f "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta" ]; then
  echo "Subsampling ${SUBSAMPLE_N} MSKs..."
  seqtk sample -s100 "${FADIR}/MSK.k${K}.ci${CI}.fasta" ${SUBSAMPLE_N} > "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta"
fi

echo "Subsample count:"
grep -c '^>' "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta"

run_map () {
  local REF="$1"
  local TAG="$2"

  echo "==== Mapping MSK to ${TAG} ===="
  echo "Reference: $REF"

  # build indexes only if missing
  if [ ! -f "${REF}.bwt" ]; then
    echo "Building bwa index for ${TAG}..."
    bwa index "$REF"
  else
    echo "bwa index exists for ${TAG}, skipping"
  fi

  if [ ! -f "${REF}.fai" ]; then
    echo "Building faidx for ${TAG}..."
    samtools faidx "$REF"
  else
    echo "faidx exists for ${TAG}, skipping"
  fi

  echo "Running bwa mem for ${TAG}..."
  bwa mem -t ${T} "$REF" "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta" \
    | samtools sort -@ ${T} -o "${MAPDIR}/MSK_${TAG}.bam"
  samtools index "${MAPDIR}/MSK_${TAG}.bam"

  samtools view -b -q 20 "${MAPDIR}/MSK_${TAG}.bam" > "${MAPDIR}/MSK_${TAG}.mapq20.bam"
  samtools index "${MAPDIR}/MSK_${TAG}.mapq20.bam"

  bedtools bamtobed -i "${MAPDIR}/MSK_${TAG}.mapq20.bam" > "${MAPDIR}/MSK_${TAG}.mapq20.bed"

  echo "Mapping counts for ${TAG}:"
  echo -n "All mapped: "
  samtools view -c "${MAPDIR}/MSK_${TAG}.bam"
  echo -n "MAPQ>=20 mapped: "
  samtools view -c "${MAPDIR}/MSK_${TAG}.mapq20.bam"

  echo "Making genome-wide windows for ${TAG}..."
  bedtools makewindows -g "${REF}.fai" -w ${WIN} -s ${STEP} > "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed"

  echo "Intersecting windows for ${TAG}..."
  bedtools intersect \
    -a "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed" \
    -b "${MAPDIR}/MSK_${TAG}.mapq20.bed" \
    -c \
    > "${WINDIR}/genome.MSK_density.${TAG}.bed"

  if [ ! -s "${WINDIR}/genome.MSK_density.${TAG}.bed" ]; then
    echo "Error: genome.MSK_density.${TAG}.bed is empty"
    exit 1
  fi

  echo "Sorting density table for ${TAG}..."
  sort -k4,4nr "${WINDIR}/genome.MSK_density.${TAG}.bed" > "${WINDIR}/genome.MSK_density.${TAG}.sorted.bed"

  {
    echo -e "CHROM\tSTART\tEND\tCOUNT"
    head -n 200 "${WINDIR}/genome.MSK_density.${TAG}.sorted.bed"
  } > "${WINDIR}/genome.MSK_density.${TAG}.top200.tsv"

  awk '$4>0{print $1"\t"$2"\t"$3"\t"$4}' "${WINDIR}/genome.MSK_density.${TAG}.bed" \
    | sort -k1,1 -k2,2n > "${WINDIR}/genome.MSK_density.${TAG}.nonzero.bed"

  if [ -s "${WINDIR}/genome.MSK_density.${TAG}.nonzero.bed" ]; then
    bedtools merge -i "${WINDIR}/genome.MSK_density.${TAG}.nonzero.bed" -c 4 -o max \
      > "${WINDIR}/kmer_MSK_candidates.${TAG}.bed"
  else
    echo "Warning: no nonzero windows for ${TAG}"
    : > "${WINDIR}/kmer_MSK_candidates.${TAG}.bed"
  fi

  cut -f1 "${MAPDIR}/MSK_${TAG}.mapq20.bed" | sort | uniq -c | sort -nr > "${WINDIR}/MSK_${TAG}.chrom_counts.tsv"

  echo "Top windows for ${TAG}:"
  head "${WINDIR}/genome.MSK_density.${TAG}.top200.tsv"
  echo
}

run_map "$REF_MH1" "MH1"
run_map "$REF_MH2" "MH2"

echo "Done."
echo "Key outputs:"
echo "  ${MAPDIR}/MSK_MH1.mapq20.bed"
echo "  ${MAPDIR}/MSK_MH2.mapq20.bed"
echo "  ${WINDIR}/genome.MSK_density.MH1.top200.tsv"
echo "  ${WINDIR}/genome.MSK_density.MH2.top200.tsv"
echo "  ${WINDIR}/kmer_MSK_candidates.MH1.bed"
echo "  ${WINDIR}/kmer_MSK_candidates.MH2.bed"
echo "  ${WINDIR}/MSK_MH1.chrom_counts.tsv"
echo "  ${WINDIR}/MSK_MH2.chrom_counts.tsv"
