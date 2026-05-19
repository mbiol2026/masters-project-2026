#!/usr/bin/env bash
# Required environment variables:
#   READS_DIR  - directory containing raw FASTQ reads
#   BASE_DIR   - root of the analysis working directory
set -euo pipefail

cd ${READS_DIR}/snpanalysis_16samples/kmer_based

# ==========================================
# CONFIG
# ==========================================
K=31
CI=2
T=16
SUBSAMPLE_N=200000
WIN=25000
STEP=5000

READDIR="${READS_DIR}/fastp_out_new"
KDIR="$PWD/kmer_SDR/kmc"
SETDIR="$PWD/kmer_SDR/sets"
FADIR="$PWD/kmer_SDR/fa"
MAPDIR="$PWD/kmer_SDR/map"
WINDIR="$PWD/kmer_SDR/windows"
TMPDIR="$PWD/kmer_SDR/tmp"

# ------------------------------------------
# CHOOSE ONE REFERENCE ONLY
# ------------------------------------------
REF=~/project/gene_data/Phased_diploid_data/Nettle_female_H1_genome.fa
TAG=FH1

mkdir -p "$KDIR" "$SETDIR" "$FADIR" "$MAPDIR" "$WINDIR" "$TMPDIR"

# ==========================================
# CHECK INPUTS
# ==========================================
mapfile -t M < males.txt
mapfile -t F < females.txt

if [ "${#M[@]}" -ne 9 ]; then
  echo "Expected 9 males in males.txt, found ${#M[@]}"
  exit 1
fi

if [ "${#F[@]}" -ne 7 ]; then
  echo "Expected 7 females in females.txt, found ${#F[@]}"
  exit 1
fi

echo "Males:   ${M[*]}"
echo "Females: ${F[*]}"
echo "Reference: $REF"
echo "Tag: $TAG"

# ==========================================
# STEP 1: KMC counting
# ==========================================
echo "==== STEP 1: KMC counting ===="
for S in "${M[@]}" "${F[@]}"; do
  R1="${READDIR}/${S}_clean_R1.fastq.gz"
  R2="${READDIR}/${S}_clean_R2.fastq.gz"
  LIST="${TMPDIR}/${S}.files.lst"

  if [ ! -f "$R1" ]; then
    echo "Missing file: $R1"
    exit 1
  fi
  if [ ! -f "$R2" ]; then
    echo "Missing file: $R2"
    exit 1
  fi

  if [ -f "${KDIR}/${S}.k${K}.ci${CI}.kmc_pre" ] && [ -f "${KDIR}/${S}.k${K}.ci${CI}.kmc_suf" ]; then
    echo "KMC already exists for ${S}"
  else
    echo "Counting k-mers for ${S}"
    printf "%s\n%s\n" "$R1" "$R2" > "$LIST"

    kmc -fq -k${K} -ci${CI} -t${T} \
      @"$LIST" \
      "${KDIR}/${S}.k${K}.ci${CI}" \
      "$TMPDIR"
  fi
done

# ==========================================
# STEP 2: Build male.present_ge8
# present in at least 8 of 9 males
# ==========================================
echo "==== STEP 2: Build male.present_ge8 ===="
tmp_sets=()

for drop in 0 1 2 3 4 5 6 7 8; do
  subset=()
  for i in 0 1 2 3 4 5 6 7 8; do
    if [ "$i" -ne "$drop" ]; then
      subset+=("${KDIR}/${M[$i]}.k${K}.ci${CI}")
    fi
  done

  tmp12="${SETDIR}/_tmp_male_drop${drop}_12.k${K}.ci${CI}"
  tmp123="${SETDIR}/_tmp_male_drop${drop}_123.k${K}.ci${CI}"
  tmp1234="${SETDIR}/_tmp_male_drop${drop}_1234.k${K}.ci${CI}"
  tmp12345="${SETDIR}/_tmp_male_drop${drop}_12345.k${K}.ci${CI}"
  tmp123456="${SETDIR}/_tmp_male_drop${drop}_123456.k${K}.ci${CI}"
  tmp1234567="${SETDIR}/_tmp_male_drop${drop}_1234567.k${K}.ci${CI}"
  out_i="${SETDIR}/male.intersect8_drop${drop}.k${K}.ci${CI}"

  echo "Building $out_i"
  kmc_tools -t${T} simple "${subset[0]}" "${subset[1]}" intersect "$tmp12"
  kmc_tools -t${T} simple "$tmp12" "${subset[2]}" intersect "$tmp123"
  kmc_tools -t${T} simple "$tmp123" "${subset[3]}" intersect "$tmp1234"
  kmc_tools -t${T} simple "$tmp1234" "${subset[4]}" intersect "$tmp12345"
  kmc_tools -t${T} simple "$tmp12345" "${subset[5]}" intersect "$tmp123456"
  kmc_tools -t${T} simple "$tmp123456" "${subset[6]}" intersect "$tmp1234567"
  kmc_tools -t${T} simple "$tmp1234567" "${subset[7]}" intersect "$out_i"

  tmp_sets+=("$out_i")
done

tmpu="${tmp_sets[0]}"
for i in 1 2 3 4 5 6 7 8; do
  outu="${SETDIR}/_tmp_male_union${i}.k${K}.ci${CI}"
  kmc_tools -t${T} simple "$tmpu" "${tmp_sets[$i]}" union "$outu"
  tmpu="$outu"
done

cp "${tmpu}.kmc_pre" "${SETDIR}/male.present_ge8.k${K}.ci${CI}.kmc_pre"
cp "${tmpu}.kmc_suf" "${SETDIR}/male.present_ge8.k${K}.ci${CI}.kmc_suf"

echo "male.present_ge8 built"
kmc_tools info "${SETDIR}/male.present_ge8.k${K}.ci${CI}" | head -n 30

# ==========================================
# STEP 3: Build females.union
# ==========================================
echo "==== STEP 3: Build females.union ===="

kmc_tools -t${T} simple \
  "${KDIR}/${F[0]}.k${K}.ci${CI}" \
  "${KDIR}/${F[1]}.k${K}.ci${CI}" \
  union "${SETDIR}/_tmp_fem_union1.k${K}.ci${CI}"

for i in 2 3 4 5 6; do
  prev="${SETDIR}/_tmp_fem_union$((i-1)).k${K}.ci${CI}"
  next="${SETDIR}/_tmp_fem_union${i}.k${K}.ci${CI}"
  kmc_tools -t${T} simple "$prev" "${KDIR}/${F[$i]}.k${K}.ci${CI}" union "$next"
done

cp "${SETDIR}/_tmp_fem_union6.k${K}.ci${CI}.kmc_pre" "${SETDIR}/females.union.k${K}.ci${CI}.kmc_pre"
cp "${SETDIR}/_tmp_fem_union6.k${K}.ci${CI}.kmc_suf" "${SETDIR}/females.union.k${K}.ci${CI}.kmc_suf"

echo "females.union built"
kmc_tools info "${SETDIR}/females.union.k${K}.ci${CI}" | head -n 30

# ==========================================
# STEP 4: Build MSK
# ==========================================
echo "==== STEP 4: Build MSK ===="
kmc_tools -t${T} simple \
  "${SETDIR}/male.present_ge8.k${K}.ci${CI}" \
  "${SETDIR}/females.union.k${K}.ci${CI}" \
  kmers_subtract "${SETDIR}/MSK.k${K}.ci${CI}"

echo "MSK built"
kmc_tools info "${SETDIR}/MSK.k${K}.ci${CI}" | head -n 30

# ==========================================
# STEP 5: Dump and subsample MSK
# ==========================================
echo "==== STEP 5: Dump and subsample MSK ===="
kmc_dump "${SETDIR}/MSK.k${K}.ci${CI}" "${FADIR}/MSK.k${K}.ci${CI}.txt"
awk '{print ">kmer_" NR "\n" $1}' "${FADIR}/MSK.k${K}.ci${CI}.txt" > "${FADIR}/MSK.k${K}.ci${CI}.fasta"
seqtk sample -s100 "${FADIR}/MSK.k${K}.ci${CI}.fasta" ${SUBSAMPLE_N} > "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta"

echo "Subsampled records:"
grep -c '^>' "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta"

# ==========================================
# STEP 6: Map to chosen reference
# ==========================================
echo "==== STEP 6: Map MSK to ${TAG} ===="

bwa index "$REF"
samtools faidx "$REF"

bwa mem -t ${T} "$REF" "${FADIR}/MSK.sub${SUBSAMPLE_N}.fasta" \
  | samtools sort -@ ${T} -o "${MAPDIR}/MSK_${TAG}.bam"
samtools index "${MAPDIR}/MSK_${TAG}.bam"

samtools view -b -q 20 "${MAPDIR}/MSK_${TAG}.bam" > "${MAPDIR}/MSK_${TAG}.mapq20.bam"
samtools index "${MAPDIR}/MSK_${TAG}.mapq20.bam"

bedtools bamtobed -i "${MAPDIR}/MSK_${TAG}.mapq20.bam" > "${MAPDIR}/MSK_${TAG}.mapq20.bed"

echo "Mapping counts:"
echo -n "All mapped: "
samtools view -c "${MAPDIR}/MSK_${TAG}.bam"
echo -n "MAPQ>=20 mapped: "
samtools view -c "${MAPDIR}/MSK_${TAG}.mapq20.bam"

# ==========================================
# STEP 7: Genome-wide window counts
# ==========================================
echo "==== STEP 7: Genome-wide window counts ===="

bedtools makewindows -g "${REF}.fai" -w ${WIN} -s ${STEP} > "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed"

bedtools intersect \
  -a "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed" \
  -b "${MAPDIR}/MSK_${TAG}.mapq20.bed" \
  -c \
  > "${WINDIR}/genome.MSK_density.${TAG}.bed"

{
  echo -e "CHROM\tSTART\tEND\tCOUNT"
  sort -k4,4nr "${WINDIR}/genome.MSK_density.${TAG}.bed" | head -n 200
} > "${WINDIR}/genome.MSK_density.${TAG}.top200.tsv"

awk '$4>0{print $1"\t"$2"\t"$3"\t"$4}' "${WINDIR}/genome.MSK_density.${TAG}.bed" \
  | sort -k1,1 -k2,2n > "${WINDIR}/genome.MSK_density.${TAG}.nonzero.bed"

bedtools merge -i "${WINDIR}/genome.MSK_density.${TAG}.nonzero.bed" -c 4 -o max \
  > "${WINDIR}/kmer_MSK_candidates.${TAG}.bed"

cut -f1 "${MAPDIR}/MSK_${TAG}.mapq20.bed" | sort | uniq -c | sort -nr > "${WINDIR}/MSK_${TAG}.chrom_counts.tsv"

echo "Top windows:"
head "${WINDIR}/genome.MSK_density.${TAG}.top200.tsv"

echo "Done."
echo "Key outputs:"
echo "  ${SETDIR}/MSK.k${K}.ci${CI}"
echo "  ${MAPDIR}/MSK_${TAG}.mapq20.bed"
echo "  ${WINDIR}/genome.MSK_density.${TAG}.top200.tsv"
echo "  ${WINDIR}/kmer_MSK_candidates.${TAG}.bed"
echo "  ${WINDIR}/MSK_${TAG}.chrom_counts.tsv"
