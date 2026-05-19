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

KDIR="$PWD/kmer_SDR/kmc"
SETDIR="$PWD/kmer_SDR/sets"
FADIR="$PWD/kmer_SDR/fa"
MAPDIR="$PWD/kmer_SDR/map"
WINDIR="$PWD/kmer_SDR/windows"

REF_FH1=~/project/gene_data/Phased_diploid_data/Nettle_female_H1_genome.fa
REF_FH2=~/project/gene_data/Phased_diploid_data/Nettle_female_H2_genome.fa
REF_MH1=~/project/gene_data/Phased_diploid_data/Nettle_male_H1_genome.fa
REF_MH2=~/project/gene_data/Phased_diploid_data/Nettle_male_H2_genome.fa

mkdir -p "$SETDIR" "$FADIR" "$MAPDIR" "$WINDIR"

# =========================
# CHECK INPUTS
# =========================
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

# =========================
# CHECK KMC DATABASES EXIST
# =========================
for S in "${M[@]}" "${F[@]}"; do
  if [ ! -f "${KDIR}/${S}.k${K}.ci${CI}.kmc_pre" ] || [ ! -f "${KDIR}/${S}.k${K}.ci${CI}.kmc_suf" ]; then
    echo "Missing KMC db for ${S}: ${KDIR}/${S}.k${K}.ci${CI}"
    exit 1
  fi
done

# =========================
# STEP 1: BUILD female.present_ge6
# present in at least 6 of 7 females
# =========================
if [ -f "${SETDIR}/female.present_ge6.k${K}.ci${CI}.kmc_pre" ] && [ -f "${SETDIR}/female.present_ge6.k${K}.ci${CI}.kmc_suf" ]; then
  echo "female.present_ge6 already exists, skipping"
else
  echo "==== STEP 1: Build female.present_ge6 ===="
  tmp_sets=()

  for drop in 0 1 2 3 4 5 6; do
    subset=()
    for i in 0 1 2 3 4 5 6; do
      if [ "$i" -ne "$drop" ]; then
        subset+=("${KDIR}/${F[$i]}.k${K}.ci${CI}")
      fi
    done

    tmp12="${SETDIR}/_tmp_female_drop${drop}_12.k${K}.ci${CI}"
    tmp123="${SETDIR}/_tmp_female_drop${drop}_123.k${K}.ci${CI}"
    tmp1234="${SETDIR}/_tmp_female_drop${drop}_1234.k${K}.ci${CI}"
    tmp12345="${SETDIR}/_tmp_female_drop${drop}_12345.k${K}.ci${CI}"
    out_i="${SETDIR}/female.intersect6_drop${drop}.k${K}.ci${CI}"

    echo "Building $out_i"
    kmc_tools -t${T} simple "${subset[0]}" "${subset[1]}" intersect "$tmp12"
    kmc_tools -t${T} simple "$tmp12" "${subset[2]}" intersect "$tmp123"
    kmc_tools -t${T} simple "$tmp123" "${subset[3]}" intersect "$tmp1234"
    kmc_tools -t${T} simple "$tmp1234" "${subset[4]}" intersect "$tmp12345"
    kmc_tools -t${T} simple "$tmp12345" "${subset[5]}" intersect "$out_i"

    tmp_sets+=("$out_i")
  done

  tmpu="${tmp_sets[0]}"
  for i in 1 2 3 4 5 6; do
    outu="${SETDIR}/_tmp_female_union${i}.k${K}.ci${CI}"
    kmc_tools -t${T} simple "$tmpu" "${tmp_sets[$i]}" union "$outu"
    tmpu="$outu"
  done

  cp "${tmpu}.kmc_pre" "${SETDIR}/female.present_ge6.k${K}.ci${CI}.kmc_pre"
  cp "${tmpu}.kmc_suf" "${SETDIR}/female.present_ge6.k${K}.ci${CI}.kmc_suf"

  echo "female.present_ge6 built"
  kmc_tools info "${SETDIR}/female.present_ge6.k${K}.ci${CI}" | head -n 30
fi

# =========================
# STEP 2: BUILD males.union
# all k-mers seen in any male
# =========================
if [ -f "${SETDIR}/males.union.k${K}.ci${CI}.kmc_pre" ] && [ -f "${SETDIR}/males.union.k${K}.ci${CI}.kmc_suf" ]; then
  echo "males.union already exists, skipping"
else
  echo "==== STEP 2: Build males.union ===="

  kmc_tools -t${T} simple \
    "${KDIR}/${M[0]}.k${K}.ci${CI}" \
    "${KDIR}/${M[1]}.k${K}.ci${CI}" \
    union "${SETDIR}/_tmp_male_union1.k${K}.ci${CI}"

  for i in 2 3 4 5 6 7 8; do
    prev="${SETDIR}/_tmp_male_union$((i-1)).k${K}.ci${CI}"
    next="${SETDIR}/_tmp_male_union${i}.k${K}.ci${CI}"
    kmc_tools -t${T} simple "$prev" "${KDIR}/${M[$i]}.k${K}.ci${CI}" union "$next"
  done

  cp "${SETDIR}/_tmp_male_union8.k${K}.ci${CI}.kmc_pre" "${SETDIR}/males.union.k${K}.ci${CI}.kmc_pre"
  cp "${SETDIR}/_tmp_male_union8.k${K}.ci${CI}.kmc_suf" "${SETDIR}/males.union.k${K}.ci${CI}.kmc_suf"

  echo "males.union built"
  kmc_tools info "${SETDIR}/males.union.k${K}.ci${CI}" | head -n 30
fi

# =========================
# STEP 3: BUILD FSK
# female.present_ge6 - males.union
# =========================
if [ -f "${SETDIR}/FSK.k${K}.ci${CI}.kmc_pre" ] && [ -f "${SETDIR}/FSK.k${K}.ci${CI}.kmc_suf" ]; then
  echo "FSK already exists, skipping"
else
  echo "==== STEP 3: Build FSK ===="
  kmc_tools -t${T} simple \
    "${SETDIR}/female.present_ge6.k${K}.ci${CI}" \
    "${SETDIR}/males.union.k${K}.ci${CI}" \
    kmers_subtract "${SETDIR}/FSK.k${K}.ci${CI}"

  echo "FSK built"
  kmc_tools info "${SETDIR}/FSK.k${K}.ci${CI}" | head -n 30
fi

# =========================
# STEP 4: DUMP / SUBSAMPLE FSK IF NEEDED
# =========================
if [ ! -f "${FADIR}/FSK.k${K}.ci${CI}.txt" ]; then
  echo "Dumping FSK database..."
  kmc_dump "${SETDIR}/FSK.k${K}.ci${CI}" "${FADIR}/FSK.k${K}.ci${CI}.txt"
fi

if [ ! -f "${FADIR}/FSK.k${K}.ci${CI}.fasta" ]; then
  echo "Converting dumped FSKs to FASTA..."
  awk '{print ">kmer_" NR "\n" $1}' "${FADIR}/FSK.k${K}.ci${CI}.txt" > "${FADIR}/FSK.k${K}.ci${CI}.fasta"
fi

if [ ! -f "${FADIR}/FSK.sub${SUBSAMPLE_N}.fasta" ]; then
  echo "Subsampling ${SUBSAMPLE_N} FSKs..."
  seqtk sample -s100 "${FADIR}/FSK.k${K}.ci${CI}.fasta" ${SUBSAMPLE_N} > "${FADIR}/FSK.sub${SUBSAMPLE_N}.fasta"
fi

echo "FSK subsample count:"
grep -c '^>' "${FADIR}/FSK.sub${SUBSAMPLE_N}.fasta"

# =========================
# STEP 5: MAP FSK TO EACH REFERENCE
# =========================
run_map () {
  local REF="$1"
  local TAG="$2"

  echo "==== Mapping FSK to ${TAG} ===="
  echo "Reference: $REF"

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
  bwa mem -t ${T} "$REF" "${FADIR}/FSK.sub${SUBSAMPLE_N}.fasta" \
    | samtools sort -@ ${T} -o "${MAPDIR}/FSK_${TAG}.bam"
  samtools index "${MAPDIR}/FSK_${TAG}.bam"

  samtools view -b -q 20 "${MAPDIR}/FSK_${TAG}.bam" > "${MAPDIR}/FSK_${TAG}.mapq20.bam"
  samtools index "${MAPDIR}/FSK_${TAG}.mapq20.bam"

  bedtools bamtobed -i "${MAPDIR}/FSK_${TAG}.mapq20.bam" > "${MAPDIR}/FSK_${TAG}.mapq20.bed"

  echo "Mapping counts for ${TAG}:"
  echo -n "All mapped: "
  samtools view -c "${MAPDIR}/FSK_${TAG}.bam"
  echo -n "MAPQ>=20 mapped: "
  samtools view -c "${MAPDIR}/FSK_${TAG}.mapq20.bam"

  echo "Making genome-wide windows for ${TAG}..."
  bedtools makewindows -g "${REF}.fai" -w ${WIN} -s ${STEP} > "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed"

  echo "Intersecting windows for ${TAG}..."
  bedtools intersect \
    -a "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed" \
    -b "${MAPDIR}/FSK_${TAG}.mapq20.bed" \
    -c \
    > "${WINDIR}/genome.FSK_density.${TAG}.bed"

  if [ ! -s "${WINDIR}/genome.FSK_density.${TAG}.bed" ]; then
    echo "Error: genome.FSK_density.${TAG}.bed is empty"
    exit 1
  fi

  echo "Sorting density table for ${TAG}..."
  sort -k4,4nr "${WINDIR}/genome.FSK_density.${TAG}.bed" > "${WINDIR}/genome.FSK_density.${TAG}.sorted.bed"

  {
    echo -e "CHROM\tSTART\tEND\tCOUNT"
    head -n 200 "${WINDIR}/genome.FSK_density.${TAG}.sorted.bed"
  } > "${WINDIR}/genome.FSK_density.${TAG}.top200.tsv"

  awk '$4>0{print $1"\t"$2"\t"$3"\t"$4}' "${WINDIR}/genome.FSK_density.${TAG}.bed" \
    | sort -k1,1 -k2,2n > "${WINDIR}/genome.FSK_density.${TAG}.nonzero.bed"

  if [ -s "${WINDIR}/genome.FSK_density.${TAG}.nonzero.bed" ]; then
    bedtools merge -i "${WINDIR}/genome.FSK_density.${TAG}.nonzero.bed" -c 4 -o max \
      > "${WINDIR}/kmer_FSK_candidates.${TAG}.bed"
  else
    echo "Warning: no nonzero windows for ${TAG}"
    : > "${WINDIR}/kmer_FSK_candidates.${TAG}.bed"
  fi

  cut -f1 "${MAPDIR}/FSK_${TAG}.mapq20.bed" | sort | uniq -c | sort -nr > "${WINDIR}/FSK_${TAG}.chrom_counts.tsv"

  echo "Top windows for ${TAG}:"
  head "${WINDIR}/genome.FSK_density.${TAG}.top200.tsv"
  echo
}

run_map "$REF_FH1" "FH1"
run_map "$REF_FH2" "FH2"
run_map "$REF_MH1" "MH1"
run_map "$REF_MH2" "MH2"

echo "Done."
echo "Key outputs:"
echo "  ${SETDIR}/FSK.k${K}.ci${CI}"
echo "  ${MAPDIR}/FSK_FH1.mapq20.bed"
echo "  ${MAPDIR}/FSK_FH2.mapq20.bed"
echo "  ${MAPDIR}/FSK_MH1.mapq20.bed"
echo "  ${MAPDIR}/FSK_MH2.mapq20.bed"
echo "  ${WINDIR}/genome.FSK_density.FH1.top200.tsv"
echo "  ${WINDIR}/genome.FSK_density.FH2.top200.tsv"
echo "  ${WINDIR}/genome.FSK_density.MH1.top200.tsv"
echo "  ${WINDIR}/genome.FSK_density.MH2.top200.tsv"
echo "  ${WINDIR}/kmer_FSK_candidates.FH1.bed"
echo "  ${WINDIR}/kmer_FSK_candidates.FH2.bed"
echo "  ${WINDIR}/kmer_FSK_candidates.MH1.bed"
echo "  ${WINDIR}/kmer_FSK_candidates.MH2.bed"
echo "  ${WINDIR}/FSK_FH1.chrom_counts.tsv"
echo "  ${WINDIR}/FSK_FH2.chrom_counts.tsv"
echo "  ${WINDIR}/FSK_MH1.chrom_counts.tsv"
echo "  ${WINDIR}/FSK_MH2.chrom_counts.tsv"1~#!/usr/bin/env bash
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

KDIR="$PWD/kmer_SDR/kmc"
SETDIR="$PWD/kmer_SDR/sets"
FADIR="$PWD/kmer_SDR/fa"
MAPDIR="$PWD/kmer_SDR/map"
WINDIR="$PWD/kmer_SDR/windows"

REF_FH1=~/project/gene_data/Phased_diploid_data/Nettle_female_H1_genome.fa
REF_FH2=~/project/gene_data/Phased_diploid_data/Nettle_female_H2_genome.fa
REF_MH1=~/project/gene_data/Phased_diploid_data/Nettle_male_H1_genome.fa
REF_MH2=~/project/gene_data/Phased_diploid_data/Nettle_male_H2_genome.fa

mkdir -p "$SETDIR" "$FADIR" "$MAPDIR" "$WINDIR"

# =========================
# CHECK INPUTS
# =========================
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

# =========================
# CHECK KMC DATABASES EXIST
# =========================
for S in "${M[@]}" "${F[@]}"; do
  if [ ! -f "${KDIR}/${S}.k${K}.ci${CI}.kmc_pre" ] || [ ! -f "${KDIR}/${S}.k${K}.ci${CI}.kmc_suf" ]; then
    echo "Missing KMC db for ${S}: ${KDIR}/${S}.k${K}.ci${CI}"
    exit 1
  fi
done

# =========================
# STEP 1: BUILD female.present_ge6
# present in at least 6 of 7 females
# =========================
if [ -f "${SETDIR}/female.present_ge6.k${K}.ci${CI}.kmc_pre" ] && [ -f "${SETDIR}/female.present_ge6.k${K}.ci${CI}.kmc_suf" ]; then
  echo "female.present_ge6 already exists, skipping"
else
  echo "==== STEP 1: Build female.present_ge6 ===="
  tmp_sets=()

  for drop in 0 1 2 3 4 5 6; do
    subset=()
    for i in 0 1 2 3 4 5 6; do
      if [ "$i" -ne "$drop" ]; then
        subset+=("${KDIR}/${F[$i]}.k${K}.ci${CI}")
      fi
    done

    tmp12="${SETDIR}/_tmp_female_drop${drop}_12.k${K}.ci${CI}"
    tmp123="${SETDIR}/_tmp_female_drop${drop}_123.k${K}.ci${CI}"
    tmp1234="${SETDIR}/_tmp_female_drop${drop}_1234.k${K}.ci${CI}"
    tmp12345="${SETDIR}/_tmp_female_drop${drop}_12345.k${K}.ci${CI}"
    out_i="${SETDIR}/female.intersect6_drop${drop}.k${K}.ci${CI}"

    echo "Building $out_i"
    kmc_tools -t${T} simple "${subset[0]}" "${subset[1]}" intersect "$tmp12"
    kmc_tools -t${T} simple "$tmp12" "${subset[2]}" intersect "$tmp123"
    kmc_tools -t${T} simple "$tmp123" "${subset[3]}" intersect "$tmp1234"
    kmc_tools -t${T} simple "$tmp1234" "${subset[4]}" intersect "$tmp12345"
    kmc_tools -t${T} simple "$tmp12345" "${subset[5]}" intersect "$out_i"

    tmp_sets+=("$out_i")
  done

  tmpu="${tmp_sets[0]}"
  for i in 1 2 3 4 5 6; do
    outu="${SETDIR}/_tmp_female_union${i}.k${K}.ci${CI}"
    kmc_tools -t${T} simple "$tmpu" "${tmp_sets[$i]}" union "$outu"
    tmpu="$outu"
  done

  cp "${tmpu}.kmc_pre" "${SETDIR}/female.present_ge6.k${K}.ci${CI}.kmc_pre"
  cp "${tmpu}.kmc_suf" "${SETDIR}/female.present_ge6.k${K}.ci${CI}.kmc_suf"

  echo "female.present_ge6 built"
  kmc_tools info "${SETDIR}/female.present_ge6.k${K}.ci${CI}" | head -n 30
fi

# =========================
# STEP 2: BUILD males.union
# all k-mers seen in any male
# =========================
if [ -f "${SETDIR}/males.union.k${K}.ci${CI}.kmc_pre" ] && [ -f "${SETDIR}/males.union.k${K}.ci${CI}.kmc_suf" ]; then
  echo "males.union already exists, skipping"
else
  echo "==== STEP 2: Build males.union ===="

  kmc_tools -t${T} simple \
    "${KDIR}/${M[0]}.k${K}.ci${CI}" \
    "${KDIR}/${M[1]}.k${K}.ci${CI}" \
    union "${SETDIR}/_tmp_male_union1.k${K}.ci${CI}"

  for i in 2 3 4 5 6 7 8; do
    prev="${SETDIR}/_tmp_male_union$((i-1)).k${K}.ci${CI}"
    next="${SETDIR}/_tmp_male_union${i}.k${K}.ci${CI}"
    kmc_tools -t${T} simple "$prev" "${KDIR}/${M[$i]}.k${K}.ci${CI}" union "$next"
  done

  cp "${SETDIR}/_tmp_male_union8.k${K}.ci${CI}.kmc_pre" "${SETDIR}/males.union.k${K}.ci${CI}.kmc_pre"
  cp "${SETDIR}/_tmp_male_union8.k${K}.ci${CI}.kmc_suf" "${SETDIR}/males.union.k${K}.ci${CI}.kmc_suf"

  echo "males.union built"
  kmc_tools info "${SETDIR}/males.union.k${K}.ci${CI}" | head -n 30
fi

# =========================
# STEP 3: BUILD FSK
# female.present_ge6 - males.union
# =========================
if [ -f "${SETDIR}/FSK.k${K}.ci${CI}.kmc_pre" ] && [ -f "${SETDIR}/FSK.k${K}.ci${CI}.kmc_suf" ]; then
  echo "FSK already exists, skipping"
else
  echo "==== STEP 3: Build FSK ===="
  kmc_tools -t${T} simple \
    "${SETDIR}/female.present_ge6.k${K}.ci${CI}" \
    "${SETDIR}/males.union.k${K}.ci${CI}" \
    kmers_subtract "${SETDIR}/FSK.k${K}.ci${CI}"

  echo "FSK built"
  kmc_tools info "${SETDIR}/FSK.k${K}.ci${CI}" | head -n 30
fi

# =========================
# STEP 4: DUMP / SUBSAMPLE FSK IF NEEDED
# =========================
if [ ! -f "${FADIR}/FSK.k${K}.ci${CI}.txt" ]; then
  echo "Dumping FSK database..."
  kmc_dump "${SETDIR}/FSK.k${K}.ci${CI}" "${FADIR}/FSK.k${K}.ci${CI}.txt"
fi

if [ ! -f "${FADIR}/FSK.k${K}.ci${CI}.fasta" ]; then
  echo "Converting dumped FSKs to FASTA..."
  awk '{print ">kmer_" NR "\n" $1}' "${FADIR}/FSK.k${K}.ci${CI}.txt" > "${FADIR}/FSK.k${K}.ci${CI}.fasta"
fi

if [ ! -f "${FADIR}/FSK.sub${SUBSAMPLE_N}.fasta" ]; then
  echo "Subsampling ${SUBSAMPLE_N} FSKs..."
  seqtk sample -s100 "${FADIR}/FSK.k${K}.ci${CI}.fasta" ${SUBSAMPLE_N} > "${FADIR}/FSK.sub${SUBSAMPLE_N}.fasta"
fi

echo "FSK subsample count:"
grep -c '^>' "${FADIR}/FSK.sub${SUBSAMPLE_N}.fasta"

# =========================
# STEP 5: MAP FSK TO EACH REFERENCE
# =========================
run_map () {
  local REF="$1"
  local TAG="$2"

  echo "==== Mapping FSK to ${TAG} ===="
  echo "Reference: $REF"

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
  bwa mem -t ${T} "$REF" "${FADIR}/FSK.sub${SUBSAMPLE_N}.fasta" \
    | samtools sort -@ ${T} -o "${MAPDIR}/FSK_${TAG}.bam"
  samtools index "${MAPDIR}/FSK_${TAG}.bam"

  samtools view -b -q 20 "${MAPDIR}/FSK_${TAG}.bam" > "${MAPDIR}/FSK_${TAG}.mapq20.bam"
  samtools index "${MAPDIR}/FSK_${TAG}.mapq20.bam"

  bedtools bamtobed -i "${MAPDIR}/FSK_${TAG}.mapq20.bam" > "${MAPDIR}/FSK_${TAG}.mapq20.bed"

  echo "Mapping counts for ${TAG}:"
  echo -n "All mapped: "
  samtools view -c "${MAPDIR}/FSK_${TAG}.bam"
  echo -n "MAPQ>=20 mapped: "
  samtools view -c "${MAPDIR}/FSK_${TAG}.mapq20.bam"

  echo "Making genome-wide windows for ${TAG}..."
  bedtools makewindows -g "${REF}.fai" -w ${WIN} -s ${STEP} > "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed"

  echo "Intersecting windows for ${TAG}..."
  bedtools intersect \
    -a "${WINDIR}/genome.windows_${WIN}_${STEP}.${TAG}.bed" \
    -b "${MAPDIR}/FSK_${TAG}.mapq20.bed" \
    -c \
    > "${WINDIR}/genome.FSK_density.${TAG}.bed"

  if [ ! -s "${WINDIR}/genome.FSK_density.${TAG}.bed" ]; then
    echo "Error: genome.FSK_density.${TAG}.bed is empty"
    exit 1
  fi

  echo "Sorting density table for ${TAG}..."
  sort -k4,4nr "${WINDIR}/genome.FSK_density.${TAG}.bed" > "${WINDIR}/genome.FSK_density.${TAG}.sorted.bed"

  {
    echo -e "CHROM\tSTART\tEND\tCOUNT"
    head -n 200 "${WINDIR}/genome.FSK_density.${TAG}.sorted.bed"
  } > "${WINDIR}/genome.FSK_density.${TAG}.top200.tsv"

  awk '$4>0{print $1"\t"$2"\t"$3"\t"$4}' "${WINDIR}/genome.FSK_density.${TAG}.bed" \
    | sort -k1,1 -k2,2n > "${WINDIR}/genome.FSK_density.${TAG}.nonzero.bed"

  if [ -s "${WINDIR}/genome.FSK_density.${TAG}.nonzero.bed" ]; then
    bedtools merge -i "${WINDIR}/genome.FSK_density.${TAG}.nonzero.bed" -c 4 -o max \
      > "${WINDIR}/kmer_FSK_candidates.${TAG}.bed"
  else
    echo "Warning: no nonzero windows for ${TAG}"
    : > "${WINDIR}/kmer_FSK_candidates.${TAG}.bed"
  fi

  cut -f1 "${MAPDIR}/FSK_${TAG}.mapq20.bed" | sort | uniq -c | sort -nr > "${WINDIR}/FSK_${TAG}.chrom_counts.tsv"

  echo "Top windows for ${TAG}:"
  head "${WINDIR}/genome.FSK_density.${TAG}.top200.tsv"
  echo
}

run_map "$REF_FH1" "FH1"
run_map "$REF_FH2" "FH2"
run_map "$REF_MH1" "MH1"
run_map "$REF_MH2" "MH2"

echo "Done."
echo "Key outputs:"
echo "  ${SETDIR}/FSK.k${K}.ci${CI}"
echo "  ${MAPDIR}/FSK_FH1.mapq20.bed"
echo "  ${MAPDIR}/FSK_FH2.mapq20.bed"
echo "  ${MAPDIR}/FSK_MH1.mapq20.bed"
echo "  ${MAPDIR}/FSK_MH2.mapq20.bed"
echo "  ${WINDIR}/genome.FSK_density.FH1.top200.tsv"
echo "  ${WINDIR}/genome.FSK_density.FH2.top200.tsv"
echo "  ${WINDIR}/genome.FSK_density.MH1.top200.tsv"
echo "  ${WINDIR}/genome.FSK_density.MH2.top200.tsv"
echo "  ${WINDIR}/kmer_FSK_candidates.FH1.bed"
echo "  ${WINDIR}/kmer_FSK_candidates.FH2.bed"
echo "  ${WINDIR}/kmer_FSK_candidates.MH1.bed"
echo "  ${WINDIR}/kmer_FSK_candidates.MH2.bed"
echo "  ${WINDIR}/FSK_FH1.chrom_counts.tsv"
echo "  ${WINDIR}/FSK_FH2.chrom_counts.tsv"
echo "  ${WINDIR}/FSK_MH1.chrom_counts.tsv"
echo "  ${WINDIR}/FSK_MH2.chrom_counts.tsv"
