#!/bin/bash
# Required environment variables:
#   READS_DIR  - directory containing raw FASTQ reads
#   BASE_DIR   - root of the analysis working directory

# Exit on error, undefined vars, and pipe failures
set -euo pipefail

# ===============================
# CONFIGURATION
# ===============================

THREADS=16

FASTQ_DIR=${READS_DIR}/new_rawdata
REF=/path/to/project/gene_data/Phased_diploid_data/Nettle_female_H1_genome.fa

# Output directories
mkdir -p fastp_out_new fastqc_raw_new fastqc_clean_new gatk_ready_new bwa_out_new multiqc_report_new

# Log start info
echo "============================================"
echo "Pipeline started at: $(date)"
echo "Running script: $(realpath "$0")"
echo "FASTQ_DIR: $FASTQ_DIR"
echo "REF: $REF"
echo "THREADS: $THREADS"
echo "============================================"

# ===============================
# CHECK INPUTS
# ===============================

if [ ! -d "$FASTQ_DIR" ]; then
    echo "ERROR: FASTQ_DIR does not exist"
    exit 1
fi

if [ ! -f "$REF" ]; then
    echo "ERROR: Reference genome not found"
    exit 1
fi

# ===============================
# INDEX THE REFERENCE (only once)
# ===============================

if [ ! -e "${REF}.bwt" ]; then
    echo "Indexing reference genome..."
    bwa index "$REF"
fi

# ===============================
# PROCESS EACH SAMPLE
# ===============================

shopt -s nullglob   # avoids issues if no files match

for R1 in "${FASTQ_DIR}"/*_1.fq.gz; do

    SAMPLE=$(basename "$R1" _1.fq.gz)
    R2="${FASTQ_DIR}/${SAMPLE}_2.fq.gz"

    # Skip if R2 missing
    if [ ! -f "$R2" ]; then
        echo "WARNING: Missing R2 for $SAMPLE, skipping..."
        continue
    fi

    echo "============================================"
    echo "Processing sample: $SAMPLE"
    echo "============================================"

    # -------------------------------
    # 1. fastp
    # -------------------------------
    fastp \
        -w "$THREADS" \
        -i "$R1" \
        -I "$R2" \
        -o fastp_out_new/${SAMPLE}_clean_R1.fastq.gz \
        -O fastp_out_new/${SAMPLE}_clean_R2.fastq.gz \
        -h fastp_out_new/${SAMPLE}.fastp.html \
        -j fastp_out_new/${SAMPLE}.fastp.json

    # -------------------------------
    # 3. Alignment (BWA + samtools)
    # -------------------------------
    bwa mem -t "$THREADS" "$REF" \
        fastp_out_new/${SAMPLE}_clean_R1.fastq.gz \
        fastp_out_new/${SAMPLE}_clean_R2.fastq.gz \
        | samtools view -@ "$THREADS" -b \
        | samtools sort -@ "$THREADS" -o bwa_out_new/${SAMPLE}.sorted.bam

    samtools index bwa_out_new/${SAMPLE}.sorted.bam

    # -------------------------------
    # 4. GATK Read Groups
    # -------------------------------
    gatk AddOrReplaceReadGroups \
        -I bwa_out_new/${SAMPLE}.sorted.bam \
        -O gatk_ready_new/${SAMPLE}.RG.bam \
        -RGID "$SAMPLE" \
        -RGLB lib1 \
        -RGPL ILLUMINA \
        -RGPU unit1 \
        -RGSM "$SAMPLE"

    echo "Finished processing: $SAMPLE"
done

# ===============================
# MultiQC Summary
# ===============================

echo "Running MultiQC..."
multiqc fastqc_raw_new fastqc_clean_new fastp_out_new -o multiqc_report_new

echo "============================================"
echo "Pipeline completed successfully at: $(date)"
echo "============================================"
