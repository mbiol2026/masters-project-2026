#!/usr/bin/env bash
# run_full_analysis.sh
#
# Reproducible end-to-end run of the SNP threshold-sensitivity grid analysis
# for the Urtica dioica SDR project (30 April 2026 corrected analysis).
#
# Prerequisites (must exist before running this script):
#   snp_pipeline/{fh1,mh1}_analysis/{0-1,1-1}_run_new/sex_specific_sites.tsv
#   snp_pipeline/{fh1,mh1}_analysis/{0-1,1-1}_run_0allowance/sex_specific_sites.tsv
#   (and the associated BED/window files in those directories)
#   kmer_pipeline/windows/genome.{FSK,MSK}_density.{FH1,FH2,MH1,MH2}.bed
#   synteny_analysis/results/syntenicBlock_coordinates.csv
#   synteny_analysis/riparian/{FH1,FH2,MH1,MH2}_phasedBlks.csv
#   chr_sizes/{FH1,FH2,MH1,MH2}_chr_lengths.tsv
#
# The _run_new and _run_0allowance source data must be downloaded from the
# server before running this script (these are the corrected 7M/5F datasets).
#
# Expected runtime: ~5-10 minutes end-to-end (no server compute required).
# Disk space:  ~100 MB for all outputs.
#
# Outputs:
#   summaries/density_check_5F_grid.tsv
#   summaries/cross_grid_chromosome_ranks.tsv
#   summaries/snp_pipeline_run_summary.tsv
#   summaries/chromosome_level_master.csv
#   summaries/region_level_master.csv
#   summaries/chr08_convergence_v2.tsv
#   summaries/peak_localisation_chr08_chr11.tsv
#   summaries/chr06_chr07_robustness.tsv
#   summaries/unplaced_contigs_ranked.tsv
#   plots/snp_manhattan_{relaxed_max1,relaxed_max0,strict_max1,strict_max0}.{png,pdf}
#   plots/threshold_sensitivity_comparison.{png,pdf}
#   plots/chr08_multitrack_zoom.{png,pdf}
#   plots/kmer_{FSK,MSK}_manhattan.{png,pdf}    (k-mer; runs independently)

set -e  # Exit on any error

PYTHON="${HOME}/data/venv/bin/python3"
SCRIPTS="${HOME}/data/scripts"

cd "${HOME}/data"

echo "================================================================"
echo " Urtica dioica SDR analysis — full pipeline"
echo " Working directory: $(pwd)"
echo "================================================================"
echo ""

# ── Step 1: Shared utility (not run directly — imported by other scripts)
echo "Step 0: Chromosome name normalisation module"
echo "  scripts/normalise_chrom_names.py — utility module, imported by others."
echo ""

# ── Step 1: Derive strict-threshold sex_specific_sites.tsv files
echo "Step 1: Deriving strict (8M/6F) sex_specific_sites.tsv for 8 cells ..."
$PYTHON "$SCRIPTS/derive_strict_filter.py"
echo ""

# ── Step 2: Regenerate BED and window files for strict directories
echo "Step 2: Generating BED and window files for all 16 cells ..."
$PYTHON "$SCRIPTS/regenerate_downstream_files.py"
echo ""

# ── Step 3: Density check and chr08 rank table
echo "Step 3: Computing density-per-Mb across all 16 cells ..."
$PYTHON "$SCRIPTS/step1p5_density_check.py"
echo ""

# ── Step 4: Cross-grid robustness table
echo "Step 4: Building cross-grid chromosome robustness table ..."
$PYTHON "$SCRIPTS/cross_grid_robustness.py"
echo ""

# ── Step 5: Master tables (SNP run summary, chromosome master, region master)
echo "Step 5: Regenerating master tables ..."
$PYTHON "$SCRIPTS/build_master_tables.py"
echo ""

# ── Step 6: Secondary candidate deep-dive (chr07, chr09)
echo "Step 6: Chr07 and chr09 deep-dive analysis ..."
$PYTHON "$SCRIPTS/chr07_chr09_deep_dive.py"
echo ""

# ── Step 7: Update dependent summary tables
echo "Step 7: Updating peak localisation, convergence, robustness, unplaced tables ..."
$PYTHON "$SCRIPTS/update_summary_tables.py"
echo ""

# ── Step 8: SNP Manhattan plots (4 threshold combinations)
echo "Step 8: Generating SNP Manhattan plots ..."
$PYTHON "$SCRIPTS/plot_snp_manhattan_2x2.py"
echo ""

# ── Step 9: Threshold sensitivity comparison figure
echo "Step 9: Generating threshold sensitivity comparison figure ..."
$PYTHON "$SCRIPTS/plot_threshold_sensitivity_comparison.py"
echo ""

# ── Step 10: Chr08 multi-track zoom
echo "Step 10: Generating chr08 multi-track zoom ..."
$PYTHON "$SCRIPTS/plot_chr08_multitrack_zoom.py"
echo ""

# ── Step 11: K-mer Manhattan plots (independent of threshold correction)
echo "Step 11: Generating k-mer Manhattan plots ..."
$PYTHON "$SCRIPTS/plot_kmer_manhattan.py"
echo ""

echo "================================================================"
echo " All steps complete."
echo " Summaries: $(ls summaries/*.tsv summaries/*.csv 2>/dev/null | wc -l) files"
echo " Plots:     $(ls plots/*.png 2>/dev/null | wc -l) PNG files"
echo "================================================================"
