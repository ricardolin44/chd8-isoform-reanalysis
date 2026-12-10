#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N stringtie_assemble
#$ -pe def_slot 8
#$ -l s_vmem=32G
#$ -l mem_req=32G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/stringtie/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/stringtie/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script for StringTie (Stage 1: per-sample assembly)
# Run ../01_data_prep/08_run_star_align.sh first.
#
# Cohort-independent: assembles every one of the 36 samples once, regardless
# of the all/male/female comparison split used later in the ISA part1/2
# scripts - the WT-vs-Chd8_het (and sex) comparison only happens at the
# IsoformSwitchAnalyzeR design-table stage, not here.
#
# --rf matches the fr-firststrand (dUTP-style, KAPA mRNA HyperPrep) library
# type confirmed empirically from this dataset's own Salmon
# lib_format_counts.json (ISR dominant, see ../04_star_rmats/01_run_rmats.sh).
# s_vmem 32G: these PE 100bp mouse BAMs run ~2.5-3.2GB each, same ballpark as
# kerschbamer's PE human BAMs that needed 32G (vs katayama's 16G for small SE
# mouse BAMs).
#
# Submit as a task array over all 36 samples in coldata.csv, e.g.:
#   qsub -t 1-36 01_run_stringtie_assemble.sh
# Then run 02_run_stringtie_merge.sh once all 36 tasks finish.
# ---------------------------------------------------------

echo "Start Job ID: ${JOB_ID}, Task ID: ${SGE_TASK_ID}"; date

set -eo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate stringtie_env

echo "Using StringTie from Conda:"
stringtie --version

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"

COLDATA="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139/coldata.csv"
GTF="${PROJECT_DIR}/03_references/gencode_annotation/gencode.vM39.annotation.gtf"
BAM_DIR="${PROJECT_DIR}/06_quantification/star_align"
OUT_DIR="${PROJECT_DIR}/06_quantification/stringtie_assembly"

mkdir -p "${OUT_DIR}"

SAMPLE=$(awk -F',' -v task="${SGE_TASK_ID}" 'NR == task + 1 {print $1}' "${COLDATA}")

if [ -z "$SAMPLE" ]; then
    echo "No sample found for Task ID ${SGE_TASK_ID} in coldata.csv. Exiting."
    exit 0
fi

BAM_FILE="${BAM_DIR}/${SAMPLE}/Aligned.sortedByCoord.out.bam"

echo "------------------------------------------------"
echo "Assembling transcripts for ${SAMPLE}..."
echo "------------------------------------------------"

stringtie "${BAM_FILE}" \
    -G "${GTF}" \
    -o "${OUT_DIR}/${SAMPLE}.gtf" \
    -A "${OUT_DIR}/${SAMPLE}_gene_abund.tab" \
    -p 8 \
    --rf

echo "Finished ${SAMPLE}."; date
