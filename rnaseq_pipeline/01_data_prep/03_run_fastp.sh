#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_fastp
#$ -pe def_slot 8
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/fastp/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/fastp/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script for Fastp Trimming (Paired-End)
# ---------------------------------------------------------

set -eo pipefail

# 1. Load Conda and Environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate salmon_quant

# 2. Define Directories
PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"

DATA_DIR="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139"
OUT_DIR="${PROJECT_DIR}/05_clean_data/fastp_trimmed"

mkdir -p "${OUT_DIR}"

echo "Starting automated adapter and quality trimming with fastp..."

# 3. Loop through all downloaded samples (paired R1/R2)
for FQ1 in "${DATA_DIR}"/SRR*_1.fastq.gz; do

    SAMPLE=$(basename "${FQ1}" _1.fastq.gz)
    FQ2="${DATA_DIR}/${SAMPLE}_2.fastq.gz"

    echo "------------------------------------------------"
    echo "Trimming ${SAMPLE}..."
    echo "------------------------------------------------"

    # Same PE 100bp NovaSeq 6000 chemistry as kerschbamer_chd8_isoform_analysis
    # (this dataset also KAPA mRNA HyperPrep / NovaSeq 6000 per the 01_download
    # script header), so these settings carry over unchanged rather than
    # katayama's 51bp single-end HiSeq1500 tuning:
    # --detect_adapter_for_pe / --correction: PE-only overlap-based adapter
    #   trimming and mate-correction.
    # --trim_poly_g: NovaSeq 6000 is a 2-channel instrument, needs explicit
    #   poly-G tail trimming.
    # --length_required 36: safe margin above the k=31 Salmon index k-mer size
    #   for 100bp reads.
    fastp \
        -i "${FQ1}" \
        -I "${FQ2}" \
        -o "${OUT_DIR}/${SAMPLE}_1_trimmed.fq.gz" \
        -O "${OUT_DIR}/${SAMPLE}_2_trimmed.fq.gz" \
        --thread 8 \
        --detect_adapter_for_pe \
        --correction \
        --trim_poly_g \
        --qualified_quality_phred 20 \
        --cut_right \
        --cut_right_window_size 4 \
        --cut_right_mean_quality 20 \
        --length_required 36 \
        --html "${OUT_DIR}/${SAMPLE}_fastp.html" \
        --json "${OUT_DIR}/${SAMPLE}_fastp.json"

done

echo "All 36 samples successfully trimmed! Clean data is in ${OUT_DIR}/"
