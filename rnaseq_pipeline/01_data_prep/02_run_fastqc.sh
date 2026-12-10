#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_fastqc
#$ -pe def_slot 8
#$ -l s_vmem=8G
#$ -l mem_req=8G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/fastqc/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/fastqc/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script for FastQC (raw, paired-end)
# ---------------------------------------------------------

# 1. Load Conda and Environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate salmon_quant

# 2. Define Directories
PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"

DATA_DIR="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139"
OUT_DIR="${PROJECT_DIR}/04_qc/fastqc_results"

mkdir -p "${OUT_DIR}"

echo "Starting FastQC analysis..."

# 3. Run FastQC
# -t 8 : 8 threads (72 fastq.gz files: 36 samples x R1/R2)
# -o   : output directory for HTML/ZIP reports
fastqc -t 8 -o "${OUT_DIR}" "${DATA_DIR}"/SRR*.fastq.gz

echo "FastQC complete! Check the ${OUT_DIR} folder."
