#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_salmon_gencode
#$ -pe def_slot 8
#$ -l s_vmem=4G
#$ -l mem_req=4G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/salmon_gencode/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/salmon_gencode/

# ---------------------------------------------------------
# Quantify every sample against the GENCODE-only Salmon index.
# Run 05_generate_salmon_index_gencode.sh first.
#
# Submit as a task array over all 36 samples in coldata.csv, e.g.:
#   qsub -t 1-36 06_run_salmon_quant_gencode.sh
# ---------------------------------------------------------

echo "Start Job ID: ${JOB_ID}, Task ID: ${SGE_TASK_ID}"; date

# 1. Load Salmon
source ~/miniconda3/etc/profile.d/conda.sh
conda activate salmon_quant

echo "Using Salmon from Conda:"
salmon --version

# 2. Define Variables (Using Absolute Paths)
PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"

COLDATA="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139/coldata.csv"
INDEX_DIR="${PROJECT_DIR}/03_references/mouse_index_build/salmon_index_mouse_vM39"
DATA_DIR="${PROJECT_DIR}/05_clean_data/fastp_trimmed"
OUT_DIR="${PROJECT_DIR}/06_quantification/salmon_quants"

mkdir -p "${OUT_DIR}"

# 3. The Array Magic: Read directly from coldata.csv
SAMPLE=$(awk -F',' -v task="${SGE_TASK_ID}" 'NR == task + 1 {print $1}' "${COLDATA}")

# Safety net: If the variable is empty, exit cleanly
if [ -z "$SAMPLE" ]; then
    echo "No sample found for Task ID ${SGE_TASK_ID} in coldata.csv. Exiting."
    exit 0
fi

FQ1="${DATA_DIR}/${SAMPLE}_1_trimmed.fq.gz"
FQ2="${DATA_DIR}/${SAMPLE}_2_trimmed.fq.gz"

echo "------------------------------------------------"
echo "Quantifying ONLY ${SAMPLE}..."
echo "------------------------------------------------"

# 4. Run Salmon for Paired-End Reads with Bias Correction
# -1/-2 (paired mode), no fldMean/fldSD - salmon estimates the fragment
# length distribution empirically from true pairs (same as kerschbamer;
# unlike katayama's single-end run, which needed a fixed prior).
salmon quant -i "${INDEX_DIR}" \
             -l A \
             -1 "${FQ1}" \
             -2 "${FQ2}" \
             -p 8 \
             --validateMappings \
             --gcBias \
             --seqBias \
             -o "${OUT_DIR}/${SAMPLE}"

echo "Finished ${SAMPLE}."; date
