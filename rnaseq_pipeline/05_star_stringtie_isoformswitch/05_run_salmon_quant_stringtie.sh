#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_salmon_stringtie
#$ -pe def_slot 8
#$ -l s_vmem=8G
#$ -l mem_req=8G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/salmon_stringtie/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/salmon_stringtie/

# ---------------------------------------------------------
# Track 5, step 5: quantify every sample against the StringTie-merged Salmon
# index built in 04_generate_salmon_index_stringtie.sh. Cohort-independent -
# same reasoning as 01_run_stringtie_assemble.sh.
#
# Paired-end -1/-2 input (not -r <(zcat ...)), no --fldMean/--fldSD prior -
# same as ../01_data_prep/06_run_salmon_quant_gencode.sh.
#
# Submit as a task array over all 36 samples in coldata.csv, e.g.:
#   qsub -t 1-36 05_run_salmon_quant_stringtie.sh
# ---------------------------------------------------------

echo "Start Job ID: ${JOB_ID}, Task ID: ${SGE_TASK_ID}"; date

set -eo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate salmon_quant

echo "Using Salmon from Conda:"
salmon --version

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"

COLDATA="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139/coldata.csv"
INDEX_DIR="${PROJECT_DIR}/03_references/mouse_index_build/salmon_index_mouse_stringtie"
DATA_DIR="${PROJECT_DIR}/05_clean_data/fastp_trimmed"
OUT_DIR="${PROJECT_DIR}/06_quantification/salmon_quants_stringtie"

mkdir -p "${OUT_DIR}"

if [ ! -d "${INDEX_DIR}" ]; then
    echo "Salmon index not found at ${INDEX_DIR}. Did 04_generate_salmon_index_stringtie.sh finish? Exiting."
    exit 1
fi

SAMPLE=$(awk -F',' -v task="${SGE_TASK_ID}" 'NR == task + 1 {print $1}' "${COLDATA}")

if [ -z "$SAMPLE" ]; then
    echo "No sample found for Task ID ${SGE_TASK_ID} in coldata.csv. Exiting."
    exit 0
fi

FQ1="${DATA_DIR}/${SAMPLE}_1_trimmed.fq.gz"
FQ2="${DATA_DIR}/${SAMPLE}_2_trimmed.fq.gz"

echo "------------------------------------------------"
echo "Quantifying ONLY ${SAMPLE} against the StringTie-merged index..."
echo "------------------------------------------------"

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
