#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_suppa_psi
#$ -pe def_slot 1
#$ -l s_vmem=8G
#$ -l mem_req=8G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/suppa/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/suppa/

# ---------------------------------------------------------
# Track 6, Step 3: compute per-event PSI values per developmental stage.
# Run 01_generate_suppa_events.sh and 02_run_build_tpm_matrix.sh first.
#
# PSI is computed once per stage across all 12 samples for that stage (both
# genotypes AND both sexes together) - PSI is a per-sample-column calculation
# independent of which other samples share the file, same reasoning as
# katayama's version. Cohort (all/male/female) splitting only happens at
# Step 4 (diffSplice), which subsets this stage's PSI/TPM by genotype and,
# for the split cohorts, by sex too - so this step itself only needs a
# 3-stage array, not a 9-combo one.
#
# Submit as a task array over the 3 stages in coldata.csv, e.g.:
#   qsub -t 1-3 03_run_suppa_psi.sh
# ---------------------------------------------------------

set -euo pipefail

echo "Start Job ID: ${JOB_ID}, Task ID: ${SGE_TASK_ID}"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate suppa_env

# See katayama's version of this script for why: without this, OpenBLAS grabs
# threads across every core it can see rather than respecting this task's
# single SGE slot, causing allocation failures when multiple array tasks
# land on the same host.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "Using SUPPA from Conda:"
suppa.py --version

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
COLDATA="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139/coldata.csv"
EVENTS_DIR="${PROJECT_DIR}/06_quantification/suppa_events"
TPM_MATRIX="${PROJECT_DIR}/06_quantification/suppa_tpm/gencode_tpm_matrix.tsv"
OUT_DIR="${PROJECT_DIR}/06_quantification/suppa_psi"

mkdir -p "${OUT_DIR}"

# coldata.csv columns: sample_id,gsm,title,condition,stage,genotype,sex,replicate,fastq_1,fastq_2
STAGE=$(tail -n +2 "${COLDATA}" | tr -d '\r' | cut -d',' -f5 | sort -u | sed -n "${SGE_TASK_ID}p")

if [ -z "$STAGE" ]; then
    echo "No stage found for Task ID ${SGE_TASK_ID} in coldata.csv. Exiting."
    exit 0
fi

echo "------------------------------------------------"
echo "Computing PSI for stage: ${STAGE}"
echo "------------------------------------------------"

STAGE_TPM="${OUT_DIR}/${STAGE}_tpm.tsv"

python3 <<PYEOF
import pandas as pd

coldata = pd.read_csv("${COLDATA}")
samples = coldata.loc[coldata["stage"] == "${STAGE}", "sample_id"].tolist()

tpm = pd.read_csv("${TPM_MATRIX}", sep="\t", index_col=0)
tpm = tpm[samples]
with open("${STAGE_TPM}", "w") as f:
    f.write("\t".join(tpm.columns) + "\n")
    tpm.to_csv(f, sep="\t", header=False)
print(f"Wrote {len(tpm)} transcripts x {len(samples)} samples ({samples}) -> ${STAGE_TPM}")
PYEOF

for EVENT_TYPE in SE A5 A3 MX RI AF AL; do
    IOE_FILE="${EVENTS_DIR}/gencode_events_${EVENT_TYPE}_strict.ioe"

    echo "  Running psiPerEvent for ${STAGE} / ${EVENT_TYPE}..."
    suppa.py psiPerEvent \
        -i "${IOE_FILE}" \
        -e "${STAGE_TPM}" \
        -o "${OUT_DIR}/${STAGE}_${EVENT_TYPE}"
done

echo "Finished PSI computation for ${STAGE}."; date
