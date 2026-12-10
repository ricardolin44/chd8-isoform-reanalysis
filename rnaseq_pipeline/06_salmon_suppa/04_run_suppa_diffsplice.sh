#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_suppa_diffsplice
#$ -pe def_slot 1
#$ -l s_vmem=8G
#$ -l mem_req=8G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/suppa/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/suppa/

# ---------------------------------------------------------
# Track 6, Step 4: differential splicing, Chd8_het vs WT, per stage x cohort.
# Run 03_run_suppa_psi.sh (all 3 stage tasks) first.
#
# -m classical: uses biological-replicate variance directly (true biological
#   replicates throughout this project's design, no Salmon --numBootstraps).
# -gc: gene-level p-value correction, consistent with rMATS/DESeq2/ISA.
# Condition order is (Chd8_het, WT) throughout, matching 01_run_rmats.sh and
# the DESeq2 gene-level contrasts (positive delta = up in mutant).
#
# Task array over 3 stages x 3 cohorts (all/male/female) = 9 combos, same
# indexing convention as ../04_star_rmats/01_run_rmats.sh - per user decision,
# both pooled and sex-split comparisons are wanted side by side. PSI/TPM for
# each combo are subset from the stage-level files Step 3 already computed
# (PSI itself doesn't need to be recomputed per cohort).
#
# Submit as a task array over all 9 (stage, cohort) combos:
#   qsub -t 1-9 04_run_suppa_diffsplice.sh
# ---------------------------------------------------------

set -euo pipefail

echo "Start Job ID: ${JOB_ID}, Task ID: ${SGE_TASK_ID}"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate suppa_env

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
COLDATA="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139/coldata.csv"
EVENTS_DIR="${PROJECT_DIR}/06_quantification/suppa_events"
PSI_DIR="${PROJECT_DIR}/06_quantification/suppa_psi"
OUT_DIR="${PROJECT_DIR}/07_downstream_analysis/suppa"

mkdir -p "${OUT_DIR}"

STAGES=($(tail -n +2 "${COLDATA}" | tr -d '\r' | cut -d',' -f5 | sort -u))
COHORTS=(all male female)
N_COHORTS=${#COHORTS[@]}

STAGE_IDX=$(( (SGE_TASK_ID - 1) / N_COHORTS ))
COHORT_IDX=$(( (SGE_TASK_ID - 1) % N_COHORTS ))
STAGE="${STAGES[$STAGE_IDX]}"
COHORT="${COHORTS[$COHORT_IDX]}"

if [ -z "${STAGE}" ]; then
    echo "No stage found for Task ID ${SGE_TASK_ID}. Exiting."
    exit 0
fi

SUFFIX=""
[ "${COHORT}" != "all" ] && SUFFIX="_${COHORT}"

echo "------------------------------------------------"
echo "Differential splicing for stage: ${STAGE}, cohort: ${COHORT} (Chd8_het vs WT)"
echo "------------------------------------------------"

STAGE_OUT="${OUT_DIR}/${STAGE}${SUFFIX}"
mkdir -p "${STAGE_OUT}"

STAGE_TPM="${PSI_DIR}/${STAGE}_tpm.tsv"

# Split this stage's TPM matrix into per-genotype TPM files, filtered by sex
# too when cohort != all.
python3 <<PYEOF
import pandas as pd

coldata = pd.read_csv("${COLDATA}")
stage_samples = coldata[coldata["stage"] == "${STAGE}"]
if "${COHORT}" != "all":
    stage_samples = stage_samples[stage_samples["sex"] == "${COHORT}"]

het_samples = stage_samples.loc[stage_samples["genotype"] == "Chd8_het", "sample_id"].tolist()
wt_samples  = stage_samples.loc[stage_samples["genotype"] == "WT", "sample_id"].tolist()

tpm = pd.read_csv("${STAGE_TPM}", sep="\t", index_col=0)

for name, cols in [("Chd8_het", het_samples), ("WT", wt_samples)]:
    subset = tpm[cols]
    with open("${STAGE_OUT}/tpm_" + name + ".tsv", "w") as f:
        f.write("\t".join(subset.columns) + "\n")
        subset.to_csv(f, sep="\t", header=False)

print(f"Chd8_het samples: {het_samples}")
print(f"WT samples: {wt_samples}")
PYEOF

for EVENT_TYPE in SE A5 A3 MX RI AF AL; do
    IOE_FILE="${EVENTS_DIR}/gencode_events_${EVENT_TYPE}_strict.ioe"
    PSI_FILE="${PSI_DIR}/${STAGE}_${EVENT_TYPE}.psi"

    if [ ! -f "${PSI_FILE}" ]; then
        echo "  ERROR: missing PSI file ${PSI_FILE} - did 03_run_suppa_psi.sh finish for ${STAGE}?" >&2
        exit 1
    fi

    python3 <<PYEOF
import pandas as pd

coldata = pd.read_csv("${COLDATA}")
stage_samples = coldata[coldata["stage"] == "${STAGE}"]
if "${COHORT}" != "all":
    stage_samples = stage_samples[stage_samples["sex"] == "${COHORT}"]

het_samples = stage_samples.loc[stage_samples["genotype"] == "Chd8_het", "sample_id"].tolist()
wt_samples  = stage_samples.loc[stage_samples["genotype"] == "WT", "sample_id"].tolist()

psi = pd.read_csv("${PSI_FILE}", sep="\t", index_col=0)

for name, cols in [("Chd8_het", het_samples), ("WT", wt_samples)]:
    subset = psi[cols]
    with open("${STAGE_OUT}/psi_" + name + "_${EVENT_TYPE}.psi", "w") as f:
        f.write("\t".join(subset.columns) + "\n")
        subset.to_csv(f, sep="\t", header=False)
PYEOF

    echo "  Running diffSplice for ${STAGE}/${COHORT} / ${EVENT_TYPE}..."
    suppa.py diffSplice \
        -m classical \
        -gc \
        -i "${IOE_FILE}" \
        -p "${STAGE_OUT}/psi_Chd8_het_${EVENT_TYPE}.psi" "${STAGE_OUT}/psi_WT_${EVENT_TYPE}.psi" \
        -e "${STAGE_OUT}/tpm_Chd8_het.tsv" "${STAGE_OUT}/tpm_WT.tsv" \
        -o "${STAGE_OUT}/${STAGE}${SUFFIX}_${EVENT_TYPE}_diffsplice"
done

echo "Finished diffSplice for ${STAGE} (${COHORT})."; date
