#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N stringtie_merge
#$ -pe def_slot 4
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/stringtie/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/stringtie/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script for StringTie (Stage 2: merge)
# Run 01_run_stringtie_assemble.sh (all 36 tasks) first.
#
# Merges every sample's per-sample GTF from Stage 1 into one non-redundant
# transcript annotation, shared by all downstream cohorts (all/male/female) -
# the merge itself never needs to be aware of the comparison split.
# ---------------------------------------------------------

echo "Start Job ID: ${JOB_ID}"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate stringtie_env

echo "Using StringTie from Conda:"
stringtie --version

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"

GTF="${PROJECT_DIR}/03_references/gencode_annotation/gencode.vM39.annotation.gtf"
ASSEMBLY_DIR="${PROJECT_DIR}/06_quantification/stringtie_assembly"
OUT_DIR="${PROJECT_DIR}/06_quantification/stringtie_merged"

mkdir -p "${OUT_DIR}"

GTF_LIST="${OUT_DIR}/gtf_list.txt"
ls "${ASSEMBLY_DIR}"/*.gtf > "${GTF_LIST}"

NR_GTFS=$(wc -l < "${GTF_LIST}")
echo "Merging ${NR_GTFS} sample GTFs from ${ASSEMBLY_DIR}..."

if [ "${NR_GTFS}" -eq 0 ]; then
    echo "No per-sample GTFs found in ${ASSEMBLY_DIR}. Did 01_run_stringtie_assemble.sh finish? Exiting."
    exit 1
fi

stringtie --merge \
    -G "${GTF}" \
    -o "${OUT_DIR}/stringtie_merged.gtf" \
    "${GTF_LIST}"

echo "Finished merge -> ${OUT_DIR}/stringtie_merged.gtf"; date
