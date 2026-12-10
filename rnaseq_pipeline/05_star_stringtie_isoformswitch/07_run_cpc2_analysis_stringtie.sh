#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_cpc2_stringtie
#$ -pe def_slot 4
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/cpc2_stringtie/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/cpc2_stringtie/

# ---------------------------------------------------------
# Track 5, step 7: Batch CPC2 coding-potential analysis (StringTie-merged track).
# Run 06_submit_isoformSwitchAnalyzeR_stringtie_part1.sh first - it's the one
# that writes the nt FASTA this script reads (outputSequences = TRUE).
#
# Unmodified glob loop - picks up all 9 stage x cohort folders in one run.
# ---------------------------------------------------------

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate cpc2_env

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
ISOFORM_DIR="${PROJECT_DIR}/07_downstream_analysis/isoform_switch_analyze_R_stringtie"

CPC2_SCRIPT="$HOME/tools/CPC2_standalone-1.0.1/bin/CPC2.py"

echo "Starting batch CPC2 analysis (StringTie track)..."

for FOLDER in "${ISOFORM_DIR}"/Isoform_Output_*; do

    STAGE_NAME=$(basename "${FOLDER}")
    FASTA_FILE="${FOLDER}/isoformSwitchAnalyzeR_isoform_nt.fasta"

    if [ ! -f "${FASTA_FILE}" ]; then
        echo "Skipping ${STAGE_NAME} - No FASTA file found."
        continue
    fi

    echo "------------------------------------------------"
    echo "Running CPC2 on ${STAGE_NAME}..."
    echo "------------------------------------------------"

    python3 "${CPC2_SCRIPT}" \
      -i "${FASTA_FILE}" \
      -o "${FOLDER}/cpc2_results"

    echo "Finished ${STAGE_NAME}!"

done

echo "All CPC2 analyses complete!"

echo "End:"; date
