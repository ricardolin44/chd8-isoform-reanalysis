#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_hmmer_stringtie
#$ -pe def_slot 8
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/pfam_stringtie/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/pfam_stringtie/

# ---------------------------------------------------------
# Track 5, step 8: Batch Pfam (HMMER) analysis (StringTie-merged track).
# Run 06_submit_isoformSwitchAnalyzeR_stringtie_part1.sh first - it's the one
# that writes the AA FASTA this script reads (outputSequences = TRUE).
#
# PFAM_DB_DIR reuses katayama's already-built Pfam-A.hmm, same as
# ../03_salmon_gencode_isoformswitch/03_run_hmmer_analysis_gencode.sh.
# ---------------------------------------------------------

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate hmmer_env

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
ISOFORM_DIR="${PROJECT_DIR}/07_downstream_analysis/isoform_switch_analyze_R_stringtie"

PFAM_DB_DIR="/path/to/autism_isoform/katayama_chd8_isoform_analysis/03_references/pfam"

echo "Starting batch Pfam analysis using pfam_scan.pl (StringTie track)..."

for FOLDER in "${ISOFORM_DIR}"/Isoform_Output_*; do

    STAGE_NAME=$(basename "${FOLDER}")
    INPUT_FILE=$(ls "${FOLDER}"/*_AA*.fasta 2>/dev/null | head -n 1)

    if [ -n "${INPUT_FILE}" ] && [ -f "${INPUT_FILE}" ]; then
        echo "------------------------------------------------"
        echo "Running Pfam on ${STAGE_NAME}..."
        echo "------------------------------------------------"

        pfam_scan.pl \
          -fasta "${INPUT_FILE}" \
          -dir "${PFAM_DB_DIR}" \
          -outfile "${FOLDER}/pfam_results.txt" \
          -cpu 8

        echo "Finished ${STAGE_NAME}!"
    else
        echo "Skipping ${STAGE_NAME} - No amino acid FASTA file found."
    fi
done

echo "All Pfam scans complete!"

echo "End:"; date
