#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_hmmer_gencode
#$ -pe def_slot 8
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/pfam_gencode/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/pfam_gencode/

# ---------------------------------------------------------
# Track 3, step 3: Batch Pfam (HMMER) analysis (GENCODE-only track).
# Run 01_submit_isoformSwitchAnalyzeR_gencode_part1.sh first - it's the one that
# writes the AA FASTA this script reads (outputSequences = TRUE).
#
# PFAM_DB_DIR reuses katayama's already-built Pfam-A.hmm (+ hmmpress index) -
# same convention kerschbamer's own hmmer scripts already use. Pfam is a
# universal protein-domain database, not species-specific, so there's no
# reason to re-download/re-press a ~2.2GB DB per project.
#
# Skips folders that already have pfam_results.txt (deterministic given the
# same input FASTA) - avoids redundantly re-scanning combos unaffected by
# adding the new sexcov cohort (was unconditional until sexcov was added).
# ---------------------------------------------------------

echo "Start:"; date

# 1. Load Conda and Environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate hmmer_env

# 2. Define Directories (Absolute Paths)
PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
ISOFORM_DIR="${PROJECT_DIR}/07_downstream_analysis/isoform_switch_analyze_R_gencode"

PFAM_DB_DIR="/path/to/autism_isoform/katayama_chd8_isoform_analysis/03_references/pfam"

echo "Starting batch Pfam analysis using pfam_scan.pl (GENCODE track)..."

# 3. Loop through every stage x cohort folder
for FOLDER in "${ISOFORM_DIR}"/Isoform_Output_*; do

    STAGE_NAME=$(basename "${FOLDER}")

    # Find the amino acid fasta file safely (suppressing errors if it doesn't exist)
    INPUT_FILE=$(ls "${FOLDER}"/*_AA*.fasta 2>/dev/null | head -n 1)

    # Idempotency: skip if already processed (see header comment)
    if [ -f "${FOLDER}/pfam_results.txt" ]; then
        echo "Skipping ${STAGE_NAME} - pfam_results.txt already exists."
        continue
    fi

    # Safety Check: Skip if the file is missing or the variable is empty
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
