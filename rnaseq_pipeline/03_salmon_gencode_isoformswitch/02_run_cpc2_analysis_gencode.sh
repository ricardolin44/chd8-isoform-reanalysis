#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_cpc2_gencode
#$ -pe def_slot 4
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/cpc2_gencode/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/cpc2_gencode/

# ---------------------------------------------------------
# Track 3, step 2: Batch CPC2 coding-potential analysis (GENCODE-only track).
# Run 01_submit_isoformSwitchAnalyzeR_gencode_part1.sh first - it's the one that
# writes the nt FASTA this script reads (outputSequences = TRUE).
#
# Glob loop from katayama/kerschbamer: Part 1 already writes one
# Isoform_Output_<stage>[_<cohort>] folder per stage x cohort combo, so this
# picks up every combo (3 stages x all/male/female/sexcov) in a single run.
#
# Skips folders that already have cpc2_results.txt: CPC2 is deterministic
# given the same input FASTA, so a prior run's output is still valid, and
# skipping avoids redundantly re-running it for combos unaffected by adding
# the new sexcov cohort (was unconditional until the sexcov cohort was added).
# ---------------------------------------------------------

echo "Start:"; date

# 1. Load Conda and Environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate cpc2_env

# 2. Define Directories (Absolute Paths)
PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
ISOFORM_DIR="${PROJECT_DIR}/07_downstream_analysis/isoform_switch_analyze_R_gencode"

# CPC2 is a shared standalone tool install, reused across all projects
CPC2_SCRIPT="$HOME/tools/CPC2_standalone-1.0.1/bin/CPC2.py"

echo "Starting batch CPC2 analysis (GENCODE track)..."

# 3. Loop through every stage x cohort folder
for FOLDER in "${ISOFORM_DIR}"/Isoform_Output_*; do

    STAGE_NAME=$(basename "${FOLDER}")
    FASTA_FILE="${FOLDER}/isoformSwitchAnalyzeR_isoform_nt.fasta"

    # Safety Check: Skip the folder if Part 1 didn't generate a FASTA file here
    if [ ! -f "${FASTA_FILE}" ]; then
        echo "Skipping ${STAGE_NAME} - No FASTA file found."
        continue
    fi

    # Idempotency: skip if already processed (see header comment)
    if [ -f "${FOLDER}/cpc2_results.txt" ]; then
        echo "Skipping ${STAGE_NAME} - cpc2_results.txt already exists."
        continue
    fi

    echo "------------------------------------------------"
    echo "Running CPC2 on ${STAGE_NAME}..."
    echo "------------------------------------------------"

    # Note: CPC2 automatically appends '.txt' to the output name.
    python3 "${CPC2_SCRIPT}" \
      -i "${FASTA_FILE}" \
      -o "${FOLDER}/cpc2_results"

    echo "Finished ${STAGE_NAME}!"

done

echo "All CPC2 analyses complete!"

echo "End:"; date
