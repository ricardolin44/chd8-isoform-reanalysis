#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N cotney_fastp_trim
#$ -pe def_slot 2
#$ -l s_vmem=4G
#$ -l mem_req=4G
#$ -t 1-4
#$ -o /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/peak_calling/
#$ -e /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/peak_calling/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script: fastp trim, 4 single-end mouse E17.5 cortex
# Chd8 ChIP-seq runs (76bp, Illumina HiSeq2500/2000, no polyG issue since
# this is a 4-channel HiSeq not NovaSeq/NextSeq - no --trim_poly_g).
# ---------------------------------------------------------

set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate salmon_quant   # fastp lives here (same as *_chd8_isoform_analysis convention)

PROJECT_DIR="/path/to/autism_isoform/cotney_chd8_chipseq_analysis"
RAW_DIR="${PROJECT_DIR}/00_raw_data/ena/PRJNA246355"
OUT_DIR="${PROJECT_DIR}/05_clean_data/fastp_trimmed"
MANIFEST="${RAW_DIR}/mouse_chipseq_manifest.csv"

mkdir -p "${OUT_DIR}"

RUN=$(tail -n +2 "${MANIFEST}" | sed -n "${SGE_TASK_ID}p" | cut -d',' -f1)

fastp \
    -i "${RAW_DIR}/${RUN}.fastq.gz" \
    -o "${OUT_DIR}/${RUN}_trimmed.fastq.gz" \
    --length_required 30 \
    --json "${OUT_DIR}/${RUN}_fastp.json" \
    --html "${OUT_DIR}/${RUN}_fastp.html"

# set -e proved unreachable across a conda-activate/PATH failure in this
# environment (previous run: conda+fastp both silently "command not
# found" yet the script still printed success and exited 0) - verify the
# output file actually exists and is non-empty explicitly rather than
# trusting set -e alone.
OUTFILE="${OUT_DIR}/${RUN}_trimmed.fastq.gz"
if [ ! -s "${OUTFILE}" ]; then
    echo "ERROR: ${OUTFILE} missing or empty after fastp - trim failed" >&2
    exit 1
fi

echo "fastp trim complete for ${RUN}"
