#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N gen_suppa_events
#$ -pe def_slot 1
#$ -l s_vmem=8G
#$ -l mem_req=8G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/suppa/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/suppa/

# ---------------------------------------------------------
# Track 6 (Salmon + SUPPA2), Step 1: generate local alternative-splicing
# events from the GENCODE annotation (-f ioe, one .ioe file per event type).
#
# Only reads the GTF - no dependency on read length/layout, so this is a
# straight organism-path port from katayama/kerschbamer (vM39, not vM34/v50).
# Run this once; nothing downstream needs it re-run unless the GTF changes.
#
# set -eo pipefail + OPENBLAS/OMP/MKL guards: the first real run of this
# track hit "OpenBLAS error: Memory allocation still failed after 10
# retries, giving up." from suppa.py itself (it uses numpy/pandas
# internally, not just the R steps elsewhere in this project that already
# had this guard) - and without set -e, the script kept going and exited 0
# with zero .ioe files actually written, only visible via the stderr log.
set -eo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate suppa_env

echo "Using SUPPA from Conda:"
suppa.py --version

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
GTF="${PROJECT_DIR}/03_references/gencode_annotation/gencode.vM39.annotation.gtf"
OUT_DIR="${PROJECT_DIR}/06_quantification/suppa_events"
mkdir -p "${OUT_DIR}"

echo "------------------------------------------------"
echo "Generating local AS events from ${GTF}..."
echo "------------------------------------------------"

suppa.py generateEvents \
    -i "${GTF}" \
    -o "${OUT_DIR}/gencode_events" \
    -f ioe \
    -e SE SS MX RI FL

echo "------------------------------------------------"
echo "Event files generated:"
ls -la "${OUT_DIR}"/*.ioe
echo "------------------------------------------------"

echo "Finish:"; date
