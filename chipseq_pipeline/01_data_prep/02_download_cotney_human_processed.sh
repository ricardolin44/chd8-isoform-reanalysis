#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N download_cotney_human_processed
#$ -pe def_slot 1
#$ -l s_vmem=2G
#$ -l mem_req=2G
#$ -o /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/raw_data/
#$ -e /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/raw_data/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script: Cotney human midfetal brain CHD8 ChIP-seq
# (processed files only)
# GSE57369, GSM1381214-GSM1381221 - human P5 brain (2 individuals x 4
# regions: cerebellum, dorsolateral frontal cortex, striatum, primary
# visual cortex), anti-Chd8 ChIP-seq.
#
# No raw fastq exists in SRA for these 8 samples (GEO: "No raw data
# are provided for human samples...due to patient confidentiality
# issue"). GEO instead hosts anonymized aligned BAM (sequence-stripped
# per that note, coordinates only), a bigWig signal track, and a
# MACS-style enriched-regions (peaks) bed.gz per sample directly on
# its own FTP - fetched here via plain wget, not ENA/sra-tools.
# ---------------------------------------------------------

set -eo pipefail

PROJECT_DIR="/path/to/autism_isoform/cotney_chd8_chipseq_analysis"
OUT_DIR="${PROJECT_DIR}/00_raw_data/geo_processed/human_midfetal_brain"
MANIFEST="${OUT_DIR}/file_manifest.txt"

MAX_RETRIES=5
RETRY_DELAY=30

download_with_retry() {
    local url="$1"
    local outfile="$2"
    local attempt=1
    while [ "${attempt}" -le "${MAX_RETRIES}" ]; do
        if wget -c -nv --show-progress "${url}" -O "${outfile}"; then
            return 0
        fi
        echo "wget failed for ${url} (attempt ${attempt}/${MAX_RETRIES}), retrying in ${RETRY_DELAY}s..." >&2
        sleep "${RETRY_DELAY}"
        attempt=$((attempt + 1))
    done
    echo "ERROR: failed to download ${url} after ${MAX_RETRIES} attempts" >&2
    return 1
}

cd "${OUT_DIR}"

echo "Starting batch download of processed human ChIP-seq files from GEO..."

while IFS= read -r URL; do
    URL=$(printf '%s' "${URL}" | tr -d '\r')
    [ -z "${URL}" ] && continue
    OUTFILE=$(basename "${URL}")
    echo "------------------------------------------------"
    echo "Downloading ${OUTFILE}..."
    echo "------------------------------------------------"
    download_with_retry "${URL}" "${OUTFILE}"
    if [ ! -s "${OUTFILE}" ]; then
        echo "ERROR: ${OUTFILE} missing or empty after download_with_retry" >&2
        exit 1
    fi
done < "${MANIFEST}"

echo "All 24 processed files (8 samples x aligned.bam/.bw/EnrichedRegions.bed.gz) successfully downloaded!"
