#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N download_cotney_chipseq
#$ -pe def_slot 1
#$ -l s_vmem=4G
#$ -l mem_req=4G
#$ -o /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/raw_data/
#$ -e /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/raw_data/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script: CHD8 ChIP-seq download (ENA)
# GSE57369 / BioProject PRJNA246355 / SRP041738
# Cotney et al. 2015, Nat Commun - "The chromatin modifier CHD8
# targets autism risk genes during human neurodevelopment"
#
# This pulls only the subset of GSE57369 with raw reads actually in
# SRA: 4 anti-Chd8 ChIP-seq GSMs (2x human NSC + 2x mouse E17.5
# cortex, frontal/occipital), single-end, Illumina HiSeq 2500,
# 9 SRA runs total (some GSMs were split across multiple runs -
# resequencing lanes of the same ChIP, not biological replicates).
# The series' other 8 ChIP-seq GSMs (human P5 midfetal brain, 2
# individuals x 4 regions) have NO raw fastq in SRA - GEO states
# "No raw data are provided for human samples (GSM1381214-GSM1381221)
# due to patient confidentiality issue", only anonymized aligned
# BAM/bigWig/peak-bed are available - see
# 02_download_cotney_human_processed.sh for those instead.
# Also out of scope here: 14 hNSC RNA-seq knockdown samples bundled
# in the same GSE (GSM1381226-1381239) - not ChIP-seq, not requested.
#
# No Input/IgG control GSM is deposited anywhere in this series
# despite the overall design mentioning "appropriate Input control" -
# flag this if peak calling is done later, since MACS2 etc. normally
# need a matched input track.
#
# ENA mirrors SRA as plain single-end fastq.gz, so no sra-tools
# round-trip needed (same convention as the *_chd8_isoform_analysis
# projects).
# ---------------------------------------------------------

set -eo pipefail

PROJECT_DIR="/path/to/autism_isoform/cotney_chd8_chipseq_analysis"
OUT_DIR="${PROJECT_DIR}/00_raw_data/ena/PRJNA246355"
COLDATA="${OUT_DIR}/coldata.csv"

MAX_RETRIES=5
RETRY_DELAY=30

download_with_retry() {
    local url="$1"
    local outfile="$2"
    local attempt=1
    while [ "${attempt}" -le "${MAX_RETRIES}" ]; do
        if wget -c -nv --show-progress "ftp://${url}" -O "${outfile}"; then
            return 0
        fi
        echo "wget failed for ${url} (attempt ${attempt}/${MAX_RETRIES}), retrying in ${RETRY_DELAY}s..." >&2
        sleep "${RETRY_DELAY}"
        attempt=$((attempt + 1))
    done
    echo "ERROR: failed to download ${url} after ${MAX_RETRIES} attempts" >&2
    return 1
}

mkdir -p "${OUT_DIR}"
cd "${OUT_DIR}"

echo "Starting batch download from ENA..."

# coldata.csv columns: run_accession,gsm,title,organism,tissue,antibody,run_index,n_runs,fastq_ftp
tail -n +2 "${COLDATA}" | tr -d '\r' | while IFS=',' read -r RUN GSM TITLE ORGANISM TISSUE AB IDX NRUNS FQ; do
    echo "------------------------------------------------"
    echo "Downloading ${RUN} (${TITLE}, ${ORGANISM}, run ${IDX}/${NRUNS})..."
    echo "------------------------------------------------"

    download_with_retry "${FQ}" "${RUN}.fastq.gz"
done

echo "All 9 SRA runs (single-end fastq.gz, 4 ChIP-seq GSMs) successfully downloaded!"
