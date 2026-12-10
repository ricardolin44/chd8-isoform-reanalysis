#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N download_yim_chd8
#$ -pe def_slot 1
#$ -l s_vmem=4G
#$ -l mem_req=4G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/raw_data/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/raw_data/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script: Bulk RNA-seq download (ENA)
# GSE273270 / BioProject PRJNA1141139
# Yim et al. 2025, Cell Genomics - "Cell-type-specific
# dysregulation of gene expression due to Chd8 haploinsufficiency
# during mouse cortical development"
# 36 bulk RNA-seq samples: WT vs Chd8+/- x E12.5/E17.5/P25 x
# male/female x 3 reps, dorsal telencephalon (embryonic) /
# neocortex (P25), mouse, paired-end 100bp (KAPA mRNA HyperPrep,
# NovaSeq 6000). This GSE also has separate scRNA-seq
# (GSE273271) and snRNA-seq (GSE273765) series - out of scope
# here, only the bulk track is pulled.
# ENA mirrors SRA as plain paired fastq.gz, so no sra-tools/
# fasterq-dump round-trip is needed.
# ---------------------------------------------------------

set -eo pipefail

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
OUT_DIR="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139"
COLDATA="${OUT_DIR}/coldata.csv"

MAX_RETRIES=5
RETRY_DELAY=30

# ENA FTP occasionally drops/refuses the next connection right after a large
# transfer finishes (seen after SRR30015345_1: R2 failed instantly with
# wget exit 8 "server issued an error response"). -nv (instead of -q) keeps
# the progress bar via --show-progress but still lets wget's own error text
# reach the .e log, so failures are diagnosable instead of silent.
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

# coldata.csv columns: sample_id,gsm,title,condition,stage,genotype,sex,replicate,fastq_1,fastq_2
# tr -d '\r' guards against CRLF line endings (e.g. from an Excel-edited CSV):
# a stray \r otherwise sticks to fastq_2 (the last field) and gets baked into
# the FTP URL, so the server 404s on every _2 download while _1 succeeds.
tail -n +2 "${COLDATA}" | tr -d '\r' | while IFS=',' read -r SAMPLE GSM TITLE CONDITION STAGE GENOTYPE SEX REP FQ1 FQ2; do
    echo "------------------------------------------------"
    echo "Downloading ${SAMPLE} (${TITLE})..."
    echo "------------------------------------------------"

    download_with_retry "${FQ1}" "${SAMPLE}_1.fastq.gz"
    download_with_retry "${FQ2}" "${SAMPLE}_2.fastq.gz"
done

echo "All 36 samples (72 fastq.gz files) successfully downloaded!"
