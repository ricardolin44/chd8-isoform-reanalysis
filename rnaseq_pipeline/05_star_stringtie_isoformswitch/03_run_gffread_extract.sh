#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N gffread_extract
#$ -pe def_slot 2
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/gffread/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/gffread/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script for gffread (Stage 4: extract transcript FASTA)
# Run 02_run_stringtie_merge.sh first.
#
# Pulls spliced transcript sequences out of the genome using the merged
# StringTie annotation (reference + any novel transcripts).
# ---------------------------------------------------------

echo "Start Job ID: ${JOB_ID}"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate gffread_env

echo "Using gffread from Conda:"
gffread --version

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"

GENOME_FA="${PROJECT_DIR}/03_references/gencode_annotation/GRCm39.primary_assembly.genome.fa"
MERGED_GTF="${PROJECT_DIR}/06_quantification/stringtie_merged/stringtie_merged.gtf"
OUT_DIR="${PROJECT_DIR}/06_quantification/stringtie_merged"

if [ ! -f "${MERGED_GTF}" ]; then
    echo "Merged GTF not found at ${MERGED_GTF}. Did 02_run_stringtie_merge.sh finish? Exiting."
    exit 1
fi

mkdir -p "${OUT_DIR}"

echo "------------------------------------------------"
echo "Extracting transcript FASTA from ${MERGED_GTF}..."
echo "------------------------------------------------"

gffread -w "${OUT_DIR}/stringtie_merged_transcripts.fa" \
    -g "${GENOME_FA}" \
    "${MERGED_GTF}"

echo "Finished -> ${OUT_DIR}/stringtie_merged_transcripts.fa"; date
