#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N gen_star_index
#$ -pe def_slot 8
#$ -l s_vmem=48G
#$ -l mem_req=48G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/star_index/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/star_index/

# ---------------------------------------------------------
# SHIROKANE UGE Script: Build STAR Genome Index (Mouse, GENCODE M39)
# ---------------------------------------------------------

set -eo pipefail

echo "Start:"; date

# 1. Load Modules
source ~/miniconda3/etc/profile.d/conda.sh
conda activate star_align

echo "Using STAR from Conda:"
STAR --version

# 2. Define Variables and Directories
GENCODE_VERSION="M39" # Keep in sync with 05_generate_salmon_index_gencode.sh

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
REF_DIR="${PROJECT_DIR}/03_references/gencode_annotation"
GENOME_FA="${REF_DIR}/GRCm39.primary_assembly.genome.fa"
GTF="${REF_DIR}/gencode.v${GENCODE_VERSION}.annotation.gtf"

mkdir -p "${REF_DIR}"

WORKDIR="${PROJECT_DIR}/03_references/mouse_index_build"
mkdir -p "${WORKDIR}"

echo "Step 1: Downloading GENCODE Genome FASTA / GTF (if not already present)..."
if [ ! -f "${GENOME_FA}" ]; then
    wget -qO "${GENOME_FA}.gz" "ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_${GENCODE_VERSION}/GRCm39.primary_assembly.genome.fa.gz"
    gunzip "${GENOME_FA}.gz"
else
    echo "Genome FASTA already exists at ${GENOME_FA}, skipping download."
fi

if [ ! -f "${GTF}" ]; then
    wget -qO "${GTF}.gz" "ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_${GENCODE_VERSION}/gencode.v${GENCODE_VERSION}.annotation.gtf.gz"
    gunzip "${GTF}.gz"
else
    echo "GTF already exists at ${GTF}, skipping download."
fi

# sjdbOverhang = maxread - 1 = 100bp reads - 1 = 99 (same PE 100bp NovaSeq
# 6000 chemistry as kerschbamer; katayama's 51bp single-end run used 50)
echo "Step 2: Building the STAR Genome Index..."
mkdir -p "${WORKDIR}/star_index_mouse_v${GENCODE_VERSION}"
STAR --runMode genomeGenerate \
     --genomeDir "${WORKDIR}/star_index_mouse_v${GENCODE_VERSION}" \
     --genomeFastaFiles "${GENOME_FA}" \
     --sjdbGTFfile "${GTF}" \
     --sjdbOverhang 99 \
     --runThreadN 8

echo "Index construction complete!"

echo "Finish:"; date
