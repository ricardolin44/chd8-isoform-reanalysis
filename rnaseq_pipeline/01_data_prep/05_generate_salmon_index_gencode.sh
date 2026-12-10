#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N gen_salmon_idx_gencode
#$ -pe def_slot 8
#$ -l s_vmem=32G
#$ -l mem_req=32G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/mouse_index_build/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/mouse_index_build/

# ---------------------------------------------------------
# SHIROKANE UGE Script: Build Decoy-Aware Salmon Index (Mouse, GENCODE M39)
#
# Derives the transcript FASTA directly from this project's own GTF + genome
# FASTA via gffread instead of separately downloading a transcripts.fa.gz -
# guarantees the transcript set matches the annotation by construction
# (kerschbamer_chd8_isoform_analysis hit a 26k-transcript mismatch from two
# independently-downloaded GENCODE files under the old approach).
#
# NOTE: this depends on 07_generate_star_index_mouse.sh having already
# downloaded GTF/GENOME_FA into 03_references/gencode_annotation/ (that
# script owns the actual download-if-missing logic) - must be submitted
# after 07 completes, not purely in numeric script order.
# ---------------------------------------------------------

set -eo pipefail

# 1. Load Modules
source ~/miniconda3/etc/profile.d/conda.sh
conda activate gffread_env

echo "Using gffread from Conda:"
gffread --version

# 2. Define Variables and Directories
GENCODE_VERSION="M39" # Keep in sync with 07_generate_star_index_mouse.sh

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
WORKDIR="${PROJECT_DIR}/03_references/mouse_index_build"
GTF="${PROJECT_DIR}/03_references/gencode_annotation/gencode.v${GENCODE_VERSION}.annotation.gtf"
GENOME_FA="${PROJECT_DIR}/03_references/gencode_annotation/GRCm39.primary_assembly.genome.fa"
mkdir -p "${WORKDIR}"
cd "${WORKDIR}"

echo "Step 1: Extracting transcript FASTA directly from ${GTF}..."
gffread -w transcriptome.fa -g "${GENOME_FA}" "${GTF}"

echo "Step 2: Extracting Decoy Sequence Names..."
grep "^>" "${GENOME_FA}" | cut -d " " -f 1 | sed 's/>//g' > decoys.txt

echo "Step 3: Creating the Gentrome..."
# IMPORTANT: The transcriptome MUST come first in the file!
cat transcriptome.fa "${GENOME_FA}" > gentrome.fa

echo "Step 4: Building the Salmon Index..."
# k=31 (Salmon's standard default) rather than the k=23 katayama used: that
# was a workaround for 51bp single-end reads. These are 100bp paired-end
# reads (same chemistry as kerschbamer), comfortably long enough for the
# standard, more specific k=31.
conda activate salmon_quant
echo "Using Salmon from Conda:"
salmon --version

salmon index -t gentrome.fa \
             -d decoys.txt \
             -p 8 \
             -k 31 \
             --keepDuplicates \
             -i salmon_index_mouse_v${GENCODE_VERSION}

echo "Index construction complete!"

# Optional: Clean up large intermediate files to save disk space
# (transcriptome.fa kept, not deleted - it's the authoritative GTF-matched
# transcript FASTA for downstream isoform-switch analysis, same convention
# as kerschbamer)
mv transcriptome.fa "${PROJECT_DIR}/03_references/gencode_annotation/gencode.v${GENCODE_VERSION}.transcripts.fa"
rm gentrome.fa decoys.txt
