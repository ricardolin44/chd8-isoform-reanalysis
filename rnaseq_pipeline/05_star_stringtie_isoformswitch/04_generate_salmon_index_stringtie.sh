#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N gen_salmon_idx_stringtie
#$ -pe def_slot 8
#$ -l s_vmem=32G
#$ -l mem_req=32G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/salmon_stringtie/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/salmon_stringtie/

# ---------------------------------------------------------
# Track 5, step 4: Build a decoy-aware Salmon index from the StringTie-merged
# transcript FASTA (reference + novel transcripts), instead of GENCODE alone.
# Run 03_run_gffread_extract.sh first.
# ---------------------------------------------------------

set -eo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate salmon_quant

echo "Using Salmon from Conda:"
salmon --version

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"

TRANSCRIPTS_FA="${PROJECT_DIR}/06_quantification/stringtie_merged/stringtie_merged_transcripts.fa"
GENOME_FA="${PROJECT_DIR}/03_references/gencode_annotation/GRCm39.primary_assembly.genome.fa"

WORKDIR="${PROJECT_DIR}/03_references/mouse_index_build"
INDEX_DIR="${WORKDIR}/salmon_index_mouse_stringtie"

if [ ! -f "${TRANSCRIPTS_FA}" ]; then
    echo "Transcript FASTA not found at ${TRANSCRIPTS_FA}. Did 03_run_gffread_extract.sh finish? Exiting."
    exit 1
fi

mkdir -p "${WORKDIR}"
cd "${WORKDIR}"

echo "Step 1: Extracting decoy sequence names from the genome..."
grep "^>" "${GENOME_FA}" | cut -d " " -f 1 | sed 's/>//g' > decoys_stringtie.txt

echo "Step 2: Creating the gentrome..."
cat "${TRANSCRIPTS_FA}" "${GENOME_FA}" > gentrome_stringtie.fa

echo "Step 3: Building the Salmon index..."
# k=31 (Salmon's standard default): these are 100bp paired-end reads, not
# katayama's 51bp single-end reads that needed the k=23 workaround - same
# reasoning as ../01_data_prep/05_generate_salmon_index_gencode.sh.
salmon index -t gentrome_stringtie.fa \
             -d decoys_stringtie.txt \
             -p 8 \
             -k 31 \
             --keepDuplicates \
             -i "${INDEX_DIR}"

echo "Index construction complete -> ${INDEX_DIR}"

rm gentrome_stringtie.fa
