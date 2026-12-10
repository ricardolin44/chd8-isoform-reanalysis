#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N cotney_bowtie2_index
#$ -pe def_slot 8
#$ -l s_vmem=6G
#$ -l mem_req=6G
#$ -o /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/peak_calling/
#$ -e /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/peak_calling/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script: bowtie2 index for mouse ChIP-seq alignment
#
# Reuses the GRCm39 primary-assembly genome fasta already downloaded for
# yim_chd8_isoform_analysis's STAR/Salmon indices (same genome build, no
# need to re-fetch) - Cotney's own paper aligned to mm9 with Bowtie, but
# we deliberately realign to the current GRCm39/vM39 build instead of
# reproducing mm9: peak-to-gene assignment here is done by gene SYMBOL via
# the current GENCODE vM39 GTF, so genome-build coordinate compatibility
# with Cotney's original mm9 peaks is irrelevant - only gene identity
# needs to match, which is robust across builds for the vast majority of
# genes. bowtie2 (not the original paper's bowtie1) is used as the modern,
# essentially-equivalent standard for ChIP-seq short-read alignment.
# ---------------------------------------------------------

set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate chipseq_env

YIM_REF="/path/to/autism_isoform/yim_chd8_isoform_analysis/03_references/gencode_annotation/GRCm39.primary_assembly.genome.fa"
OUT_PREFIX="/path/to/autism_isoform/cotney_chd8_chipseq_analysis/03_references/mouse_index_build_vM39/bowtie2_index_mouse_vM39/GRCm39"

bowtie2-build --threads 8 "${YIM_REF}" "${OUT_PREFIX}"

echo "bowtie2 index build complete: ${OUT_PREFIX}"
