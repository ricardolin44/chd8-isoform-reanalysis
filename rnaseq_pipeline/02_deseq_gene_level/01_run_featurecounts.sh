#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_featurecounts
#$ -pe def_slot 6
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/featurecounts/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/featurecounts/

# ---------------------------------------------------------
# Gene-level count matrix via featureCounts, matching Yim et al. 2025
# Cell Genomics methods exactly:
#   featureCounts -p --countReadPairs -s 2 -T 6 -a gencode.vM39.annotation.gtf
#                 -t exon -g gene_id -o featurecount.txt <BAM_files>
# (-s 2 = reverse-stranded: KAPA mRNA HyperPrep is a dUTP-style stranded kit,
#  same ISR/fr-firststrand convention already confirmed for this project
#  family's rMATS --libType work.)
#
# Run 08_run_star_align.sh (all 36 tasks) first - reads STAR's sorted BAMs
# directly, no separate SAM->BAM conversion needed since 08 already outputs
# --outSAMtype BAM SortedByCoordinate.
#
# featureCounts itself isn't in any of this project's usual conda envs -
# only found in BasicNGS.
# ---------------------------------------------------------

set -eo pipefail

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate BasicNGS

echo "Using featureCounts from Conda:"
featureCounts -v 2>&1 | head -1

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"
COLDATA="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139/coldata.csv"
GTF="${PROJECT_DIR}/03_references/gencode_annotation/gencode.vM39.annotation.gtf"
BAM_DIR="${PROJECT_DIR}/06_quantification/star_align"
OUT_DIR="${PROJECT_DIR}/06_quantification/featurecounts"

mkdir -p "${OUT_DIR}"

# Build the BAM file list in coldata.csv sample order (not filesystem glob
# order) so the featureCounts output column order is predictable; the DESeq2
# notebook still re-matches columns to coldata$sample_id defensively rather
# than trusting this order blindly.
BAMS=()
while IFS=',' read -r SAMPLE _; do
    BAM="${BAM_DIR}/${SAMPLE}/Aligned.sortedByCoord.out.bam"
    if [ ! -f "${BAM}" ]; then
        echo "ERROR: missing BAM for ${SAMPLE}: ${BAM}" >&2
        exit 1
    fi
    BAMS+=("${BAM}")
done < <(tail -n +2 "${COLDATA}" | tr -d '\r' | cut -d',' -f1)

echo "Found ${#BAMS[@]} BAM files."

featureCounts \
    -p --countReadPairs \
    -s 2 \
    -T 6 \
    -a "${GTF}" \
    -t exon \
    -g gene_id \
    -o "${OUT_DIR}/featurecount.txt" \
    "${BAMS[@]}"

echo "featureCounts complete! Output: ${OUT_DIR}/featurecount.txt"
echo "Finish:"; date
