#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N cotney_align_dedup
#$ -pe def_slot 8
#$ -l s_vmem=6G
#$ -l mem_req=6G
#$ -t 1-2
#$ -o /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/peak_calling/
#$ -e /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/peak_calling/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script: bowtie2 align + dedup, mouse E17.5 cortex Chd8
# ChIP-seq (2 samples: frontal [SRR1273693+694], occipital [SRR1273695+696]
# - each sample's 2 SRA runs are resequencing lanes of the same ChIP, not
# biological replicates, so trimmed fastq are concatenated pre-alignment).
#
# MAPQ>=30 filter is the modern bowtie2 equivalent of the original paper's
# bowtie1 "-m 1" unique-alignment-only filter.
#
# Duplicate removal (samtools markdup) is NOT something the original paper
# describes doing, but is now standard ChIP-seq practice (avoids PCR-
# jackpot artifact peaks) - a deliberate, documented deviation from
# reproducing their exact 2014-era method.
# ---------------------------------------------------------

set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate chipseq_env

PROJECT_DIR="/path/to/autism_isoform/cotney_chd8_chipseq_analysis"
TRIM_DIR="${PROJECT_DIR}/05_clean_data/fastp_trimmed"
OUT_DIR="${PROJECT_DIR}/06_alignment/bowtie2_align"
INDEX="${PROJECT_DIR}/03_references/mouse_index_build_vM39/bowtie2_index_mouse_vM39/GRCm39"

mkdir -p "${OUT_DIR}"

if [ "${SGE_TASK_ID}" -eq 1 ]; then
    SAMPLE="frontal"
    RUNS="SRR1273693 SRR1273694"
else
    SAMPLE="occipital"
    RUNS="SRR1273695 SRR1273696"
fi

SAMPLE_DIR="${OUT_DIR}/${SAMPLE}"
mkdir -p "${SAMPLE_DIR}"

# concatenate the 2 runs' trimmed fastq (same biological ChIP, resequenced)
CAT_FASTQ="${SAMPLE_DIR}/${SAMPLE}_trimmed_merged.fastq.gz"
> "${CAT_FASTQ}"
for RUN in ${RUNS}; do
    if [ ! -s "${TRIM_DIR}/${RUN}_trimmed.fastq.gz" ]; then
        echo "ERROR: ${TRIM_DIR}/${RUN}_trimmed.fastq.gz missing or empty - fastp trim step did not complete" >&2
        exit 1
    fi
    cat "${TRIM_DIR}/${RUN}_trimmed.fastq.gz" >> "${CAT_FASTQ}"
done

bowtie2 -p 8 -x "${INDEX}" -U "${CAT_FASTQ}" 2> "${SAMPLE_DIR}/${SAMPLE}_bowtie2.log" \
    | samtools view -bq 30 -@ 4 - \
    | samtools sort -@ 4 -o "${SAMPLE_DIR}/${SAMPLE}.sorted.bam" -

# set -e is not reliably catching failures mid-pipeline in this
# environment (seen with the fastp trim job) - verify explicitly at each
# stage instead of trusting it alone.
if [ ! -s "${SAMPLE_DIR}/${SAMPLE}.sorted.bam" ]; then
    echo "ERROR: ${SAMPLE}.sorted.bam missing or empty after bowtie2/sort" >&2
    cat "${SAMPLE_DIR}/${SAMPLE}_bowtie2.log" >&2
    exit 1
fi

samtools index "${SAMPLE_DIR}/${SAMPLE}.sorted.bam"

samtools markdup -r -@ 8 "${SAMPLE_DIR}/${SAMPLE}.sorted.bam" "${SAMPLE_DIR}/${SAMPLE}.dedup.bam"

if [ ! -s "${SAMPLE_DIR}/${SAMPLE}.dedup.bam" ]; then
    echo "ERROR: ${SAMPLE}.dedup.bam missing or empty after markdup" >&2
    exit 1
fi

samtools index "${SAMPLE_DIR}/${SAMPLE}.dedup.bam"

echo "=== ${SAMPLE} alignment stats ==="
samtools flagstat "${SAMPLE_DIR}/${SAMPLE}.dedup.bam"

# clean up the intermediate merged fastq (large, no longer needed)
rm -f "${CAT_FASTQ}"

echo "Alignment + dedup complete for ${SAMPLE}"
