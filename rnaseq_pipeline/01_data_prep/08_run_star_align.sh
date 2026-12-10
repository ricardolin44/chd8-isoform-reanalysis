#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_star_align
#$ -pe def_slot 8
#$ -l s_vmem=8G
#$ -l mem_req=8G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/star_align/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/star_align/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script for STAR Alignment (Paired-End)
# Run 07_generate_star_index_mouse.sh first.
#
# Submit as a task array over all 36 samples in coldata.csv, e.g.:
#   qsub -t 1-36 08_run_star_align.sh
# ---------------------------------------------------------

echo "Start Job ID: ${JOB_ID}, Task ID: ${SGE_TASK_ID}"; date

# 1. Load Conda and Environment
source ~/miniconda3/etc/profile.d/conda.sh
conda activate star_align

echo "Using STAR from Conda:"
STAR --version

# 2. Define Directories
PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"

COLDATA="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139/coldata.csv"
INDEX_DIR="${PROJECT_DIR}/03_references/mouse_index_build/star_index_mouse_vM39"
GTF="${PROJECT_DIR}/03_references/gencode_annotation/gencode.vM39.annotation.gtf"

# Use the TRIMMED data, not the raw ENA data!
DATA_DIR="${PROJECT_DIR}/05_clean_data/fastp_trimmed"
OUT_DIR="${PROJECT_DIR}/06_quantification/star_align"

# 3. The Array Magic: Read directly from coldata.csv
SAMPLE=$(awk -F',' -v task="${SGE_TASK_ID}" 'NR == task + 1 {print $1}' "${COLDATA}")

# Safety net: If the variable is empty, exit cleanly
if [ -z "$SAMPLE" ]; then
    echo "No sample found for Task ID ${SGE_TASK_ID} in coldata.csv. Exiting."
    exit 0
fi

FQ1="${DATA_DIR}/${SAMPLE}_1_trimmed.fq.gz"
FQ2="${DATA_DIR}/${SAMPLE}_2_trimmed.fq.gz"
SAMPLE_OUT="${OUT_DIR}/${SAMPLE}"

mkdir -p "${SAMPLE_OUT}"

echo "------------------------------------------------"
echo "Aligning ONLY ${SAMPLE}..."
echo "------------------------------------------------"

# 4. Run STAR (Stranded, Paired-End)
# --readFilesIn takes mate1 then mate2 (same PE chemistry as kerschbamer,
#   unlike katayama's single-end run).
# --outFilterMismatchNoverLmax 0.04: ratio-based ENCODE bulk RNA-seq
#   standard, scales automatically with read/pair length instead of
#   katayama's hand-tuned fixed outFilterMismatchNmax 3 (tuned for 51bp SE).
# --outSAMstrandField intronMotif -> best with Stringtie by attaching XS tag
# --outSAMattributes NH HI AS NM MD -> good practice
# --alignIntronMax 100000 -> standard cap, organism/read-length independent
STAR --runMode alignReads \
     --genomeDir "${INDEX_DIR}" \
     --sjdbGTFfile "${GTF}" \
     --readFilesIn "${FQ1}" "${FQ2}" \
     --readFilesCommand zcat \
     --runThreadN 8 \
     --twopassMode Basic \
     --outSAMtype BAM SortedByCoordinate \
     --outFilterIntronMotifs RemoveNoncanonicalUnannotated \
     --outSAMstrandField intronMotif \
     --outSAMattributes NH HI AS NM MD \
     --outFilterMismatchNoverLmax 0.04 \
     --alignIntronMax 100000 \
     --outFileNamePrefix "${SAMPLE_OUT}/"

# 5. Create BAM index immediately for IGV viewing later
samtools index "${SAMPLE_OUT}/Aligned.sortedByCoord.out.bam"

echo "Finished ${SAMPLE}."; date
