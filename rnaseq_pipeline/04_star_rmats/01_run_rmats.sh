#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N run_rmats
#$ -pe def_slot 8
#$ -l s_vmem=48G
#$ -l mem_req=48G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/rmats/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/rmats/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script for rMATS-turbo (Paired-End)
# Differential splicing: Chd8_het vs WT, per stage x cohort
# Run ../01_data_prep/08_run_star_align.sh first.
#
# Adapted from kerschbamer_chd8_isoform_analysis/01_scripts/04_star_rmats/01_run_rmats.sh:
#  - -t paired, --libType fr-firststrand: same PE 100bp NovaSeq 6000 chemistry
#    and same ISR/fr-firststrand strandedness, confirmed empirically from THIS
#    dataset's own lib_format_counts.json (not assumed from kerschbamer's
#    finding, even though it matches - KAPA mRNA HyperPrep is a dUTP-style kit
#    like kerschbamer's, but this project's own 06_quantification/salmon_quants
#    output was checked directly).
#  - READ_LENGTH=101: confirmed from this dataset's own fastp JSON
#    (05_clean_data/fastp_trimmed/*_fastp.json -> summary.sequencing, "101
#    cycles + 101 cycles"), same value as kerschbamer coincidentally (same
#    NovaSeq 6000 100bp-nominal chemistry).
#  - Task array over 3 stages x 3 cohorts (all/male/female) = 9 combos,
#    instead of kerschbamer's single flat comparison (no stage axis) or
#    katayama's 6-stage-only array (no sex axis at all, no sex column in that
#    dataset's coldata.csv). Per user decision, both the sex-pooled and
#    sex-split comparisons are wanted side by side.
#  - s_vmem/mem_req: kept at kerschbamer's 48G. Pooled cohort (12 BAMs/stage,
#    ~2.7GB each here) has a similar total BAM footprint to kerschbamer's 8
#    human BAMs at ~4GB each; split cohorts (6 BAMs/stage) are well under that.
#
# Submit as a task array over all 9 (stage, cohort) combos:
#   qsub -t 1-9 01_run_rmats.sh
# ---------------------------------------------------------

echo "Start Job ID: ${JOB_ID}, Task ID: ${SGE_TASK_ID}"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate rmats_env

echo "Using rMATS from Conda:"
rmats.py --version

PROJECT_DIR="/path/to/autism_isoform/yim_chd8_isoform_analysis"

COLDATA="${PROJECT_DIR}/00_raw_data/ena/PRJNA1141139/coldata.csv"
GTF="${PROJECT_DIR}/03_references/gencode_annotation/gencode.vM39.annotation.gtf"
BAM_DIR="${PROJECT_DIR}/06_quantification/star_align"
OUT_DIR="${PROJECT_DIR}/07_downstream_analysis/rmats"
TMP_DIR="${PROJECT_DIR}/06_quantification/rmats_tmp"
READ_LENGTH=101

# coldata.csv columns: sample_id,gsm,title,condition,stage,genotype,sex,replicate,fastq_1,fastq_2
STAGES=($(tail -n +2 "${COLDATA}" | tr -d '\r' | cut -d',' -f5 | sort -u))
COHORTS=(all male female)
N_COHORTS=${#COHORTS[@]}

STAGE_IDX=$(( (SGE_TASK_ID - 1) / N_COHORTS ))
COHORT_IDX=$(( (SGE_TASK_ID - 1) % N_COHORTS ))
STAGE="${STAGES[$STAGE_IDX]}"
COHORT="${COHORTS[$COHORT_IDX]}"

if [ -z "${STAGE}" ]; then
    echo "No stage found for Task ID ${SGE_TASK_ID}. Exiting."
    exit 0
fi

SUFFIX=""
[ "${COHORT}" != "all" ] && SUFFIX="_${COHORT}"

echo "------------------------------------------------"
echo "Comparing Chd8_het vs WT for stage: ${STAGE}, cohort: ${COHORT}"
echo "------------------------------------------------"

STAGE_OUT="${OUT_DIR}/${STAGE}${SUFFIX}"
STAGE_TMP="${TMP_DIR}/${STAGE}${SUFFIX}"
mkdir -p "${STAGE_OUT}" "${STAGE_TMP}"

B1_LIST="${STAGE_TMP}/b1_Chd8_het.txt"
B2_LIST="${STAGE_TMP}/b2_WT.txt"

# Build comma-separated BAM lists straight from coldata.csv, filtered by
# stage and (if not pooled) sex
awk -F',' -v stage="${STAGE}" -v cohort="${COHORT}" -v dir="${BAM_DIR}" \
    '$5==stage && $6=="Chd8_het" && (cohort=="all" || $7==cohort){printf "%s%s/%s/Aligned.sortedByCoord.out.bam", sep, dir, $1; sep=","}' \
    "${COLDATA}" > "${B1_LIST}"

awk -F',' -v stage="${STAGE}" -v cohort="${COHORT}" -v dir="${BAM_DIR}" \
    '$5==stage && $6=="WT" && (cohort=="all" || $7==cohort){printf "%s%s/%s/Aligned.sortedByCoord.out.bam", sep, dir, $1; sep=","}' \
    "${COLDATA}" > "${B2_LIST}"

echo "b1 (Chd8_het): $(cat "${B1_LIST}")"
echo "b2 (WT): $(cat "${B2_LIST}")"

rmats.py --b1 "${B1_LIST}" \
         --b2 "${B2_LIST}" \
         --gtf "${GTF}" \
         --od "${STAGE_OUT}" \
         --tmp "${STAGE_TMP}" \
         -t paired \
         --readLength "${READ_LENGTH}" \
         --variable-read-length \
         --anchorLength 8 \
         --libType fr-firststrand \
         --nthread 8 \
         --novelSS

echo "Finished rMATS for ${STAGE} (${COHORT})."; date
