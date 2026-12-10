#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N rmats_prep
#$ -pe def_slot 4
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/chd8_permutation_null/logs/
#$ -e /path/to/autism_isoform/chd8_permutation_null/logs/
#$ -t 1-5

# ---------------------------------------------------------
# rMATS --task prep, once per (project, stage) - all 12 stage BAMs together,
# caching junction/read counts into a persistent --tmp dir that the later
# permutation post-sweep reuses. Validated mechanism (see E12.5 proof-of-
# concept: prep + post reproduced the full run exactly). Resources match that validated
# run (4 slots / 16G-per-slot = 64G total).
#
# All paths below are on the shared cluster filesystem -
# NOT /tmp, which is local per-compute-node and invisible to job hosts other
# than the login node. A first attempt at this array staged
# its joblist/logs under a /tmp scratchpad dir and failed silently on every
# task (exit 2, ~9s, zero .rmats files, zero log output) the moment it
# landed on a compute node instead of the login node - this rewrite fixes that.
# ---------------------------------------------------------
set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate rmats_env

JOBLIST="/path/to/autism_isoform/chd8_permutation_null/manifests/prep_stages.csv"
LINE=$((SGE_TASK_ID + 1))
ROW=$(sed -n "${LINE}p" "${JOBLIST}")
IFS=',' read -r project project_dir coldata_path stage libtype <<< "${ROW}"

echo "Task ${SGE_TASK_ID}: ${project} / ${stage} / ${libtype}"; date
hostname

GTF="${project_dir}/03_references/gencode_annotation/gencode.vM39.annotation.gtf"
BAM_DIR="${project_dir}/06_quantification/star_align"
TMP_DIR="${project_dir}/06_quantification/rmats_tmp/${stage}_permnull"
mkdir -p "${TMP_DIR}"

MUT_IDS=$(awk -F',' -v stage="${stage}" '$5==stage && $6=="Chd8_het"{print $1}' "${coldata_path}" | sort)
WT_IDS=$(awk -F',' -v stage="${stage}" '$5==stage && $6=="WT"{print $1}' "${coldata_path}" | sort)

build_list() {
  local out=""
  for id in $1; do
    out="${out}${out:+,}${BAM_DIR}/${id}/Aligned.sortedByCoord.out.bam"
  done
  echo "${out}"
}

B1=$(build_list "${MUT_IDS}")
B2=$(build_list "${WT_IDS}")
echo "${B1}" > "${TMP_DIR}/prep_b1.txt"
echo "${B2}" > "${TMP_DIR}/prep_b2.txt"
echo "n mutant BAMs: $(echo ${MUT_IDS} | wc -w), n WT BAMs: $(echo ${WT_IDS} | wc -w)"

rmats.py --b1 "${TMP_DIR}/prep_b1.txt" --b2 "${TMP_DIR}/prep_b2.txt" \
         --gtf "${GTF}" --od "${TMP_DIR}/_prep_od_unused" --tmp "${TMP_DIR}" \
         --task prep -t paired --readLength 101 --variable-read-length \
         --anchorLength 8 --libType "${libtype}" --nthread 4 --novelSS

echo "Prep done for ${project}/${stage}."; date
ls "${TMP_DIR}"/*.rmats | wc -l
