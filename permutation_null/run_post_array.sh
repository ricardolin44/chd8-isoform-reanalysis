#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N rmats_post
#$ -pe def_slot 2
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/chd8_permutation_null/logs/
#$ -e /path/to/autism_isoform/chd8_permutation_null/logs/
#$ -t 1-726

# ---------------------------------------------------------
# rMATS --task post sweep: one task = one label draw (real or fake) against
# an already-prepped --tmp (see run_prep_array.sh + the E12.5 proof-of-
# concept). Post doesn't touch BAMs (validated: ~30s GTF parse + ~1-2min
# counting, no BAM-scale memory needed), hence the much lighter 2-slot/8G
# request vs prep's 4-slot/16G. Filters with the project's own cutoffs (JC,
# FDR<=0.05, |dPSI|>=0.2), writes one summary row, deletes its scratch --od.
#
# All paths are on the shared cluster filesystem - see
# run_prep_array.sh's comment for why the first attempt at this (staged
# under /tmp) silently failed on every compute host.
# ---------------------------------------------------------
set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate rmats_env

# Root cause of the previous run's silent failure: OpenBLAS (used by rMATS's
# FDR/stat step) auto-detects the HOST's full core count (192 on these
# nodes) rather than respecting this job's 2-slot cgroup allocation, and
# tries to spawn that many threads - each one competing for memory under an
# 8G/slot request, until allocation fails ("OpenBLAS error: Memory
# allocation still failed after 10 retries"). That crashed FDR.py for every
# task without exiting non-zero from the *rmats.py* command that mattered,
# so the missing JC.MATS.txt files were silently read back as "0
# significant genes" instead of an error. Pin thread count to the job's
# actual slot count to fix it.
export OPENBLAS_NUM_THREADS=2
export OMP_NUM_THREADS=2
export MKL_NUM_THREADS=2
export NUMEXPR_NUM_THREADS=2

BASE="/path/to/autism_isoform/chd8_permutation_null"
JOBLIST="${BASE}/manifests/full_rmats_joblist.csv"
RESULTS_DIR="${BASE}/rmats_post_results"
mkdir -p "${RESULTS_DIR}"

LINE=$((SGE_TASK_ID + 1))
# strip \r: the joblist was written by Python's csv module, which uses
# \r\n line endings by default even with newline="" set on the file handle
# (that flag only stops double-translation, it doesn't change the csv
# dialect's own \r\n terminator) - without this, the trailing \r silently
# rides along on the LAST field of every row (fake_wt), corrupting the last
# BAM id in every single draw's b2 list.
ROW=$(sed -n "${LINE}p" "${JOBLIST}" | tr -d '\r')
IFS=',' read -r project project_dir stage tmp_dir_name libtype draw_type group draw_idx fake_mutant fake_wt <<< "${ROW}"

TMP_DIR="${project_dir}/06_quantification/rmats_tmp/${tmp_dir_name}"
GTF="${project_dir}/03_references/gencode_annotation/gencode.vM39.annotation.gtf"
BAM_DIR="${project_dir}/06_quantification/star_align"
OD="${BASE}/od_scratch/task_${SGE_TASK_ID}"
mkdir -p "${OD}"

bam_list() {
  local ids="$1"; local out=""
  IFS=';' read -ra arr <<< "${ids}"
  for id in "${arr[@]}"; do
    out="${out}${out:+,}${BAM_DIR}/${id}/Aligned.sortedByCoord.out.bam"
  done
  echo "${out}"
}

B1=$(bam_list "${fake_mutant}")
B2=$(bam_list "${fake_wt}")
echo "${B1}" > "${OD}/b1.txt"
echo "${B2}" > "${OD}/b2.txt"

rmats.py --b1 "${OD}/b1.txt" --b2 "${OD}/b2.txt" \
         --gtf "${GTF}" --od "${OD}" --tmp "${TMP_DIR}" \
         --task post -t paired --readLength 101 --variable-read-length \
         --anchorLength 8 --libType "${libtype}" --nthread 2 --novelSS

N_SIG=$(python3 - "$OD" <<'PYEOF'
import sys, csv, os
od = sys.argv[1]
FDR, DPSI = 0.05, 0.2
genes = set()
n_events = 0
missing = []
for et in ["SE","A5SS","A3SS","MXE","RI"]:
    path = f"{od}/{et}.MATS.JC.txt"
    if not os.path.exists(path):
        missing.append(et)
        continue
    with open(path) as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            try:
                fdr = float(row["FDR"]); dpsi = float(row["IncLevelDifference"])
            except (ValueError, KeyError):
                continue
            if fdr <= FDR and abs(dpsi) >= DPSI:
                genes.add(row["geneSymbol"])
                n_events += 1
if missing:
    # A "genuinely 0 hits" result always has all 5 JC files present with
    # 0 qualifying rows - if the files themselves are missing, the stat
    # step upstream (rmats.py post / FDR.py) failed, and this must NOT be
    # silently reported as n_sig=0 (that's exactly what masked the
    # OpenBLAS-thread-oversubscription crash in the first run of this array).
    print(f"ERROR:missing_files:{','.join(missing)}")
else:
    print(f"{len(genes)},{n_events}")
PYEOF
)

if [[ "${N_SIG}" == ERROR:* ]]; then
  echo "TASK ${SGE_TASK_ID} FAILED: rMATS post did not produce expected output (${N_SIG})" >&2
  rm -rf "${OD}"
  exit 1
fi

N_GENES=$(echo "$N_SIG" | cut -d',' -f1)
N_EVENTS=$(echo "$N_SIG" | cut -d',' -f2)

echo "${project},${stage},${draw_type},${group},${draw_idx},${fake_mutant},${fake_wt},${N_GENES},${N_EVENTS}" \
  > "${RESULTS_DIR}/task_${SGE_TASK_ID}.csv"

rm -rf "${OD}"
echo "Task ${SGE_TASK_ID} (${project} ${stage} ${draw_type} ${group} #${draw_idx}): ${N_GENES} sig genes, ${N_EVENTS} sig events"
