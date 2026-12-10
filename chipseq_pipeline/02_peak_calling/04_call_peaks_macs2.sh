#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N cotney_macs2_callpeak
#$ -pe def_slot 2
#$ -l s_vmem=8G
#$ -l mem_req=8G
#$ -o /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/peak_calling/
#$ -e /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/peak_calling/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script: MACS2 peak calling, mouse E17.5 cortex Chd8
# ChIP-seq - frontal, occipital, AND pooled (frontal+occipital merged BAM,
# closer to the "E17.5 mouse cortex" granularity of the published Cotney/
# Yim target gene list, which does not distinguish region).
#
# *** NO INPUT CONTROL *** - GEO/SRA only has the anti-Chd8 IP samples for
# this series (GSE57369 overall design mentions "appropriate Input
# control" but no Input GSM has deposited raw reads). MACS2 run without
# -c falls back to its local dynamic Poisson background (lambda from
# 1/5/10kb windows around each region) instead of a true input-derived
# background. This is a real, unavoidable limitation of this specific
# reprocessing: no-input peak calling is known to be more prone to false
# positives at highly open/accessible chromatin (active promoters,
# highly-transcribed loci) since those look "enriched" relative to local
# background even without real TF/chromatin-factor binding. Compensate
# partially with a stringent q<0.01 (vs the conventional 0.05) - still
# flag every downstream result as based on input-free peak calls.
# ---------------------------------------------------------

set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate chipseq_env

# MACS2's numpy/OpenBLAS backend defaults to spawning one thread per
# visible CPU core (nproc reports the full node's 48, regardless of how
# many UGE slots -pe def_slot actually granted this job) - each thread
# allocating its own buffer blew past this job's 2-slot memory cgroup
# almost instantly (crashed in ~24s at "OpenBLAS error: Memory allocation
# still failed after 10 retries" with maxvmem barely over 1G, nowhere
# near the 16G requested - a thread-explosion crash, not genuine OOM from
# processing the BAMs). Pin to 1 thread each.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

PROJECT_DIR="/path/to/autism_isoform/cotney_chd8_chipseq_analysis"
ALIGN_DIR="${PROJECT_DIR}/06_alignment/bowtie2_align"
OUT_DIR="${PROJECT_DIR}/07_downstream_analysis/peak_calling"
mkdir -p "${OUT_DIR}"

call_peaks() {
    local name="$1"
    shift
    local bams=("$@")
    for b in "${bams[@]}"; do
        if [ ! -s "${b}" ]; then
            echo "ERROR: input BAM ${b} missing or empty - alignment step did not complete" >&2
            exit 1
        fi
    done
    macs2 callpeak \
        -t "${bams[@]}" \
        -f BAM -g mm \
        -n "${name}" \
        --outdir "${OUT_DIR}" \
        -q 0.01 \
        2>&1
    if [ ! -s "${OUT_DIR}/${name}_peaks.narrowPeak" ]; then
        echo "ERROR: ${name}_peaks.narrowPeak missing or empty after macs2 callpeak" >&2
        exit 1
    fi
}

call_peaks "cotney_E17.5_frontal" "${ALIGN_DIR}/frontal/frontal.dedup.bam"
call_peaks "cotney_E17.5_occipital" "${ALIGN_DIR}/occipital/occipital.dedup.bam"
call_peaks "cotney_E17.5_cortex_pooled" "${ALIGN_DIR}/frontal/frontal.dedup.bam" "${ALIGN_DIR}/occipital/occipital.dedup.bam"

echo "=== Peak counts ==="
for f in "${OUT_DIR}"/*_peaks.narrowPeak; do
    echo "$(basename "$f"): $(wc -l < "$f") peaks"
done
