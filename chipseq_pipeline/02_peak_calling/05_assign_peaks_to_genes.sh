#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N cotney_peak_to_gene
#$ -pe def_slot 1
#$ -l s_vmem=4G
#$ -l mem_req=4G
#$ -o /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/peak_calling/
#$ -e /path/to/autism_isoform/cotney_chd8_chipseq_analysis/02_logs/peak_calling/

# ---------------------------------------------------------
# SHIROKANE UGE Job Script: assign MACS2 peaks to nearest gene TSS
#
# Two windows reported side by side:
#  - 1kb upstream of TSS ("promoter", matching Cotney et al. 2015's own
#    peak-to-gene criterion exactly, for direct methodological comparison)
#  - +/-5kb of TSS (a more permissive, commonly-used ChIP-seq
#    promoter-proximal convention - catches peaks just downstream of TSS
#    or slightly further upstream that the 1kb-only window would miss)
#
# TSS bed built from the same gencode.vM39.annotation.gtf used throughout
# yim_chd8_isoform_analysis (gene-level features only, strand-aware TSS:
# start coordinate for +, end coordinate for -).
# ---------------------------------------------------------

set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate chipseq_env

PROJECT_DIR="/path/to/autism_isoform/cotney_chd8_chipseq_analysis"
GTF="/path/to/autism_isoform/yim_chd8_isoform_analysis/03_references/gencode_annotation/gencode.vM39.annotation.gtf"
PEAK_DIR="${PROJECT_DIR}/07_downstream_analysis/peak_calling"
OUT_DIR="${PROJECT_DIR}/07_downstream_analysis/peak_to_gene"
mkdir -p "${OUT_DIR}"

# --- build TSS bed (0-based half-open, sorted) with gene symbol ---
# Restricted to canonical chromosomes (chr1-19, X, Y), dropping both
# GRCm39's ~100 unplaced/unlocalized scaffolds (GL*, JH*, MU* contigs -
# scaffold-assigned loci are a small minority, usually duplicated/poorly-
# characterized genes not of primary interest) AND chrM.
#
# chrM exclusion isn't just cleanup, it's what fixes a real crash:
# mt-Tf sits at position 0, the very start of the (linearly-represented)
# mitochondrial genome, so its "1kb upstream of TSS" promoter window
# clamps to a degenerate chrM:0-0 zero-length interval, which crashes
# bedtools' bin calculation ("illegal bin number -1 from getBin call" -
# reproduced and isolated to this exact record outside this script).
# Excluding chrM is also standard ChIP-seq practice on its own merits:
# mitochondrial DNA's very high copy number per cell routinely produces
# massive nonspecific pileup unrelated to real binding, in any ChIP,
# regardless of antibody - a well-known artifact source most pipelines
# discard outright rather than risk misreading as signal.
TSS_BED="${OUT_DIR}/gencode_vM39_TSS.bed"
awk 'BEGIN{OFS="\t"} $3=="gene" && $1 ~ /^chr([0-9]+|X|Y)$/ {
    match($0, /gene_name "([^"]+)"/, gn);
    if (gn[1] == "") next;
    if ($7 == "+") { tss = $4 - 1 } else { tss = $5 - 1 }
    print $1, tss, tss+1, gn[1], ".", $7
}' "${GTF}" | sort -k1,1 -k2,2n > "${TSS_BED}"

if [ ! -s "${TSS_BED}" ]; then
    echo "ERROR: ${TSS_BED} missing or empty after GTF parse" >&2
    exit 1
fi
echo "TSS bed: $(wc -l < "${TSS_BED}") genes"

# --- promoter window bed variants ---
awk 'BEGIN{OFS="\t"} { if ($6=="+") { s=$2-1000; e=$2 } else { s=$2; e=$2+1000 } if (s<0) s=0; print $1,s,e,$4,$5,$6 }' "${TSS_BED}" \
    | sort -k1,1 -k2,2n > "${OUT_DIR}/gencode_vM39_promoter_1kb_upstream.bed"

awk 'BEGIN{OFS="\t"} { s=$2-5000; e=$3+5000; if (s<0) s=0; print $1,s,e,$4,$5,$6 }' "${TSS_BED}" \
    | sort -k1,1 -k2,2n > "${OUT_DIR}/gencode_vM39_TSS_pm5kb.bed"

# --- assign peaks -> genes for each peak set x window ---
shopt -s nullglob
PEAKFILES=("${PEAK_DIR}"/*_peaks.narrowPeak)
if [ ${#PEAKFILES[@]} -eq 0 ]; then
    echo "ERROR: no *_peaks.narrowPeak files found in ${PEAK_DIR} - macs2 step did not complete" >&2
    exit 1
fi
for PEAKFILE in "${PEAKFILES[@]}"; do
    NAME=$(basename "${PEAKFILE}" _peaks.narrowPeak)
    SORTED_PEAKS="${OUT_DIR}/${NAME}_peaks.sorted.bed"
    awk '$1 ~ /^chr([0-9]+|X|Y)$/' "${PEAKFILE}" | sort -k1,1 -k2,2n > "${SORTED_PEAKS}"

    for WINDOW in promoter_1kb_upstream TSS_pm5kb; do
        WINBED="${OUT_DIR}/gencode_vM39_${WINDOW}.bed"
        bedtools intersect -a "${SORTED_PEAKS}" -b "${WINBED}" -wa -wb \
            | cut -f 14 | sort -u > "${OUT_DIR}/${NAME}_target_genes_${WINDOW}.txt"
        N=$(wc -l < "${OUT_DIR}/${NAME}_target_genes_${WINDOW}.txt")
        echo "${NAME} (${WINDOW}): ${N} target genes, from $(wc -l < "${SORTED_PEAKS}") peaks"
    done
done

echo "Peak-to-gene assignment complete."
