#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N isa_gencode_part1
#$ -l s_vmem=64G
#$ -l mem_req=64G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/isoformswitch_gencode_part1/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/isoformswitch_gencode_part1/

# ---------------------------------------------------------
# Track 3, step 1: IsoformSwitchAnalyzeR Part 1 (GENCODE-only), all 3 stages
# x all 3 cohorts (all/male/female).
# Run 01_data_prep's Salmon-GENCODE quant (06_run_salmon_quant_gencode.sh) first.
# Next: 02_run_cpc2_analysis_gencode.sh, 03_run_hmmer_analysis_gencode.sh,
# then 04_submit_isoformSwitchAnalyzeR_gencode_part2.sh
# ---------------------------------------------------------

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate chd8_isoform_analysisR

R --slave --vanilla < isoformSwitchAnalyzeR_gencode_part1.R

echo "Finish:"; date
