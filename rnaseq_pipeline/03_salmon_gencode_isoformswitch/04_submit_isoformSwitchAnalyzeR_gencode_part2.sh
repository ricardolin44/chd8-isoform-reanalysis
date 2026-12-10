#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N isa_gencode_part2
#$ -l s_vmem=64G
#$ -l mem_req=64G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/isoformswitch_gencode_part2/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/isoformswitch_gencode_part2/

# ---------------------------------------------------------
# Track 3, step 4: IsoformSwitchAnalyzeR Part 2 (GENCODE-only), all stage x
# cohort combos discovered from Part 1's output folders.
# Run 01_submit_isoformSwitchAnalyzeR_gencode_part1.sh, 02_run_cpc2_analysis_gencode.sh,
# and 03_run_hmmer_analysis_gencode.sh first.
# ---------------------------------------------------------

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate chd8_isoform_analysisR

R --slave --vanilla < isoformSwitchAnalyzeR_gencode_part2.R

echo "Finish:"; date
