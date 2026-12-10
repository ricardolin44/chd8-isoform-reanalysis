#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N isa_stringtie_part1
#$ -l s_vmem=64G
#$ -l mem_req=64G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/isoformswitch_stringtie_part1/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/isoformswitch_stringtie_part1/

# ---------------------------------------------------------
# Track 5, step 6: IsoformSwitchAnalyzeR Part 1 (StringTie-merged), all 3
# stages x all 3 cohorts (all/male/female).
# Run 05_run_salmon_quant_stringtie.sh first.
# Next: 07_run_cpc2_analysis_stringtie.sh, 08_run_hmmer_analysis_stringtie.sh,
# then 09_submit_isoformSwitchAnalyzeR_stringtie_part2.sh
# ---------------------------------------------------------

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate chd8_isoform_analysisR

R --slave --vanilla < isoformSwitchAnalyzeR_stringtie_part1.R

echo "Finish:"; date
