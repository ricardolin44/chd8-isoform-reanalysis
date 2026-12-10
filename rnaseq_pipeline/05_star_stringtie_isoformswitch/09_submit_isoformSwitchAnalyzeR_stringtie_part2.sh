#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N isa_stringtie_part2
#$ -l s_vmem=64G
#$ -l mem_req=64G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/isoformswitch_stringtie_part2/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/isoformswitch_stringtie_part2/

# ---------------------------------------------------------
# Track 5, step 9: IsoformSwitchAnalyzeR Part 2 (StringTie-merged).
# Run 06_submit_isoformSwitchAnalyzeR_stringtie_part1.sh, 07_run_cpc2_analysis_stringtie.sh,
# and 08_run_hmmer_analysis_stringtie.sh first.
# ---------------------------------------------------------

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate chd8_isoform_analysisR

R --slave --vanilla < isoformSwitchAnalyzeR_stringtie_part2.R

echo "Finish:"; date
