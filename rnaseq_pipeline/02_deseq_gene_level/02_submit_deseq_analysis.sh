#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N yim_deseq_analysis
#$ -l s_vmem=64G
#$ -l mem_req=64G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/deseq/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/deseq/

# Run 01_run_featurecounts.sh first.

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate chd8_isoform_analysisR

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

R --slave --vanilla < 02_run_deseq_analysis.R

echo "Finish:"; date
