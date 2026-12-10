#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N yim_deseq_volcano
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/deseq/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/deseq/

# Run 02_submit_deseq_analysis.sh first.

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate chd8_isoform_analysisR

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

R --slave --vanilla < 03_run_deseq_volcano_plot.R

echo "Finish:"; date
