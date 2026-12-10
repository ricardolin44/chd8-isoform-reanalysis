#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N build_suppa_tpm
#$ -pe def_slot 1
#$ -l s_vmem=8G
#$ -l mem_req=8G
#$ -o /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/suppa/
#$ -e /path/to/autism_isoform/yim_chd8_isoform_analysis/02_logs/suppa/

# ---------------------------------------------------------
# Track 6, Step 2: build the combined TPM matrix from all 36 gencode Salmon
# quant.sf files. Run 01_generate_suppa_events.sh first (not a hard
# dependency for this step itself, but both are needed before Step 3).
# ---------------------------------------------------------

echo "Start:"; date

source ~/miniconda3/etc/profile.d/conda.sh
conda activate chd8_isoform_analysisR

# Missing this crashed the job outright on the first real run ("OpenBLAS
# error: Memory allocation still failed after 10 retries, giving up.", R
# exiting with no output written at all) - same login-node thread-contention
# issue already guarded against in 03_run_suppa_psi.sh/04_run_suppa_diffsplice.sh
# and the DESeq2 submit scripts, just missed here since this step doesn't run
# as a task array so the risk wasn't obvious up front.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

R --slave --vanilla < 02_build_tpm_matrix.R

echo "Finish:"; date
