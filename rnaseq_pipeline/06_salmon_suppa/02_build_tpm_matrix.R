# ---------------------------------------------------------
# Track 6 (Salmon + SUPPA2), Step 2: build the multi-sample TPM matrix
# SUPPA2's psiPerEvent/diffSplice expect (rows = transcript_id, one column
# per sample, values = TPM).
#
# Reuses the GENCODE Salmon quant.sf files as-is (01_data_prep/06_run_salmon_quant_gencode.sh).
# Pure reformatting step, no PE/SE or read-length sensitivity.
#
# IMPORTANT: quant.sf's "Name" column is the full pipe-delimited GENCODE FASTA
# header - but this project's Salmon index was built via gffread from the GTF
# (05_generate_salmon_index_gencode.sh, the fixed pattern - see
# bioinfo_project_conventions memory), so "Name" is already the bare
# transcript_id with NO pipe suffix at all, unlike katayama/kerschbamer's
# GENCODE-published-FASTA-derived index. The sub("\\|.*$", ...) strip is kept
# anyway as a no-op safety net in case that ever changes, but is not actually
# doing anything for this project's quant.sf files.
# ---------------------------------------------------------
# readr's read_tsv() spawns its own vroom-backed thread pool per call,
# independent of the OPENBLAS_NUM_THREADS/OMP_NUM_THREADS/MKL_NUM_THREADS
# guards in 02_run_build_tpm_matrix.sh (those only cover BLAS/LAPACK, not
# vroom's I/O threading) - hit "Error: リソースが一時的に利用できません"
# (EAGAIN, fork/resource exhaustion) partway through the 36-sample read loop
# under login-node contention even with those set. Forcing single-threaded
# reads here is the actual fix for this specific subsystem.
Sys.setenv(VROOM_THREADS = "1")

suppressMessages(library(readr))
suppressMessages(library(dplyr))

PROJECT_DIR <- "../.."

coldata_path <- file.path(PROJECT_DIR, "00_raw_data", "ena", "PRJNA1141139", "coldata.csv")
salmon_dir   <- file.path(PROJECT_DIR, "06_quantification", "salmon_quants")
out_dir      <- file.path(PROJECT_DIR, "06_quantification", "suppa_tpm")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

coldata <- read_csv(coldata_path, show_col_types = FALSE)

cat("Building TPM matrix for", nrow(coldata), "samples...\n")

tpm_list <- lapply(coldata$sample_id, function(sample_id) {
  quant_file <- file.path(salmon_dir, sample_id, "quant.sf")
  quant <- read_tsv(quant_file, show_col_types = FALSE)
  quant$Name <- sub("\\|.*$", "", quant$Name)
  setNames(data.frame(quant$Name, quant$TPM), c("transcript_id", sample_id))
})

tpm_matrix <- Reduce(function(x, y) full_join(x, y, by = "transcript_id"), tpm_list)

stopifnot(!any(duplicated(tpm_matrix$transcript_id)))
stopifnot(!anyNA(tpm_matrix))

out_file <- file.path(out_dir, "gencode_tpm_matrix.tsv")

# SUPPA2's own expression-file parser derives its expected field count from
# the HEADER line as (header_fields + 1) - i.e. it wants the header to carry
# ONLY the sample names (one fewer field than the data rows, which have
# transcript_id prepended). Header and body are written separately rather
# than via a single write.table() call to get this exactly right.
sample_cols <- setdiff(colnames(tpm_matrix), "transcript_id")
con <- file(out_file, "w")
writeLines(paste(sample_cols, collapse = "\t"), con)
write.table(tpm_matrix[, c("transcript_id", sample_cols)], con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
close(con)

cat("Wrote TPM matrix:", nrow(tpm_matrix), "transcripts x", length(sample_cols), "samples ->", out_file, "\n")
