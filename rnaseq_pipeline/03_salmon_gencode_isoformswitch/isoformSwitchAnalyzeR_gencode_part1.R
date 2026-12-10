# ---------------------------------------------------------
# Track 3 (GENCODE-only), Part 1: import Salmon quant + GENCODE annotation,
# run isoformSwitchAnalysisPart1 (outputSequences = TRUE), save each
# stage x cohort's switchAnalyzeRlist to disk for Part 2 to pick back up
# after CPC2/HMMER run.
#
# Loops over all 3 developmental stages (E12.5, E17.5, P25) x 4 cohorts:
# all (sex-pooled, no covariate), male, female (sex-split, n=3/genotype),
# and sexcov (sex-pooled, n=6/genotype, sex included as a designMatrix
# covariate). "all" and "sexcov" use the identical 12-sample set per stage -
# sexcov only differs by adding the sex column, isolating the effect of
# properly modeling sex rather than re-litigating sample selection.
#
# sexcov was added after "all" (pooled, no covariate) came back with zero
# significant switches at every stage while male/female (sex-split) each
# found real hits: that's not evidence of no splicing signal, it's the
# textbook symptom of an unmodeled covariate inflating residual variance in
# DEXSeq/satuRn's per-condition dispersion/variance estimate and burying the
# genotype effect. sexcov is the properly-specified pooled test - see
# build_design_table()'s sex_filter="sexcov" branch in
# _lib/isoform_switch_helpers.R for exactly how the sex column is threaded
# through to the actual DEXSeq/satuRn call.
#
# Flow: 01_data_prep salmon quant (vM39) -> THIS SCRIPT ->
#       02_run_cpc2_analysis_gencode.sh -> 03_run_hmmer_analysis_gencode.sh
#       -> isoformSwitchAnalyzeR_gencode_part2.R
# ---------------------------------------------------------
source("../_lib/isoform_switch_helpers.R")

PROJECT_DIR <- "../.."
COHORTS <- c("all", "male", "female", "sexcov")

SALMON_DIR <- file.path(PROJECT_DIR, "06_quantification", "salmon_quants")
GTF_PATH   <- file.path(PROJECT_DIR, "03_references", "gencode_annotation", "gencode.vM39.annotation.gtf")
FASTA_PATH <- file.path(PROJECT_DIR, "03_references", "gencode_annotation", "gencode.vM39.transcripts.fa")
OUTPUT_BASE_DIR <- file.path(PROJECT_DIR, "07_downstream_analysis", "isoform_switch_analyze_R_gencode")

coldata_path <- file.path(PROJECT_DIR, "00_raw_data", "ena", "PRJNA1141139", "coldata.csv")

run_stage_part1 <- function(stage, cohort, design) {
  cat("\n=======================================================\n")
  cat("STAGE:", stage, " COHORT:", cohort, "(Part 1)\n")
  cat("=======================================================\n")

  output_folder <- stage_output_folder(OUTPUT_BASE_DIR, stage, cohort)
  dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

  switch_list <- import_stage_switch_list(stage, design, SALMON_DIR, GTF_PATH, FASTA_PATH)
  switch_list <- run_part1(switch_list, output_folder, output_sequences = TRUE)
  if (is.null(switch_list)) {
    cat("Part 1 found 0 significant switches for", stage, cohort, "- skipping.\n")
    return(NULL)
  }

  save_top_switch_plots(switch_list, output_folder, stage, "Top", n = 10, filter_for_consequences = FALSE)
  saveRDS(switch_list, file.path(output_folder, "switchList_part1.rds"))
  cat("Saved switchList_part1.rds for", stage, cohort, "- ready for CPC2/HMMER + Part 2.\n")

  switch_list
}

all_results <- list()
for (cohort in COHORTS) {
  metadata <- build_design_table(coldata_path, sex_filter = cohort)
  design <- metadata$design
  stages <- metadata$stages

  cat("\n#######################################################\n")
  cat("COHORT:", cohort, "- stages to analyze:", paste(stages, collapse = ", "), "\n")
  cat("#######################################################\n")

  for (stage in stages) {
    key <- paste0(stage, "_", cohort)
    # Defensive catch-all: an uncaught error inside IsoformSwitchAnalyzeR's
    # own internals for any single combo would otherwise silently kill every
    # remaining combo under `R --slave --vanilla` (job still exits 0) - seen
    # in practice for the StringTie track (analyzeNovelIsoformORF() data.frame
    # bug) and worth guarding here too even though this GENCODE track hasn't
    # hit it, since both tracks share the same per-combo loop shape.
    all_results[[key]] <- tryCatch(
      run_stage_part1(stage, cohort, design),
      error = function(e) {
        cat("\n*** UNCAUGHT ERROR for", stage, cohort, "- skipping this combo ***\n")
        cat("Error message:", conditionMessage(e), "\n\n")
        NULL
      }
    )
  }
}

all_results <- Filter(Negate(is.null), all_results)

cat("\n=======================================================\n")
cat("PART 1 COMPLETE. Stage x cohort combos with significant switches:", paste(names(all_results), collapse = ", "), "\n")
cat("Next: run 02_run_cpc2_analysis_gencode.sh and 03_run_hmmer_analysis_gencode.sh,\n")
cat("then isoformSwitchAnalyzeR_gencode_part2.R.\n")
cat("=======================================================\n")
