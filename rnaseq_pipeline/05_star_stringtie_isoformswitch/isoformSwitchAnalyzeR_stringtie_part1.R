# ---------------------------------------------------------
# Track 5 (StringTie-merged, novel isoforms), Part 1: import Salmon quant
# (against the StringTie-merged index) + the StringTie-merged annotation,
# run isoformSwitchAnalysisPart1 (outputSequences = TRUE), save each
# stage x cohort's switchAnalyzeRlist to disk for Part 2 to pick back up
# after CPC2/HMMER run.
#
# Loops over all 3 stages x all 3 cohorts (all/male/female), same as
# ../03_salmon_gencode_isoformswitch/isoformSwitchAnalyzeR_gencode_part1.R -
# see that file's header for why (user wants pooled + sex-split side by side).
#
# Flow: 05_run_salmon_quant_stringtie.sh -> THIS SCRIPT ->
#       07_run_cpc2_analysis_stringtie.sh -> 08_run_hmmer_analysis_stringtie.sh
#       -> isoformSwitchAnalyzeR_stringtie_part2.R
# ---------------------------------------------------------
source("../_lib/isoform_switch_helpers.R")

PROJECT_DIR <- "../.."
COHORTS <- c("all", "male", "female")

SALMON_DIR <- file.path(PROJECT_DIR, "06_quantification", "salmon_quants_stringtie")
GTF_PATH   <- file.path(PROJECT_DIR, "06_quantification", "stringtie_merged", "stringtie_merged.gtf")
FASTA_PATH <- file.path(PROJECT_DIR, "06_quantification", "stringtie_merged", "stringtie_merged_transcripts.fa")
OUTPUT_BASE_DIR <- file.path(PROJECT_DIR, "07_downstream_analysis", "isoform_switch_analyze_R_stringtie")

# stringtie_merged.gtf has no CDS records (StringTie assembles transcripts, it
# doesn't predict ORFs), so Part 1 needs a separately-supplied annotated GTF to
# pull known ORFs from for the transcripts that match GENCODE; the remaining
# novel StringTie transcripts get their ORFs predicted directly from sequence.
ORF_REFERENCE_GTF <- file.path(PROJECT_DIR, "03_references", "gencode_annotation", "gencode.vM39.annotation.gtf")

coldata_path <- file.path(PROJECT_DIR, "00_raw_data", "ena", "PRJNA1141139", "coldata.csv")

run_stage_part1 <- function(stage, cohort, design) {
  cat("\n=======================================================\n")
  cat("STAGE:", stage, " COHORT:", cohort, "(Part 1)\n")
  cat("=======================================================\n")

  output_folder <- stage_output_folder(OUTPUT_BASE_DIR, stage, cohort)
  dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)

  switch_list <- import_stage_switch_list(stage, design, SALMON_DIR, GTF_PATH, FASTA_PATH)
  switch_list <- run_part1_no_native_orf(
    switch_list, output_folder,
    path_to_gtf = ORF_REFERENCE_GTF, output_sequences = TRUE
  )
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
    # Any single combo can hit an uncaught error deep inside
    # IsoformSwitchAnalyzeR's own internals (seen in practice: a data.frame
    # column-count mismatch inside analyzeNovelIsoformORF() for one specific
    # combo) that run_switch_test()'s narrower catch doesn't cover. Under
    # `R --slave --vanilla`, an uncaught error here would silently kill every
    # remaining stage x cohort combo in the loop while the job still exits 0
    # - the same failure class already hit twice before for other reasons
    # (see _lib/isoform_switch_helpers.R). Catching broadly at this outer
    # loop level, instead of trying to anticipate each internal package bug
    # one at a time, means one bad combo is logged and skipped rather than
    # taking the other 8 down with it.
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
cat("Next: run 07_run_cpc2_analysis_stringtie.sh and 08_run_hmmer_analysis_stringtie.sh,\n")
cat("then isoformSwitchAnalyzeR_stringtie_part2.R.\n")
cat("=======================================================\n")
