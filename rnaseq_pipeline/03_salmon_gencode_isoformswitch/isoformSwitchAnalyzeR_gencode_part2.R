# ---------------------------------------------------------
# Track 3 (GENCODE-only), Part 2: reload each stage x cohort's
# switchList_part1.rds, annotate with CPC2/Pfam results, run
# isoformSwitchAnalysisPart2, and write the final plots/summaries.
#
# Discovers stage x cohort combos directly from whichever Isoform_Output_*
# folders Part 1 actually created (list.dirs), so this doesn't need its own
# COHORTS loop - naturally picks up all/male/female alike.
#
# Run isoformSwitchAnalyzeR_gencode_part1.R, then 02_run_cpc2_analysis_gencode.sh
# and 03_run_hmmer_analysis_gencode.sh, before running this.
# ---------------------------------------------------------
source("../_lib/isoform_switch_helpers.R")

PROJECT_DIR <- "../.."
# isoformSwitchAnalysisPart2()'s own default consequencesToAnalyze includes
# 9 categories (checked directly: formals(isoformSwitchAnalysisPart2) in the
# installed v2.10.0) - this project's driver had narrowed it to 5, silently
# dropping domain_isotype, IDR_identified, IDR_type, and
# signal_peptide_identified. domain_isotype added back here (free - reuses
# the Pfam results already on disk from 03_run_hmmer_analysis_gencode.sh, no
# new external tool needed). IDR_identified/IDR_type and
# signal_peptide_identified still excluded: both need external tool runs
# (IUPred2A, SignalP) gated behind academic license/registration forms that
# can't be completed on the user's behalf - out of scope until the user
# supplies those results directly.
CONSEQUENCES_TO_ANALYZE <- c(
  "intron_retention", "coding_potential", "ORF_seq_similarity",
  "NMD_status", "domains_identified", "domain_isotype"
)

OUTPUT_BASE_DIR <- file.path(PROJECT_DIR, "07_downstream_analysis", "isoform_switch_analyze_R_gencode")

stage_folders <- list.dirs(OUTPUT_BASE_DIR, recursive = FALSE)
combo_names <- sub("^Isoform_Output_", "", basename(stage_folders))

cat("Stage x cohort combos with Part 1 output:", paste(combo_names, collapse = ", "), "\n")

run_combo_part2 <- function(combo_name, output_folder) {
  cat("\n=======================================================\n")
  cat("COMBO:", combo_name, "(Part 2)\n")
  cat("=======================================================\n")

  rds_file <- file.path(output_folder, "switchList_part1.rds")

  if (!file.exists(rds_file)) {
    cat("No switchList_part1.rds for", combo_name, "- did Part 1 run? Skipping.\n")
    return(NULL)
  }
  switch_list <- readRDS(rds_file)

  switch_list <- add_cpc2_pfam_annotation(switch_list, output_folder, combo_name)
  if (is.null(switch_list)) return(NULL)

  switch_list <- isoformSwitchAnalysisPart2(
    switchAnalyzeRlist    = switch_list,
    consequencesToAnalyze = CONSEQUENCES_TO_ANALYZE,
    pathToOutput          = paste0(output_folder, "/")
  )

  save_top_switch_plots(
    switch_list, file.path(output_folder, "Final_Plots"), combo_name,
    "Final_Top", n = 10, filter_for_consequences = TRUE
  )
  save_stage_summary(switch_list, output_folder, combo_name)
  save_enrichment_plots(switch_list, output_folder, combo_name)

  switch_list
}

final_results <- setNames(
  Map(run_combo_part2, combo_names, stage_folders),
  combo_names
)
final_results <- Filter(Negate(is.null), final_results)

cat("\n=======================================================\n")
cat("PART 2 COMPLETE. Fully analyzed combos:", paste(names(final_results), collapse = ", "), "\n")
cat("=======================================================\n")


