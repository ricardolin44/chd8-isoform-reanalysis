# ---------------------------------------------------------
# Track 5 (StringTie-merged, novel isoforms), Part 2: reload each stage x
# cohort's switchList_part1.rds, annotate with CPC2/Pfam results, run
# isoformSwitchAnalysisPart2, and write the final plots/summaries.
#
# Discovers stage x cohort combos directly from whichever Isoform_Output_*
# folders Part 1 actually created, same as the gencode track's Part 2.
#
# Run isoformSwitchAnalyzeR_stringtie_part1.R, then 07_run_cpc2_analysis_stringtie.sh
# and 08_run_hmmer_analysis_stringtie.sh, before running this.
# ---------------------------------------------------------
source("../_lib/isoform_switch_helpers.R")

PROJECT_DIR <- "../.."
# See ../03_salmon_gencode_isoformswitch/isoformSwitchAnalyzeR_gencode_part2.R
# for why domain_isotype was added and IDR/signal_peptide were not.
CONSEQUENCES_TO_ANALYZE <- c(
  "intron_retention", "coding_potential", "ORF_seq_similarity",
  "NMD_status", "domains_identified", "domain_isotype"
)

OUTPUT_BASE_DIR <- file.path(PROJECT_DIR, "07_downstream_analysis", "isoform_switch_analyze_R_stringtie")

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
