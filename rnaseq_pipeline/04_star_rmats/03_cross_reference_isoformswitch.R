# ---------------------------------------------------------
# rMATS, Stage 3: cross-reference rMATS's significant-gene sets (event-level
# splicing calls) against each IsoformSwitchAnalyzeR track's significant-gene
# sets (isoform-level switch calls), as a concordance check between methods.
#
# Adapted from katayama_chd8_isoform_analysis/01_scripts/04_star_rmats/03_cross_reference_isoformswitch.R:
#  - Loops over all 9 stage x cohort combos (E12.5, E12.5_male, E12.5_female,
#    ...) discovered from rMATS's own output subfolders, instead of a
#    hardcoded 6-stage list - this dataset has a cohort axis katayama's never
#    had.
#  - Only 2 tracks exist for this project: Gencode and StringTie (no
#    StringTie_Filtered track was built here - that's katayama's separate
#    06_star_stringtie_isoformswitch_filtered track, out of scope unless
#    asked for).
#  - Reads "*_All_Significant_Genes.csv" (added to save_stage_summary() in
#    ../_lib/isoform_switch_helpers.R specifically for this), NOT the
#    Top-20-truncated "*_Top_20_Genes.csv" katayama's version uses. A combo with
#    >20 significant genes would be silently undercounted by Top-20, and the PDF
#    switch-plot-filename-scraping fallback katayama's version uses for that
#    case is explicitly unsafe for tracks that get re-run
#    (isoformSwitchAnalysisPart2() never clears old plots first) - both
#    Gencode and StringTie tracks here HAVE been re-run while debugging
#    IsoformSwitchAnalyzeR internal errors, so that fallback was not an
#    option worth relying on.
#
# Run 02_filter_rmats_significant.R first (needs its significant_genes_JC.csv
# per combo), and make sure both ISA tracks' Part 2 has been (re-)run since
# the _lib helper update so *_All_Significant_Genes.csv actually exists.
# ---------------------------------------------------------
suppressMessages(library(data.table))
setDTthreads(1)

PROJECT_DIR <- "../.."
RMATS_DIR   <- file.path(PROJECT_DIR, "07_downstream_analysis", "rmats")
OUT_DIR     <- file.path(PROJECT_DIR, "07_downstream_analysis", "rmats_isoformswitch_crossref")
COUNT_TYPE  <- "JC"

TRACKS <- list(
  Gencode   = file.path(PROJECT_DIR, "07_downstream_analysis", "isoform_switch_analyze_R_gencode"),
  StringTie = file.path(PROJECT_DIR, "07_downstream_analysis", "isoform_switch_analyze_R_stringtie")
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

combos <- basename(list.dirs(RMATS_DIR, recursive = FALSE))
cat("Combos found:", paste(combos, collapse = ", "), "\n")

rmats_genes_for_combo <- function(combo) {
  f <- file.path(RMATS_DIR, combo, paste0("significant_genes_", COUNT_TYPE, ".csv"))
  if (!file.exists(f)) return(character(0))
  fread(f, header = TRUE)$geneSymbol
}

switch_genes_for_track_combo <- function(track_dir, combo) {
  combo_dir <- file.path(track_dir, paste0("Isoform_Output_", combo))
  all_genes_file <- file.path(combo_dir, paste0(combo, "_All_Significant_Genes.csv"))
  if (!file.exists(all_genes_file)) return(character(0))
  sort(unique(fread(all_genes_file)$gene_name))
}

summary_rows <- list()

for (combo in combos) {
  cat("=== Combo:", combo, "===\n")

  gene_sets <- c(
    list(rMATS = rmats_genes_for_combo(combo)),
    lapply(TRACKS, switch_genes_for_track_combo, combo = combo)
  )
  cat("  Set sizes:", paste(names(gene_sets), lengths(gene_sets), sep = "=", collapse = ", "), "\n")

  all_genes <- sort(unique(unlist(gene_sets)))
  if (length(all_genes) == 0) {
    cat("  No genes in any set for", combo, "- skipping overlap matrix.\n")
  } else {
    overlap <- data.table(Gene = all_genes)
    for (nm in names(gene_sets)) overlap[[nm]] <- all_genes %in% gene_sets[[nm]]
    setorderv(overlap, c("rMATS", names(TRACKS)), order = -1L)
    fwrite(overlap, file.path(OUT_DIR, paste0(combo, "_gene_overlap_matrix.csv")))
  }

  row <- list(Combo = combo,
              n_rMATS = length(gene_sets$rMATS),
              n_Gencode = length(gene_sets$Gencode),
              n_StringTie = length(gene_sets$StringTie),
              n_rMATS_and_Gencode = length(intersect(gene_sets$rMATS, gene_sets$Gencode)),
              n_rMATS_and_StringTie = length(intersect(gene_sets$rMATS, gene_sets$StringTie)))
  summary_rows[[combo]] <- row
}

summary_dt <- rbindlist(summary_rows)
summary_file <- file.path(OUT_DIR, "crossref_summary.csv")
fwrite(summary_dt, summary_file)

cat("\n=== Cross-reference summary ===\n")
print(summary_dt)
cat("\nWrote per-combo overlap matrices and", summary_file, "\n")
