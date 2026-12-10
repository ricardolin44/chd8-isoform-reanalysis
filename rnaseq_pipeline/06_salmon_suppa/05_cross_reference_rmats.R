# ---------------------------------------------------------
# Track 6, Step 5: cross-reference rMATS's significant-gene sets (event-level
# splicing calls) against SUPPA2's significant-gene sets (event-level PSI
# calls), as a concordance check between the two methods. Same idea and
# style as ../04_star_rmats/03_cross_reference_isoformswitch.R, which does
# the analogous comparison against the IsoformSwitchAnalyzeR tracks.
#
# Loops over all 9 stage x cohort combos (E12.5, E12.5_male, E12.5_female,
# ...) discovered from rMATS's own output subfolders, same pattern as
# ../04_star_rmats/02_filter_rmats_significant.R.
#
# Significance thresholds mirror ../04_star_rmats/02_filter_rmats_significant.R
# exactly (FDR/p <= 0.05, |delta PSI| >= 0.1), so "significant" means the same
# thing on both sides.
#
# SUPPA2's .dpsi files identify events by Ensembl gene ID; rMATS's
# significant_genes_JC.csv uses gene SYMBOL - mapped via this project's own
# gencode.vM39.gene_id_to_symbol.tsv (built directly from the GTF during the
# DESeq2 track) rather than re-deriving from a DESeq2 results CSV, since that
# map already exists and isn't tied to any one stage's DESeq2 output existing.
#
# Run 03_run_suppa_psi.sh + 04_run_suppa_diffsplice.sh (SUPPA) and
# ../04_star_rmats/02_filter_rmats_significant.R (rMATS) first.
# ---------------------------------------------------------
suppressMessages(library(data.table))
setDTthreads(1)

PROJECT_DIR <- "../.."
RMATS_DIR   <- file.path(PROJECT_DIR, "07_downstream_analysis", "rmats")
SUPPA_DIR   <- file.path(PROJECT_DIR, "07_downstream_analysis", "suppa")
OUT_DIR     <- file.path(PROJECT_DIR, "07_downstream_analysis", "rmats_suppa_crossref")
COUNT_TYPE  <- "JC"

EVENT_TYPES <- c("SE", "A5", "A3", "MX", "RI", "AF", "AL")

PVAL_CUTOFF <- 0.05
DPSI_CUTOFF <- 0.2

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

combos <- basename(list.dirs(RMATS_DIR, recursive = FALSE))
cat("Combos found:", paste(combos, collapse = ", "), "\n")

gene_id_to_symbol_tbl <- fread(
  file.path(PROJECT_DIR, "03_references", "gencode_annotation", "gencode.vM39.gene_id_to_symbol.tsv"),
  header = FALSE, col.names = c("GENEID", "SYMBOL")
)
gene_id_to_symbol <- setNames(gene_id_to_symbol_tbl$SYMBOL, gene_id_to_symbol_tbl$GENEID)

rmats_genes_for_combo <- function(combo) {
  f <- file.path(RMATS_DIR, combo, paste0("significant_genes_", COUNT_TYPE, ".csv"))
  if (!file.exists(f)) return(character(0))
  fread(f, header = TRUE)$geneSymbol
}

# .dpsi files have one fewer header field than data fields (SUPPA2's own
# convention). fread's header=TRUE auto-detection mishandles this (shifts by
# a full row); header=FALSE, skip=1 with fixed column names avoids it - same
# fix as katayama's version of this script.
suppa_genes_for_combo <- function(combo) {
  gene_ids <- character(0)
  for (event_type in EVENT_TYPES) {
    f <- file.path(SUPPA_DIR, combo, paste0(combo, "_", event_type, "_diffsplice.dpsi"))
    if (!file.exists(f)) next
    dt <- fread(f, header = FALSE, skip = 1)
    setnames(dt, c("event_id", "dPSI", "pval"))
    sig <- dt[!is.na(pval) & pval <= PVAL_CUTOFF & !is.na(dPSI) & abs(dPSI) >= DPSI_CUTOFF]
    if (nrow(sig) == 0) next
    gene_ids <- c(gene_ids, sub(";.*$", "", sig$event_id))
  }
  symbols <- gene_id_to_symbol[unique(gene_ids)]
  sort(unique(symbols[!is.na(symbols)]))
}

summary_rows <- list()

for (combo in combos) {
  cat("=== Combo:", combo, "===\n")

  gene_sets <- list(
    rMATS = rmats_genes_for_combo(combo),
    SUPPA = suppa_genes_for_combo(combo)
  )
  cat("  Set sizes:", paste(names(gene_sets), lengths(gene_sets), sep = "=", collapse = ", "), "\n")

  all_genes <- sort(unique(unlist(gene_sets)))
  if (length(all_genes) == 0) {
    cat("  No genes in either set for", combo, "- skipping overlap matrix.\n")
  } else {
    overlap <- data.table(Gene = all_genes)
    for (nm in names(gene_sets)) overlap[[nm]] <- all_genes %in% gene_sets[[nm]]
    setorderv(overlap, c("rMATS", "SUPPA"), order = -1L)
    fwrite(overlap, file.path(OUT_DIR, paste0(combo, "_gene_overlap_matrix.csv")))
  }

  summary_rows[[combo]] <- list(
    Combo = combo,
    n_rMATS = length(gene_sets$rMATS),
    n_SUPPA = length(gene_sets$SUPPA),
    n_rMATS_and_SUPPA = length(intersect(gene_sets$rMATS, gene_sets$SUPPA)),
    n_rMATS_only = length(setdiff(gene_sets$rMATS, gene_sets$SUPPA)),
    n_SUPPA_only = length(setdiff(gene_sets$SUPPA, gene_sets$rMATS))
  )
}

summary_dt <- rbindlist(summary_rows)
summary_file <- file.path(OUT_DIR, "crossref_summary.csv")
fwrite(summary_dt, summary_file)

cat("\n=== Cross-reference summary ===\n")
print(summary_dt)
cat("\nWrote per-combo overlap matrices and", summary_file, "\n")
