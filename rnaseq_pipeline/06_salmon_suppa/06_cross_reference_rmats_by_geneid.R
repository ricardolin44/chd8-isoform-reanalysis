# ---------------------------------------------------------
# Track 6, Step 6: same rMATS-vs-SUPPA concordance check as
# 05_cross_reference_rmats.R, but keyed on Ensembl GeneID (ENSMUSG
# accession) instead of gene SYMBOL.
#
# 05_cross_reference_rmats.R converts SUPPA's native GeneID (parsed from
# its event_id) to SYMBOL via gencode.vM39.gene_id_to_symbol.tsv, then
# intersects against rMATS's own geneSymbol column. That map has 299
# SYMBOL collisions out of 78,289 GENEIDs (multiple ENSMUSG accessions
# sharing one symbol) - a small but real source of potential
# false-positive/false-negative overlap under a symbol-keyed join. Both
# rMATS's significant_events_JC.csv and SUPPA's event_id already carry
# proper versioned ENSMUSG IDs natively (confirmed matching version
# suffixes, both derived from the same gencode.vM39.annotation.gtf), so
# no ID translation is needed at all here - just compare GeneID sets
# directly.
#
# Run 02_filter_rmats_significant.R (rMATS) and 03/04 (SUPPA) first, same
# as 05_cross_reference_rmats.R.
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

# kept only for annotating output with a readable symbol column - not used
# for the join/overlap logic itself
gene_id_to_symbol_tbl <- fread(
  file.path(PROJECT_DIR, "03_references", "gencode_annotation", "gencode.vM39.gene_id_to_symbol.tsv"),
  header = FALSE, col.names = c("GENEID", "SYMBOL")
)
gene_id_to_symbol <- setNames(gene_id_to_symbol_tbl$SYMBOL, gene_id_to_symbol_tbl$GENEID)

rmats_geneids_for_combo <- function(combo) {
  f <- file.path(RMATS_DIR, combo, paste0("significant_events_", COUNT_TYPE, ".csv"))
  if (!file.exists(f)) return(character(0))
  sort(unique(fread(f, header = TRUE)$GeneID))
}

# .dpsi files have one fewer header field than data fields (SUPPA2's own
# convention) - same fread(header=FALSE, skip=1) fix as 05_cross_reference_rmats.R.
suppa_geneids_for_combo <- function(combo) {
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
  sort(unique(gene_ids))
}

summary_rows <- list()

for (combo in combos) {
  cat("=== Combo:", combo, "===\n")

  gene_sets <- list(
    rMATS = rmats_geneids_for_combo(combo),
    SUPPA = suppa_geneids_for_combo(combo)
  )
  cat("  Set sizes:", paste(names(gene_sets), lengths(gene_sets), sep = "=", collapse = ", "), "\n")

  all_geneids <- sort(unique(unlist(gene_sets)))
  if (length(all_geneids) == 0) {
    cat("  No genes in either set for", combo, "- skipping overlap matrix.\n")
  } else {
    overlap <- data.table(GeneID = all_geneids)
    overlap[, SYMBOL := gene_id_to_symbol[GeneID]]
    for (nm in names(gene_sets)) overlap[[nm]] <- all_geneids %in% gene_sets[[nm]]
    setorderv(overlap, c("rMATS", "SUPPA"), order = -1L)
    fwrite(overlap, file.path(OUT_DIR, paste0(combo, "_gene_overlap_matrix_by_geneid.csv")))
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
summary_file <- file.path(OUT_DIR, "crossref_summary_by_geneid.csv")
fwrite(summary_dt, summary_file)

cat("\n=== Cross-reference summary (by GeneID) ===\n")
print(summary_dt)
cat("\nWrote per-combo overlap matrices and", summary_file, "\n")
