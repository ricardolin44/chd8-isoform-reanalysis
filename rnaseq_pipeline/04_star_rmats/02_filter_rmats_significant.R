# ---------------------------------------------------------
# rMATS, Stage 2: filter each stage x cohort's 5 event-type tables
# (SE/A5SS/A3SS/MXE/RI) down to statistically + biologically significant
# differential-splicing events, then summarize per combo and across combos.
#
# Adapted from katayama_chd8_isoform_analysis/01_scripts/04_star_rmats/02_filter_rmats_significant.R:
#  - Loops over stage x cohort combos (E12.5, E12.5_male, E12.5_female, ...)
#    discovered directly from 07_downstream_analysis/rmats/'s own
#    subfolders (what 01_run_rmats.sh's task array actually created) rather
#    than a hardcoded STAGES vector, since this dataset also has a cohort
#    (all/male/female) axis katayama's never had.
#  - b1 = Chd8_het, b2 = WT (see 01_run_rmats.sh), so
#    IncLevelDifference = Chd8_het_inclusion - WT_inclusion.
#
# Uses the JC (junction-counts-only) tables, same rationale as katayama: more
# conservative for exon-skipping-type events than JCEC.
#
# Files here are tiny (KB-scale text tables) - this runs directly on the
# login node in seconds, no qsub needed.
#
# Run 01_run_rmats.sh (all 9 tasks) first.
# ---------------------------------------------------------
suppressMessages(library(data.table))
setDTthreads(1)  # see kerschbamer's 02_filter_rmats_significant.R - avoids
                  # data.table's auto-threaded fread/fwrite fork/EAGAIN
                  # crashes under login-node contention

PROJECT_DIR <- "../.."
RMATS_DIR   <- file.path(PROJECT_DIR, "07_downstream_analysis", "rmats")

EVENT_TYPES <- c("SE", "A5SS", "A3SS", "MXE", "RI")
COUNT_TYPE  <- "JC"    # "JC" or "JCEC"

FDR_CUTOFF  <- 0.05
DPSI_CUTOFF <- 0.2     # min |IncLevelDifference|

KEEP_COLS <- c("EventType", "GeneID", "geneSymbol", "chr", "strand",
               "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDifference")

combo_dirs <- list.dirs(RMATS_DIR, recursive = FALSE)
combos <- basename(combo_dirs)
cat("Combos found:", paste(combos, collapse = ", "), "\n")

read_event_table <- function(combo, event_type) {
  path <- file.path(RMATS_DIR, combo, paste0(event_type, ".MATS.", COUNT_TYPE, ".txt"))
  if (!file.exists(path)) return(NULL)
  dt <- fread(path, header = TRUE, sep = "\t", na.strings = "NA", quote = "\"")
  if (nrow(dt) == 0) return(NULL)
  dt[, EventType := event_type]
  dt[, intersect(KEEP_COLS, names(dt)), with = FALSE]
}

summarize_combo <- function(combo) {
  cat("=== Combo:", combo, "===\n")
  event_list <- lapply(EVENT_TYPES, function(et) read_event_table(combo, et))
  events <- rbindlist(Filter(Negate(is.null), event_list), fill = TRUE)
  if (is.null(events) || nrow(events) == 0) {
    cat("  No event tables found for", combo, "- skipping.\n")
    return(NULL)
  }

  sig <- events[!is.na(FDR) & FDR <= FDR_CUTOFF &
                !is.na(IncLevelDifference) & abs(IncLevelDifference) >= DPSI_CUTOFF]
  sig <- sig[order(FDR, -abs(IncLevelDifference))]

  combo_dir <- file.path(RMATS_DIR, combo)
  fwrite(sig, file.path(combo_dir, paste0("significant_events_", COUNT_TYPE, ".csv")))

  sig_genes <- sort(unique(sig$geneSymbol))
  fwrite(data.table(geneSymbol = sig_genes),
         file.path(combo_dir, paste0("significant_genes_", COUNT_TYPE, ".csv")))

  cat("  Significant events:", nrow(sig), "| unique genes:", length(sig_genes), "\n")

  list(counts_by_type = sig[, .N, by = EventType], genes = sig_genes)
}

results <- setNames(lapply(combos, summarize_combo), combos)
results <- Filter(Negate(is.null), results)

cat("\n=== Building cross-combo/type significant-event count matrix ===\n")
long_counts <- rbindlist(lapply(names(results), function(s) {
  ct <- results[[s]]$counts_by_type
  full <- data.table(EventType = EVENT_TYPES)
  merged <- merge(full, ct, by = "EventType", all.x = TRUE)
  merged[is.na(N), N := 0L]
  merged[, Combo := s]
  merged
}))
count_matrix <- dcast(long_counts, Combo ~ EventType, value.var = "N")
setcolorder(count_matrix, c("Combo", EVENT_TYPES))
count_matrix[, Total := rowSums(.SD), .SDcols = EVENT_TYPES]

count_file <- file.path(RMATS_DIR, paste0("significant_event_counts_", COUNT_TYPE, ".csv"))
fwrite(count_matrix, count_file)
cat("Wrote", count_file, "\n")
print(count_matrix)

cat("\n=== Finding genes with significant splicing in multiple combos ===\n")
gene_combo_list <- rbindlist(lapply(names(results), function(s) {
  genes <- results[[s]]$genes
  if (length(genes) == 0) return(NULL)
  data.table(geneSymbol = genes, Combo = s)
}))

shared_file <- file.path(RMATS_DIR, paste0("shared_significant_genes_", COUNT_TYPE, ".csv"))
if (nrow(gene_combo_list) > 0) {
  shared <- gene_combo_list[, .(Total_Combos = .N, Combos = paste(sort(Combo), collapse = " | ")), by = geneSymbol]
  shared <- shared[Total_Combos > 1]
  setorder(shared, -Total_Combos, geneSymbol)
  fwrite(shared, shared_file)
  cat("Genes significant in >1 combo:", nrow(shared), "-> wrote", shared_file, "\n")
} else {
  cat("No significant genes in any combo - nothing to share.\n")
}

cat("\nDone.\n")
