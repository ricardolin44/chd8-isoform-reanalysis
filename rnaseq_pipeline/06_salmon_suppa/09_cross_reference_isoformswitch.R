# ---------------------------------------------------------
# SUPPA vs IsoformSwitchAnalyzeR (Gencode + StringTie) significant-gene
# overlap, sex-split combos only (E12.5/E17.5/P25 x male/female).
#
# No existing script does this direct comparison - 05_cross_reference_rmats.R
# compares SUPPA against rMATS, 04_star_rmats/03_cross_reference_isoformswitch.R
# compares rMATS against ISA, but nothing crosses SUPPA against ISA directly.
# Gene-set loaders are duplicated from those two scripts rather than shared,
# consistent with how every cross-reference script in this project is
# self-contained (see 04_star_rmats/04_cross_reference_sex_split.R's header
# for the same rationale).
#
# Restricted to sex-split combos only; pooled cohorts are not compared in
# this script.
#
# Run 03/04_run_suppa_*.sh and both ISA tracks' Part 2 first.
# ---------------------------------------------------------
suppressMessages(library(data.table))
setDTthreads(1)

PROJECT_DIR <- "../.."
SUPPA_DIR   <- file.path(PROJECT_DIR, "07_downstream_analysis", "suppa")
OUT_DIR     <- file.path(PROJECT_DIR, "07_downstream_analysis", "suppa_isoformswitch_crossref")

STAGES <- c("E12.5", "E17.5", "P25")
COHORTS <- c("male", "female")
COMBOS <- as.vector(outer(STAGES, COHORTS, function(s, c) paste0(s, "_", c)))

EVENT_TYPES <- c("SE", "A5", "A3", "MX", "RI", "AF", "AL")
PVAL_CUTOFF <- 0.05
DPSI_CUTOFF <- 0.2

ISA_TRACKS <- list(
  Gencode   = file.path(PROJECT_DIR, "07_downstream_analysis", "isoform_switch_analyze_R_gencode"),
  StringTie = file.path(PROJECT_DIR, "07_downstream_analysis", "isoform_switch_analyze_R_stringtie")
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

gene_id_to_symbol_tbl <- fread(
  file.path(PROJECT_DIR, "03_references", "gencode_annotation", "gencode.vM39.gene_id_to_symbol.tsv"),
  header = FALSE, col.names = c("GENEID", "SYMBOL")
)
gene_id_to_symbol <- setNames(gene_id_to_symbol_tbl$SYMBOL, gene_id_to_symbol_tbl$GENEID)

# .dpsi files have one fewer header field than data fields (SUPPA2's own
# convention) - header=FALSE, skip=1 with fixed column names, same fix as
# every other SUPPA-reading script in this project.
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

isa_genes_for_track_combo <- function(track_dir, combo) {
  combo_dir <- file.path(track_dir, paste0("Isoform_Output_", combo))
  all_genes_file <- file.path(combo_dir, paste0(combo, "_All_Significant_Genes.csv"))
  if (!file.exists(all_genes_file)) return(character(0))
  sort(unique(fread(all_genes_file)$gene_name))
}

summary_rows <- list()

for (combo in COMBOS) {
  cat("=== Combo:", combo, "===\n")

  gene_sets <- c(
    list(SUPPA = suppa_genes_for_combo(combo)),
    lapply(ISA_TRACKS, isa_genes_for_track_combo, combo = combo)
  )
  cat("  Set sizes:", paste(names(gene_sets), lengths(gene_sets), sep = "=", collapse = ", "), "\n")

  all_genes <- sort(unique(unlist(gene_sets)))
  if (length(all_genes) == 0) {
    cat("  No genes in any set for", combo, "- skipping overlap matrix.\n")
  } else {
    overlap <- data.table(Gene = all_genes)
    for (nm in names(gene_sets)) overlap[[nm]] <- all_genes %in% gene_sets[[nm]]
    setorderv(overlap, names(gene_sets), order = -1L)
    fwrite(overlap, file.path(OUT_DIR, paste0(combo, "_gene_overlap_matrix.csv")))
  }

  summary_rows[[combo]] <- list(
    Combo = combo,
    n_SUPPA = length(gene_sets$SUPPA),
    n_Gencode = length(gene_sets$Gencode),
    n_StringTie = length(gene_sets$StringTie),
    n_SUPPA_and_Gencode = length(intersect(gene_sets$SUPPA, gene_sets$Gencode)),
    n_SUPPA_and_StringTie = length(intersect(gene_sets$SUPPA, gene_sets$StringTie)),
    n_all_three = length(Reduce(intersect, gene_sets))
  )
}

summary_dt <- rbindlist(summary_rows)
summary_file <- file.path(OUT_DIR, "crossref_summary.csv")
fwrite(summary_dt, summary_file)

cat("\n=== SUPPA vs IsoformSwitchAnalyzeR (sex-split) cross-reference summary ===\n")
print(summary_dt)
cat("\nWrote per-combo overlap matrices and", summary_file, "\n")

overlap_genes <- rbindlist(lapply(COMBOS, function(combo) {
  suppa <- suppa_genes_for_combo(combo)
  gencode <- isa_genes_for_track_combo(ISA_TRACKS$Gencode, combo)
  stringtie <- isa_genes_for_track_combo(ISA_TRACKS$StringTie, combo)
  rows <- list()
  g1 <- intersect(suppa, gencode)
  if (length(g1) > 0) rows[["Gencode"]] <- data.table(combo = combo, track = "Gencode", gene = g1)
  g2 <- intersect(suppa, stringtie)
  if (length(g2) > 0) rows[["StringTie"]] <- data.table(combo = combo, track = "StringTie", gene = g2)
  rbindlist(rows)
}))
overlap_genes_file <- file.path(OUT_DIR, "SUPPA_and_ISA_overlap_genes.csv")
fwrite(overlap_genes, overlap_genes_file)
cat("Wrote", nrow(overlap_genes), "overlap gene rows ->", overlap_genes_file, "\n")
