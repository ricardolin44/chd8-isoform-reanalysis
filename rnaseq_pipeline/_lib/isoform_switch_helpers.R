# ---------------------------------------------------------
# Shared IsoformSwitchAnalyzeR helpers, sourced by both tracks' part1/part2
# driver scripts:
#   03_salmon_gencode_isoformswitch/isoformSwitchAnalyzeR_gencode_part1.R + _part2.R
#   05_star_stringtie_isoformswitch/isoformSwitchAnalyzeR_stringtie_part1.R + _part2.R
#
# Adapted from katayama_chd8_isoform_analysis/01_scripts/_lib/isoform_switch_helpers.R:
#  - build_design_table() gains a sex_filter param ("all"/"male"/"female") -
#    this dataset has a sex column (katayama's doesn't), and per user decision
#    both a sex-pooled and a sex-split (male-only, female-only) comparison are
#    wanted, run side by side rather than choosing one. No batch column exists
#    for this dataset (checked ENA/GEO metadata, see 02_deseq_gene_level) so
#    unlike katayama's helper, no batch factor is built at all.
#  - stage_output_folder() gains a cohort suffix so the three cohorts'
#    (all/male/female) output folders never collide with each other.
#
# Each track only differs in *which* salmon quant dir / GTF / transcript
# FASTA / output folder it points at - the per-stage (and per-cohort) logic
# itself is identical, so it lives here once instead of being duplicated.
# ---------------------------------------------------------
library(IsoformSwitchAnalyzeR)
library(readr)
library(ggplot2)

# Builds the sampleID/condition design table IsoformSwitchAnalyzeR expects,
# with stage_genotype levels ordered by developmental stage. sex_filter
# subsets to one sex before building the design (used for the male-only /
# female-only cohort runs); "all" keeps every sample (sex-pooled).
build_design_table <- function(coldata_path, sex_filter = "all") {
  coldata <- read_csv(coldata_path, show_col_types = FALSE)

  if (sex_filter %in% c("male", "female")) {
    coldata <- coldata[coldata$sex == sex_filter, ]
  }

  stages <- unique(as.character(coldata$stage))
  coldata$genotype <- factor(coldata$genotype, levels = c("WT", "Chd8_het"))
  coldata$stage    <- factor(coldata$stage, levels = stages)

  group_levels <- paste0(rep(stages, each = 2), c("_WT", "_Chd8_het"))
  coldata$group <- factor(paste0(coldata$stage, "_", coldata$genotype), levels = group_levels)

  design <- data.frame(
    sampleID  = coldata$sample_id,
    condition = coldata$group
  )

  # sex_filter = "sexcov": pooled cohort (same 12 samples/stage as "all",
  # no row filtering) but with sex added as a THIRD designMatrix column.
  # Confirmed directly against the installed IsoformSwitchAnalyzeR v2.10.0
  # source (deparse(isoformSwitchTestSatuRn)/deparse(isoformSwitchTestDEXSeq)):
  # any designMatrix column beyond sampleID/condition is treated as a
  # covariate, not part of the tested contrast - satuRn appends it as an
  # additive term to the "~0 + condition + sex" fitDTU() formula (contrast
  # matrix L only ever picks out condition/genotype levels), DEXSeq folds it
  # in as an exon:sex interaction present in both the full and reduced model
  # so it's controlled for on both sides of testForDEU(). importRdata() also
  # validates it (rejects constant/non-full-rank covariate columns) and folds
  # it into its own "~0+condition+sex" model when estimating surrogate
  # variables (sva::num.sv/sva::sva), so any residual batch effects it finds
  # are on top of sex rather than potentially re-discovering sex itself as an
  # unlabeled SV. This is what actually fixes the "pooled but misspecified"
  # gap: sex enters the model instead of getting silently absorbed into
  # residual noise. See 01_scripts/03_salmon_gencode_isoformswitch's
  # part1/part2 drivers for how the "sexcov" cohort is run.
  if (sex_filter == "sexcov") {
    design$sex <- factor(coldata$sex, levels = c("female", "male"))
  }

  list(design = design, stages = stages)
}

# cohort = "all" (sex-pooled) / "male" / "female" - appended as a folder
# suffix so all three cohorts' outputs coexist without overwriting each other.
stage_output_folder <- function(output_base_dir, stage, cohort = "all") {
  suffix <- if (cohort == "all") "" else paste0("_", cohort)
  file.path(output_base_dir, paste0("Isoform_Output_", stage, suffix))
}

# salmon_dir: directory containing one subfolder per sample with quant.sf
# gtf_path / fasta_path: the annotation + transcript FASTA used for this track
#   (GENCODE-only, or the StringTie-merged annotation + gffread FASTA)
import_stage_switch_list <- function(stage, design, salmon_dir, gtf_path, fasta_path) {
  stage_samples <- design$sampleID[grepl(stage, design$condition)]
  stage_design  <- droplevels(design[design$sampleID %in% stage_samples, ])

  salmon_files <- setNames(file.path(salmon_dir, stage_samples, "quant.sf"), stage_samples)
  salmon_quant <- importIsoformExpression(sampleVector = salmon_files)

  importRdata(
    isoformCountMatrix   = salmon_quant$counts,
    isoformRepExpression = salmon_quant$abundance,
    designMatrix         = stage_design,
    isoformExonAnnoation = gtf_path,
    isoformNtFasta       = fasta_path,
    showProgress         = FALSE
  )
}

# Returns NULL (instead of erroring) when Part 1 finds zero significant switches.
# output_sequences = TRUE so CPC2/HMMER have fresh nt/AA FASTA to work from -
# this is the actual fix for the old full.R assuming CPC2/Pfam were "already run".
#
# Only valid when switch_list$orfAnalysis is already populated (i.e. the GTF used
# for import has native CDS records, like GENCODE's). If it's NULL, don't just
# pass pathToGTF here - see run_part1_no_native_orf() below for why that path is
# broken in this package version and what to do instead.
#
# isoformSwitchAnalysisPart1() in the installed IsoformSwitchAnalyzeR (v2.10.0) does
# NOT accept geneExpressionCutoff/isoformExpressionCutoff/dIFcutoff as arguments
# (confirmed via formals(isoformSwitchAnalysisPart1) - it only takes
# switchAnalyzeRlist, genomeObject, pathToGTF, prepareForWebServers, pathToOutput,
# outputSequences, quiet). Passing them used to silently corrupt every run: R,
# invoked here via `R --slave --vanilla < script.R` rather than Rscript, doesn't
# propagate an uncaught top-level error to the process exit code, so the "unused
# argument" error printed to stderr, aborted the whole per-stage lapply() after the
# very first stage, and yet the job still exited 0 - every downstream step (CPC2,
# HMMER, Part 2) then "succeeded" against zero real output.
#
# The fix: replicate what isoformSwitchAnalysisPart1() does internally when
# sourceId != "preDefinedSwitches" (preFilter -> isoformSwitchTest*) ourselves,
# with our actual desired cutoffs, exactly as run_part1_no_native_orf() below
# already does for the StringTie tracks - then set sourceId = "preDefinedSwitches"
# so Part1 skips its own (uncustomizable) internal filtering/testing and goes
# straight to ORF/sequence extraction using the GTF-native ORFs already present.
#
# run_switch_test() below wraps the actual isoformSwitchTestSatuRn/DEXSeq call:
# discovered (yim, stage x cohort loop) that when a combo has zero genes
# passing the dIFcutoff, isoformSwitchTestSatuRn/DEXSeq doesn't return a
# 0-row result the way it does for other "nothing found" cases - it throws a
# hard error straight out of extractSwitchPairs() ("No genes were considered
# switching with the used cutoff values"). Uncaught, that has the exact same
# "R --slave --vanilla swallows the error, exits 0, kills every remaining
# stage/cohort in the loop" failure mode documented above for
# isoformSwitchAnalysisPart1() - confirmed in practice: a 9-combo (3 stage x 3
# cohort) Part 1 run silently produced only 1 output folder because combo #2
# hit this and took the whole script down with it. Treated as equivalent to
# the "0 significant switches" case (return NULL) rather than a real error.
run_switch_test <- function(switch_list) {
  tryCatch(
    if (any(switch_list$conditions$nrReplicates > 5)) {
      isoformSwitchTestSatuRn(switch_list, reduceToSwitchingGenes = TRUE, dIFcutoff = 0.15, quiet = TRUE)
    } else {
      isoformSwitchTestDEXSeq(switch_list, reduceToSwitchingGenes = TRUE, dIFcutoff = 0.15, quiet = TRUE)
    },
    error = function(e) {
      if (grepl("No genes were considered switching", e$message)) return(NULL)
      stop(e)
    }
  )
}

run_part1 <- function(switch_list, output_folder, output_sequences = TRUE) {
  original_source_id <- switch_list$sourceId

  switch_list <- preFilter(
    switchAnalyzeRlist = switch_list,
    removeSingleIsoformGenes = TRUE,
    geneExpressionCutoff = 10,
    isoformExpressionCutoff = 1,
    quiet = TRUE
  )

  switch_list <- run_switch_test(switch_list)
  if (is.null(switch_list)) return(NULL)

  if (nrow(switch_list$isoformSwitchAnalysis) == 0) return(NULL)

  switch_list$sourceId <- "preDefinedSwitches"

  result <- tryCatch(
    isoformSwitchAnalysisPart1(
      switchAnalyzeRlist   = switch_list,
      pathToOutput         = paste0(output_folder, "/"),
      outputSequences      = output_sequences,
      prepareForWebServers = FALSE
    ),
    error = function(e) {
      if (grepl("No signifcant switches were found", e$message)) return(NULL)
      stop(e)
    }
  )

  if (!is.null(result)) result$sourceId <- original_source_id
  result
}

# Workaround for a confirmed bug in the installed IsoformSwitchAnalyzeR (v2.10.0):
# addORFfromGTF()'s final `return(switchAnalyzeRlist)` is nested inside
# `if (!quiet) {...}`, so when called with quiet = TRUE - which
# isoformSwitchAnalysisPart1() always does internally - it silently returns NULL
# instead of the modified object, which then crashes extractSequence() with
# "must be a switchAnalyzeRlist". Verified directly against the installed
# package's source (Rscript -e 'deparse(IsoformSwitchAnalyzeR::addORFfromGTF)').
#
# This is hit whenever switch_list$orfAnalysis starts NULL, i.e. any GTF without
# native CDS records - such as the StringTie-merged annotation (StringTie
# assembles transcripts, it never predicts ORFs or writes CDS lines, even when
# guided by a reference GTF).
#
# Calling addORFfromGTF()/analyzeNovelIsoformORF() ourselves on the *full*
# unfiltered switch_list before Part 1 avoids the bug (their own quiet defaults
# work correctly) but is far too slow - ORF prediction across the whole
# unfiltered isoform set timed out past 10 minutes in testing. So instead this
# replicates isoformSwitchAnalysisPart1()'s own preFilter + switch-test step
# first, to shrink down to the switching-gene subset Part 1 would have used
# anyway, *then* runs ORF annotation on that much smaller set (confirmed fast:
# under a minute per stage), and finally sets sourceId = "preDefinedSwitches" so
# isoformSwitchAnalysisPart1() recognizes switches as already detected and skips
# straight to sequence extraction instead of re-running its own broken ORF block.
#
# sourceId = "preDefinedSwitches" has a side effect that outlives the Part 1
# call: switchPlot() also checks sourceId, and refuses to plot anything tagged
# that way (it's meant for a different, unrelated use case - a user manually
# supplying their own switches without running differential testing at all -
# which doesn't apply here, since we did run isoformSwitchTestDEXSeq/satuRn
# above, just manually instead of letting Part 1 do it). So sourceId is reset
# back to its real value once Part 1 is done, restoring normal behavior for
# switchPlot() and anything else downstream that inspects it.
run_part1_no_native_orf <- function(switch_list, output_folder, path_to_gtf, output_sequences = TRUE) {
  original_source_id <- switch_list$sourceId

  switch_list <- preFilter(
    switchAnalyzeRlist = switch_list,
    removeSingleIsoformGenes = TRUE,
    geneExpressionCutoff = 10,   # Added
    isoformExpressionCutoff = 1, # Added
    quiet = TRUE
  )

  switch_list <- run_switch_test(switch_list)
  if (is.null(switch_list)) return(NULL)

  if (nrow(switch_list$isoformSwitchAnalysis) == 0) return(NULL)

  switch_list <- addORFfromGTF(switchAnalyzeRlist = switch_list, pathToGTF = path_to_gtf, quiet = FALSE)
  if (any(switch_list$orfAnalysis$orf_origin == "not_annotated_yet")) {
    switch_list <- analyzeNovelIsoformORF(switchAnalyzeRlist = switch_list, analysisAllIsoformsWithoutORF = TRUE)
  }

  switch_list$sourceId <- "preDefinedSwitches"

  result <- tryCatch(
    isoformSwitchAnalysisPart1(
      switchAnalyzeRlist   = switch_list,
      pathToGTF            = path_to_gtf,
      pathToOutput         = paste0(output_folder, "/"),
      outputSequences      = output_sequences,
      prepareForWebServers = FALSE
    ),
    error = function(e) {
      if (grepl("No signifcant switches were found", e$message)) return(NULL)
      stop(e)
    }
  )

  if (!is.null(result)) result$sourceId <- original_source_id
  result
}

# Annotates with the CPC2/Pfam results saved to disk for this stage by the
# track's own run_cpc2_analysis_*.sh / run_hmmer_analysis_*.sh batch jobs.
# Returns NULL if either result file is missing.
add_cpc2_pfam_annotation <- function(switch_list, output_folder, stage) {
  cpc2_file <- file.path(output_folder, "cpc2_results.txt")
  pfam_file <- file.path(output_folder, "pfam_results.txt")

  if (!file.exists(cpc2_file) || !file.exists(pfam_file)) {
    cat("Missing CPC2 or Pfam result file for", stage, "- skipping.\n")
    return(NULL)
  }

  switch_list <- analyzeCPC2(switch_list, pathToCPC2resultFile = cpc2_file, removeNoncodinORFs = TRUE)
  analyzePFAM(switch_list, pathToPFAMresultFile = pfam_file, showProgress = FALSE)
}

# Saves a switchPlot PDF per top switch into `folder` (created if needed).
#
# switchPlot(gene = ...) is given gene_id, not gene_name: gene_name can collide
# across multiple distinct gene_ids (e.g. StringTie's gene-overlap reconciliation
# can legitimately assign the same ref gene_name to several gene_ids - confirmed
# this happens in practice), which switchPlot() refuses to plot ("covers multiple
# gene_ids"). gene_name can also be NA for genuinely novel StringTie genes with
# no matching reference gene at all. gene_id is always unique, so it's what's
# actually passed in; gene_name is only used for a readable filename when present.
save_top_switch_plots <- function(switch_list, folder, stage, label, n, filter_for_consequences) {
  top_switches <- extractTopSwitches(switch_list, filterForConsequences = filter_for_consequences, n = n)
  if (nrow(top_switches) == 0) {
    cat("No significant", label, "switches for", stage, ".\n")
    return(invisible(top_switches))
  }

  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  cat("Saving", nrow(top_switches), label, "plots for", stage, "...\n")
  for (i in seq_len(nrow(top_switches))) {
    gene_id <- top_switches$gene_id[i]
    label_text <- if (is.na(top_switches$gene_name[i])) gene_id else top_switches$gene_name[i]
    pdf(file.path(folder, paste0(stage, "_", label, "_", i, "_", label_text, ".pdf")), width = 10, height = 8)
    switchPlot(switch_list, gene = gene_id)
    dev.off()
  }
  invisible(top_switches)
}

# isoformSwitchAnalysisPart2() already writes switch_consequences_enrichment.pdf
# and splicing_enrichment.pdf, but (in v2.10.0) it calls extractConsequenceEnrichment()/
# extractSplicingEnrichment() with plot = TRUE, returnResult = FALSE without print(),
# so the ggplot is built but never drawn onto the open PDF device, leaving a 0-page file.
# This redoes both plots with an explicit print() so the PDFs actually contain content.
# The >=10 event check mirrors the package's own "enougthEvents" gate, so stages with too
# few switches of a given type are skipped exactly as they would be upstream.
save_enrichment_plots <- function(switch_list, output_folder, stage) {
  consequence_counts <- extractConsequenceEnrichment(switch_list, plot = FALSE, returnResult = TRUE)
  if (any(consequence_counts$nUp + consequence_counts$nDown >= 10)) {
    pdf(file.path(output_folder, "switch_consequences_enrichment.pdf"), width = 10, height = 7)
    print(extractConsequenceEnrichment(switch_list, plot = TRUE, returnResult = FALSE))
    dev.off()
  } else {
    cat("Too few consequence events for an enrichment plot for", stage, "- skipping.\n")
  }

  splicing_counts <- extractSplicingEnrichment(switch_list, plot = FALSE, returnResult = TRUE)
  if (any(splicing_counts$nUp + splicing_counts$nDown >= 10)) {
    pdf(file.path(output_folder, "splicing_enrichment.pdf"), width = 10, height = 7)
    print(extractSplicingEnrichment(switch_list, plot = TRUE, returnResult = FALSE))
    dev.off()
  } else {
    cat("Too few splicing events for an enrichment plot for", stage, "- skipping.\n")
  }
}

# Writes the final per-stage CSV/PDF summary outputs (numeric summary, top-20
# table, a full untruncated gene table, consequence/splicing overview plots,
# and a multi-page top-20 PDF).
#
# The "_All_Significant_Genes.csv" (n = Inf) addition exists specifically so
# cross-reference scripts comparing rMATS/SUPPA gene sets against this track
# don't have to rely on either the Top-20-truncated table (silently wrong for
# any combo with >20 genes) or the PDF
# switch-plot-filename scraping fallback used historically for that case
# (unsafe for any track that gets re-run, since isoformSwitchAnalysisPart2()
# never clears old plots first - and these tracks HAVE been re-run, more than
# once, chasing IsoformSwitchAnalyzeR internal bugs).
save_stage_summary <- function(switch_list, output_folder, stage) {
  summary_table <- extractSwitchSummary(switch_list, filterForConsequences = TRUE)
  write.csv(summary_table, file.path(output_folder, paste0(stage, "_Numerical_Summary.csv")), row.names = FALSE)

  top_switches <- extractTopSwitches(switch_list, filterForConsequences = TRUE, n = 20, sortByQvals = TRUE)
  write.csv(top_switches, file.path(output_folder, paste0(stage, "_Top_20_Genes.csv")), row.names = FALSE)

  all_switches <- extractTopSwitches(switch_list, filterForConsequences = TRUE, n = Inf, sortByQvals = TRUE)
  write.csv(all_switches, file.path(output_folder, paste0(stage, "_All_Significant_Genes.csv")), row.names = FALSE)

  # switch_list$switchConsequence (populated by isoformSwitchAnalysisPart2(),
  # called just before save_stage_summary() in both tracks' part2.R drivers)
  # is a long-format table - one row per (gene, isoform-pair, feature) - with
  # the actual NMD/domain/coding-potential/intron-retention consequence
  # calls per switch. Previously only reachable via the Consequence_Summary.pdf
  # plot (a bar chart, no underlying data export) - written here as its own
  # CSV so it can be aggregated/rolled up across combos and tracks instead of
  # sitting unexamined in 18 separate PDFs.
  if (!is.null(switch_list$switchConsequence)) {
    write.csv(switch_list$switchConsequence, file.path(output_folder, paste0(stage, "_Switch_Consequences.csv")), row.names = FALSE)
  }

  ggsave(
    file.path(output_folder, paste0(stage, "_Consequence_Summary.pdf")),
    plot = extractConsequenceSummary(
      switch_list,
      consequencesToAnalyze = c("coding_potential", "domains_identified", "NMD_status"),
      plot = TRUE, returnResult = FALSE
    ),
    width = 10, height = 8
  )

  ggsave(
    file.path(output_folder, paste0(stage, "_Splicing_Summary.pdf")),
    plot = extractSplicingSummary(switch_list, asFractionTotal = FALSE, plot = TRUE, returnResult = FALSE),
    width = 10, height = 8
  )

  if (nrow(top_switches) == 0) return(invisible(NULL))

  pdf(file.path(output_folder, paste0(stage, "_All_Top_20_Plots.pdf")), width = 10, height = 8)
  for (i in seq_len(nrow(top_switches))) {
    # gene_id, not gene_name - see save_top_switch_plots() above for why.
    gene_id <- top_switches$gene_id[i]
    tryCatch(
      switchPlot(switch_list, gene = gene_id),
      error = function(e) cat("  [Skipped", gene_id, "]\n")
    )
  }
  invisible(dev.off())
  cat("Saved master PDF for", stage, ".\n")
}
