# ---------------------------------------------------------
# DESeq2 gene-level differential expression, matching Yim et al. 2025 (Cell
# Genomics), methods section "Bulk RNA sequencing read alignment and
# differential expression analysis" - design `~sex + sex:genotype` (the
# paper's own design is `~batch + sex + sex:genotype`, but no `batch`
# covariate exists anywhere in this dataset's public ENA/GEO metadata,
# checked both; unlike katayama_chd8_isoform_analysis, which does have one).
#
# Replaces the former deseq_analysis.ipynb + 07/08 (per-sex refit) +
# 09/10 (pooled-fit per-sex coefficient) scripts with a single script that
# fits ONE model per stage and produces exactly the three results tables
# needed downstream:
#   - "average": the paper's primary DE call - LRT test (reduced = ~sex,
#     i.e. does genotype matter in EITHER sex), with avg_log2FC computed
#     from apeglm-shrunk per-sex coefficients on the LRT fit via
#     log2((2^male + 2^female) / 2), the paper's stated formula.
#   - "female"/"male": per-sex Wald test on the SAME dds object refit with
#     test="Wald" (dispersion still estimated from all 12 samples/stage,
#     shared across both sexes - the only difference from a true per-sex
#     split), extracting results(dds_wald, name = sexfemale.genotypehet /
#     sexmale.genotypehet) individually - "is the genotype effect
#     significant WITHIN this sex" rather than the LRT's "in EITHER sex".
#
# Coefficient names are discovered programmatically via resultsNames()
# rather than hardcoded, since exact interaction-term string formatting
# (`.` vs `:`) can vary slightly by DESeq2/R version.
#
# Run 01_run_featurecounts.sh first (reuses its output directly).
# ---------------------------------------------------------
library(DESeq2)
library(apeglm)
library(readr)

PROJECT_DIR <- "../.."

coldata_path <- file.path(PROJECT_DIR, "00_raw_data", "ena", "PRJNA1141139", "coldata.csv")
coldata <- read_csv(coldata_path, show_col_types = FALSE)
coldata$genotype <- factor(coldata$genotype, levels = c("WT", "Chd8_het"))
coldata$sex <- factor(coldata$sex, levels = c("female", "male"))
coldata$stage <- factor(coldata$stage, levels = c("E12.5", "E17.5", "P25"))
rownames(coldata) <- coldata$sample_id

fc_path <- file.path(PROJECT_DIR, "06_quantification", "featurecounts", "featurecount.txt")
fc_raw <- read_tsv(fc_path, skip = 1, show_col_types = FALSE)
count_cols <- colnames(fc_raw)[-(1:6)]
counts_mat <- as.matrix(fc_raw[, count_cols])
rownames(counts_mat) <- fc_raw$Geneid
sample_from_path <- function(p) basename(dirname(p))
colnames(counts_mat) <- sample_from_path(count_cols)
if (!setequal(colnames(counts_mat), coldata$sample_id)) {
  stop("Mismatch between featureCounts columns and coldata$sample_id - check 01_run_featurecounts.sh output.")
}
counts_mat <- counts_mat[, coldata$sample_id]

gene_annot <- read_tsv(
  file.path(PROJECT_DIR, "03_references", "gencode_annotation", "gencode.vM39.gene_id_to_symbol.tsv"),
  col_names = c("GENEID", "SYMBOL"), show_col_types = FALSE
)

out_dir <- file.path(PROJECT_DIR, "07_downstream_analysis", "deseq2")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

fill_na <- function(df) {
  for (col in c("pvalue", "padj", "log2FC")) {
    if (col %in% colnames(df)) df[[col]][is.na(df[[col]])] <- if (col == "log2FC") 0 else 1
  }
  df
}

finalize <- function(df, mutant_level) {
  df <- merge(df, gene_annot, by = "GENEID", all.x = TRUE)
  df <- df[order(df$padj), ]
  df$significant <- df$padj < 0.05
  df$direction <- ifelse(df$log2FC > 0, paste0("up_in_", mutant_level), paste0("down_in_", mutant_level))
  df
}

# ---------------------------------------------------------
# Fits ~sex + sex:genotype on one stage's 12 samples and returns the three
# standardized results data.frames (average / female / male).
# ---------------------------------------------------------
run_sex_interaction <- function(unit_coldata, unit_counts) {
  dds <- DESeqDataSetFromMatrix(countData = unit_counts, colData = unit_coldata, design = ~ sex + sex:genotype)
  keep <- rowSums(counts(dds) >= 10) >= 3
  dds <- dds[keep, ]
  cat("Genes passing filter:", nrow(dds), "\n")

  # 1. LRT test - overall genotype effect in either sex (the paper's
  #    primary DE call)
  dds_lrt <- DESeq(
    dds, test = "LRT", fitType = "parametric", sfType = "ratio",
    reduced = ~ sex, minReplicatesForReplace = 7, minmu = 0.5
  )

  res_names <- resultsNames(dds_lrt)
  coef_female <- grep("sex.*female.*genotype", res_names, value = TRUE, ignore.case = TRUE)
  coef_male   <- grep("sex.*male.*genotype", res_names, value = TRUE, ignore.case = TRUE)
  # sexfemale.* also matches the "female" branch of a mistaken "male" grep
  # ("female" contains "male"), so exclude that overlap explicitly
  coef_male <- setdiff(coef_male, coef_female)
  if (length(coef_female) != 1 || length(coef_male) != 1) {
    stop(sprintf(
      "Could not uniquely identify sex:genotype coefficients from resultsNames().\nAvailable: %s",
      paste(res_names, collapse = ", ")
    ))
  }
  cat("Female coefficient:", coef_female, "\n")
  cat("Male coefficient:  ", coef_male, "\n")

  res_lrt <- results(dds_lrt)
  shrink_female_lrt <- lfcShrink(
    dds_lrt, coef = coef_female, type = "apeglm",
    lfcThreshold = 0, svalue = FALSE, apeAdapt = TRUE, apeMethod = "nbinomCR"
  )
  shrink_male_lrt <- lfcShrink(
    dds_lrt, coef = coef_male, type = "apeglm",
    lfcThreshold = 0, svalue = FALSE, apeAdapt = TRUE, apeMethod = "nbinomCR"
  )
  lfc_female <- as.data.frame(shrink_female_lrt)$log2FoldChange
  lfc_male <- as.data.frame(shrink_male_lrt)$log2FoldChange
  avg_log2FC <- log2((2^lfc_male + 2^lfc_female) / 2)

  average_df <- data.frame(
    GENEID = rownames(res_lrt), baseMean = res_lrt$baseMean,
    pvalue = res_lrt$pvalue, padj = res_lrt$padj,
    log2FC = avg_log2FC, stringsAsFactors = FALSE
  )
  average_df <- fill_na(average_df)

  # 2. Wald test on the same dds - per-sex genotype coefficient significance
  dds_wald <- DESeq(
    dds, test = "Wald", fitType = "parametric", sfType = "ratio",
    betaPrior = FALSE, minReplicatesForReplace = 7,
    modelMatrixType = "standard", minmu = 0.5
  )

  per_sex <- list(female = coef_female, male = coef_male)
  per_sex_df <- list()
  for (sx in names(per_sex)) {
    coef_name <- per_sex[[sx]]
    res <- results(dds_wald, name = coef_name)
    shrink <- lfcShrink(
      dds_wald, coef = coef_name, type = "apeglm",
      lfcThreshold = 0, svalue = FALSE, apeAdapt = TRUE, apeMethod = "nbinomCR"
    )
    df <- data.frame(
      GENEID = rownames(res), baseMean = res$baseMean,
      pvalue = res$pvalue, padj = res$padj,
      log2FC = as.data.frame(shrink)$log2FoldChange, stringsAsFactors = FALSE
    )
    per_sex_df[[sx]] <- fill_na(df)
  }

  list(average = average_df, female = per_sex_df$female, male = per_sex_df$male)
}

all_stages <- levels(coldata$stage)

for (current_stage in all_stages) {

  cat("\n=====================================\n")
  cat("Stage:", current_stage, "\n")
  cat("=====================================\n")

  stage_coldata <- coldata[coldata$stage == current_stage, ]
  stage_coldata$genotype <- droplevels(stage_coldata$genotype)
  stage_coldata$sex <- droplevels(stage_coldata$sex)
  stage_counts <- counts_mat[, stage_coldata$sample_id]

  cat("Samples in stage:", ncol(stage_counts), "\n")

  result <- run_sex_interaction(stage_coldata, stage_counts)

  for (part in c("average", "female", "male")) {
    df <- finalize(result[[part]], "Chd8_het")
    out_file <- file.path(out_dir, paste0(current_stage, "_", part, "_DESeq2_Results.csv"))
    write.csv(df, file = out_file, row.names = FALSE)
    cat("[", part, "] Total genes tested:", nrow(df),
        "| Significant (padj < 0.05):", sum(df$significant), "\n")
    cat("Wrote:", out_file, "\n")
  }
}

cat("\n-----------------------------------\n")
cat(sprintf("DESeq2 (~sex + sex:genotype) complete! CSVs saved to:\n%s\n", out_dir))
