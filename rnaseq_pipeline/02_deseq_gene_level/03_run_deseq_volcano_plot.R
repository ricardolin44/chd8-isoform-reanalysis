# ---------------------------------------------------------
# Volcano plots for 02_run_deseq_analysis.R's ~sex + sex:genotype output:
# three plots per stage -
#   - "average": both sexes combined (avg_log2FC, LRT padj) - the paper's
#     primary DE call
#   - "male" / "female": that sex's own genotype coefficient (Wald padj)
# ---------------------------------------------------------
library(readr)
library(dplyr)
library(ggplot2)
library(ggrepel)

PROJECT_DIR <- "../.."

input_folder <- file.path(PROJECT_DIR, "07_downstream_analysis", "deseq2")
output_folder <- file.path(PROJECT_DIR, "07_downstream_analysis", "volcano_plots")
if (!dir.exists(output_folder)) dir.create(output_folder, recursive = TRUE)

csv_files <- list.files(path = input_folder, pattern = "_DESeq2_Results\\.csv$", full.names = TRUE)
cat("Found", length(csv_files), "result files to plot.\n")

PADJ_CUTOFF <- 0.05
TOP_LABELS  <- 15
Y_CAP       <- 10  # cap -log10(padj) at this value so a handful of very
                    # significant genes (e.g. Chd8 itself) don't compress
                    # the rest of the plot; capped points are drawn as
                    # triangles so they aren't mistaken for their true height

part_labels <- c(
  average = "Average (both sexes, LRT)",
  female  = "Female only (Wald)",
  male    = "Male only (Wald)"
)

for (file in csv_files) {

  unit_name <- sub("_DESeq2_Results\\.csv$", "", basename(file))
  part <- sub("^.*_(average|female|male)$", "\\1", unit_name)
  stage <- sub(paste0("_", part, "$"), "", unit_name)

  cat("\n==================================================\n")
  cat("Building volcano plot for:", unit_name, "...\n")

  res_df <- read_csv(file, show_col_types = FALSE)

  res_df <- res_df %>%
    mutate(
      neg_log10_padj = -log10(padj),
      capped = neg_log10_padj > Y_CAP,
      neg_log10_padj_plot = pmin(neg_log10_padj, Y_CAP),
      volcano_direction = case_when(
        significant & grepl("^up_", direction)   ~ "Up",
        significant & grepl("^down_", direction) ~ "Down",
        TRUE ~ "Not Significant"
      )
    )

  top_genes <- res_df %>%
    filter(volcano_direction != "Not Significant") %>%
    arrange(padj) %>%
    slice_head(n = TOP_LABELS)

  n_up <- sum(res_df$volcano_direction == "Up")
  n_down <- sum(res_df$volcano_direction == "Down")
  n_capped <- sum(res_df$capped)

  y_label <- if (part == "average") "-log10(LRT adjusted p-value)" else "-log10(Wald adjusted p-value)"

  p <- ggplot(res_df, aes(x = log2FC, y = neg_log10_padj_plot, color = volcano_direction)) +
    geom_point(aes(shape = capped), alpha = 0.6, size = 1.2) +
    geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", color = "grey40") +
    geom_text_repel(data = top_genes, aes(label = SYMBOL), size = 3, max.overlaps = 20, show.legend = FALSE) +
    scale_color_manual(values = c("Up" = "#D62728", "Down" = "#1F77B4", "Not Significant" = "grey70")) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
    labs(
      title = paste0("Volcano Plot: ", stage, " - ", part_labels[[part]]),
      subtitle = paste0(
        "Upregulated: ", n_up, " | Downregulated: ", n_down,
        if (n_capped > 0) paste0(" | y-axis capped at ", Y_CAP, " (▲ = ", n_capped, " capped point", if (n_capped > 1) "s" else "", ")") else ""
      ),
      x = expression(log[2]~"Fold Change (apeglm-shrunk)"),
      y = y_label,
      color = NULL
    ) +
    theme_bw(base_size = 13) +
    theme(plot.title = element_text(face = "bold"))

  print(p)

  png_out <- file.path(output_folder, paste0(unit_name, "_Volcano.png"))
  ggsave(filename = png_out, plot = p, width = 8, height = 7, dpi = 300, bg = "white")
  cat("Saved:", png_out, "\n")
}

cat("\n==================================================\n")
cat("All volcano plots generated.\n")
