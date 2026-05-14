# =============================================================================
# female_transcriptomics(GSE746).R
# Additional QC and summary statistics for female expression data.
# Reads:
#   outputs/transcriptomics/female/expr_female.rds
# Writes:
#   outputs/transcriptomics/female/female_expr_summary.rds
#   outputs/transcriptomics/female/plots/female_expr_distribution.pdf
# =============================================================================

if (!exists("BASE_DIR")) BASE_DIR <- getwd()
source(file.path(BASE_DIR, "data_preprocessing.R"))
load_required_packages()

female_dir <- file.path(BASE_DIR, "outputs", "transcriptomics", "female")
plot_dir   <- file.path(female_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 1. Load expression matrix
# =============================================================================

message("\n--- Female transcriptomics QC ---")

expr_f <- readRDS(file.path(female_dir, "expr_female.rds"))
message(sprintf("Expression matrix: %d genes × %d samples", nrow(expr_f), ncol(expr_f)))

# =============================================================================
# 2. Filter low-variance genes
# =============================================================================

gene_vars <- apply(expr_f, 1, var, na.rm = TRUE)
expr_f    <- expr_f[gene_vars >= quantile(gene_vars, 0.1, na.rm = TRUE), ]
message(sprintf("After variance filtering: %d genes retained.", nrow(expr_f)))

# =============================================================================
# 3. Summary statistics
# =============================================================================

summary_df <- data.frame(
  dataset     = "Female Expression",
  n_genes     = nrow(expr_f),
  n_samples   = ncol(expr_f),
  mean_expr   = round(mean(expr_f, na.rm = TRUE), 4),
  median_expr = round(median(expr_f, na.rm = TRUE), 4),
  sd_expr     = round(sd(expr_f, na.rm = TRUE), 4),
  pct_missing = round(100 * mean(is.na(expr_f)), 2)
)
print(summary_df)

# =============================================================================
# 4. Expression distribution plot
# =============================================================================

pdf(file.path(plot_dir, "female_expr_distribution.pdf"), width = 10, height = 5)

vals <- as.vector(expr_f[!is.na(expr_f)])
hist_df <- data.frame(expr = vals)
p <- ggplot2::ggplot(hist_df, ggplot2::aes(x = expr)) +
  ggplot2::geom_histogram(bins = 80, fill = "#E91E8C", alpha = 0.8, colour = "white") +
  ggplot2::labs(title = "Female — Log2 expression distribution",
                x = "Log2 expression", y = "Count") +
  ggplot2::theme_classic(base_size = 12)
print(p)

# Sample-level boxplot
box_df <- data.frame(
  sample = rep(colnames(expr_f), each = nrow(expr_f)),
  expr   = as.vector(expr_f)
)
p2 <- ggplot2::ggplot(box_df, ggplot2::aes(x = sample, y = expr)) +
  ggplot2::geom_boxplot(fill = "#E91E8C", alpha = 0.6, outlier.size = 0.3) +
  ggplot2::labs(title = "Female — Per-sample expression (should be similar after normalisation)",
                x = NULL, y = "Log2 expression") +
  ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 6))
print(p2)

dev.off()
message("Expression distribution plots saved.")

# =============================================================================
# 5. Save filtered matrix and summary
# =============================================================================

saveRDS(expr_f,     file.path(female_dir, "expr_female.rds"))
saveRDS(summary_df, file.path(female_dir, "female_expr_summary.rds"))

message("Female transcriptomics processing complete.")