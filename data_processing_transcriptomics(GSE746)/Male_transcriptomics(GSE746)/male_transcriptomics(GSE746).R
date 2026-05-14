# =============================================================================
# male_transcriptomics(GSE746).R
# Additional QC and summary statistics for male expression data.
# Reads:
#   outputs/transcriptomics/male/expr_male.rds
# Writes:
#   outputs/transcriptomics/male/male_expr_summary.rds
#   outputs/transcriptomics/male/plots/male_expr_distribution.pdf
# =============================================================================

if (!exists("BASE_DIR")) BASE_DIR <- getwd()
source(file.path(BASE_DIR, "data_preprocessing.R"))
load_required_packages()

male_dir <- file.path(BASE_DIR, "outputs", "transcriptomics", "male")
plot_dir <- file.path(male_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 1. Load expression matrix
# =============================================================================

message("\n--- Male transcriptomics QC ---")

expr_m <- readRDS(file.path(male_dir, "expr_male.rds"))
message(sprintf("Expression matrix: %d genes × %d samples", nrow(expr_m), ncol(expr_m)))

# =============================================================================
# 2. Filter low-variance genes
# =============================================================================

gene_vars <- apply(expr_m, 1, var, na.rm = TRUE)
expr_m    <- expr_m[gene_vars >= quantile(gene_vars, 0.1, na.rm = TRUE), ]
message(sprintf("After variance filtering: %d genes retained.", nrow(expr_m)))

# =============================================================================
# 3. Summary statistics
# =============================================================================

summary_df <- data.frame(
  dataset     = "Male Expression",
  n_genes     = nrow(expr_m),
  n_samples   = ncol(expr_m),
  mean_expr   = round(mean(expr_m, na.rm = TRUE), 4),
  median_expr = round(median(expr_m, na.rm = TRUE), 4),
  sd_expr     = round(sd(expr_m, na.rm = TRUE), 4),
  pct_missing = round(100 * mean(is.na(expr_m)), 2)
)
print(summary_df)

# =============================================================================
# 4. Expression distribution plot
# =============================================================================

pdf(file.path(plot_dir, "male_expr_distribution.pdf"), width = 10, height = 5)

vals <- as.vector(expr_m[!is.na(expr_m)])
hist_df <- data.frame(expr = vals)
p <- ggplot2::ggplot(hist_df, ggplot2::aes(x = expr)) +
  ggplot2::geom_histogram(bins = 80, fill = "#1E90E9", alpha = 0.8, colour = "white") +
  ggplot2::labs(title = "Male — Log2 expression distribution",
                x = "Log2 expression", y = "Count") +
  ggplot2::theme_classic(base_size = 12)
print(p)

box_df <- data.frame(
  sample = rep(colnames(expr_m), each = nrow(expr_m)),
  expr   = as.vector(expr_m)
)
p2 <- ggplot2::ggplot(box_df, ggplot2::aes(x = sample, y = expr)) +
  ggplot2::geom_boxplot(fill = "#1E90E9", alpha = 0.6, outlier.size = 0.3) +
  ggplot2::labs(title = "Male — Per-sample expression (should be similar after normalisation)",
                x = NULL, y = "Log2 expression") +
  ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 6))
print(p2)

dev.off()
message("Expression distribution plots saved.")

# =============================================================================
# 5. Save filtered matrix and summary
# =============================================================================

saveRDS(expr_m,     file.path(male_dir, "expr_male.rds"))
saveRDS(summary_df, file.path(male_dir, "male_expr_summary.rds"))

message("Male transcriptomics processing complete.")