# =============================================================================
# female_methylomics(GSE747).R
# Additional QC and summary statistics for female methylation data.
# Expects outputs written by METHYLOMICS(GSE747).R to already exist.
# Reads:
#   outputs/methylation/female/promoter_beta_female.rds
#   outputs/methylation/female/genebody_beta_female.rds
# Writes:
#   outputs/methylation/female/female_methyl_summary.rds
#   outputs/methylation/female/plots/female_beta_distribution.pdf
# =============================================================================

if (!exists("BASE_DIR")) BASE_DIR <- getwd()
source(file.path(BASE_DIR, "data_preprocessing.R"))
load_required_packages()

female_dir <- file.path(BASE_DIR, "outputs", "methylation", "female")
plot_dir   <- file.path(female_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 1. Load aggregated gene-level beta matrices
# =============================================================================

message("\n--- Female methylomics QC ---")

promoter_f  <- readRDS(file.path(female_dir, "promoter_beta_female.rds"))
genebody_f  <- readRDS(file.path(female_dir, "genebody_beta_female.rds"))

message(sprintf("Promoter matrix:   %d genes × %d samples", nrow(promoter_f),  ncol(promoter_f)))
message(sprintf("Gene body matrix:  %d genes × %d samples", nrow(genebody_f), ncol(genebody_f)))

# =============================================================================
# 2. Filter genes with low variance (uninformative for correlation)
# =============================================================================

filter_low_variance <- function(mat, var_quantile = 0.1) {
  gene_vars <- apply(mat, 1, var, na.rm = TRUE)
  keep      <- gene_vars >= quantile(gene_vars, var_quantile, na.rm = TRUE)
  mat[keep, ]
}

promoter_f  <- filter_low_variance(promoter_f)
genebody_f  <- filter_low_variance(genebody_f)

message(sprintf("After variance filtering — promoter: %d genes, gene body: %d genes",
                nrow(promoter_f), nrow(genebody_f)))

# =============================================================================
# 3. Summary statistics
# =============================================================================

summarise_matrix <- function(mat, label) {
  data.frame(
    dataset      = label,
    n_genes      = nrow(mat),
    n_samples    = ncol(mat),
    mean_beta    = round(mean(mat, na.rm = TRUE), 4),
    median_beta  = round(median(mat, na.rm = TRUE), 4),
    sd_beta      = round(sd(mat, na.rm = TRUE), 4),
    pct_missing  = round(100 * mean(is.na(mat)), 2)
  )
}

summary_df <- rbind(
  summarise_matrix(promoter_f,  "Female Promoter"),
  summarise_matrix(genebody_f,  "Female Gene Body")
)
print(summary_df)

# =============================================================================
# 4. Beta distribution plot
# =============================================================================

plot_beta_distribution <- function(mat, title) {
  beta_vals <- as.vector(mat)
  beta_vals <- beta_vals[!is.na(beta_vals)]
  df <- data.frame(beta = beta_vals)

  ggplot2::ggplot(df, ggplot2::aes(x = beta)) +
    ggplot2::geom_histogram(bins = 100, fill = "#E91E8C", alpha = 0.8, colour = "white") +
    ggplot2::labs(title = title, x = "Mean beta value", y = "Count") +
    ggplot2::theme_classic(base_size = 12)
}

pdf(file.path(plot_dir, "female_beta_distribution.pdf"), width = 10, height = 5)
print(plot_beta_distribution(promoter_f,  "Female — Promoter beta distribution"))
print(plot_beta_distribution(genebody_f,  "Female — Gene body beta distribution"))
dev.off()

message("Beta distribution plots saved.")

# =============================================================================
# 5. Overwrite filtered matrices and save summary
# =============================================================================

saveRDS(promoter_f, file.path(female_dir, "promoter_beta_female.rds"))
saveRDS(genebody_f, file.path(female_dir, "genebody_beta_female.rds"))
saveRDS(summary_df, file.path(female_dir, "female_methyl_summary.rds"))

message("Female methylomics processing complete.")