# =============================================================================
# male_methylomics(GSE747).R
# Additional QC and summary statistics for male methylation data.
# Expects outputs written by METHYLOMICS(GSE747).R to already exist.
# Reads:
#   outputs/methylation/male/promoter_beta_male.rds
#   outputs/methylation/male/genebody_beta_male.rds
# Writes:
#   outputs/methylation/male/male_methyl_summary.rds
#   outputs/methylation/male/plots/male_beta_distribution.pdf
# =============================================================================

if (!exists("BASE_DIR")) BASE_DIR <- getwd()
source(file.path(BASE_DIR, "data_preprocessing.R"))
load_required_packages()

male_dir <- file.path(BASE_DIR, "outputs", "methylation", "male")
plot_dir <- file.path(male_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 1. Load aggregated gene-level beta matrices
# =============================================================================

message("\n--- Male methylomics QC ---")

promoter_m  <- readRDS(file.path(male_dir, "promoter_beta_male.rds"))
genebody_m  <- readRDS(file.path(male_dir, "genebody_beta_male.rds"))

message(sprintf("Promoter matrix:   %d genes × %d samples", nrow(promoter_m),  ncol(promoter_m)))
message(sprintf("Gene body matrix:  %d genes × %d samples", nrow(genebody_m), ncol(genebody_m)))

# =============================================================================
# 2. Filter genes with low variance (uninformative for correlation)
# =============================================================================

filter_low_variance <- function(mat, var_quantile = 0.1) {
  gene_vars <- apply(mat, 1, var, na.rm = TRUE)
  keep      <- gene_vars >= quantile(gene_vars, var_quantile, na.rm = TRUE)
  mat[keep, ]
}

promoter_m  <- filter_low_variance(promoter_m)
genebody_m  <- filter_low_variance(genebody_m)

message(sprintf("After variance filtering — promoter: %d genes, gene body: %d genes",
                nrow(promoter_m), nrow(genebody_m)))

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
  summarise_matrix(promoter_m,  "Male Promoter"),
  summarise_matrix(genebody_m,  "Male Gene Body")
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
    ggplot2::geom_histogram(bins = 100, fill = "#1E90E9", alpha = 0.8, colour = "white") +
    ggplot2::labs(title = title, x = "Mean beta value", y = "Count") +
    ggplot2::theme_classic(base_size = 12)
}

pdf(file.path(plot_dir, "male_beta_distribution.pdf"), width = 10, height = 5)
print(plot_beta_distribution(promoter_m,  "Male — Promoter beta distribution"))
print(plot_beta_distribution(genebody_m,  "Male — Gene body beta distribution"))
dev.off()

message("Beta distribution plots saved.")

# =============================================================================
# 5. Overwrite filtered matrices and save summary
# =============================================================================

saveRDS(promoter_m, file.path(male_dir, "promoter_beta_male.rds"))
saveRDS(genebody_m, file.path(male_dir, "genebody_beta_male.rds"))
saveRDS(summary_df, file.path(male_dir, "male_methyl_summary.rds"))

message("Male methylomics processing complete.")