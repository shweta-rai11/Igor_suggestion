# =============================================================================
# correlation_methylome_transcriptome.R
#
# Methylome vs transcriptome Spearman correlation analysis.
# Dataset: RA patients only — GSE138747 (methylomics) + GSE138746 (transcriptomics).
# Samples are MATCHED (same patients in both datasets).
# Because the two GEO series have different GSM accession numbers for the same
# patient, sample matching is done via the patient_id field saved in the
# phenotype tables, not by column name.
#
# Analysis performed separately for:
#   - Region:  promoter  |  gene body
#   - Sex:     female    |  male
#
# Each gene is classified as:
#   Positive        rho > R_THRESHOLD  AND  BH-adj p < P_THRESHOLD
#   Negative        rho < -R_THRESHOLD AND  BH-adj p < P_THRESHOLD
#   No correlation  otherwise
#
# Male vs female results are compared for each region.
#
# Inputs (produced by METHYLOMICS and TRANSCRIPTOMICS scripts):
#   outputs/methylation/female/promoter_beta_female.rds
#   outputs/methylation/female/genebody_beta_female.rds
#   outputs/methylation/male/promoter_beta_male.rds
#   outputs/methylation/male/genebody_beta_male.rds
#   outputs/transcriptomics/female/expr_female.rds
#   outputs/transcriptomics/male/expr_male.rds
#   outputs/methylation/pheno_methyl.rds
#   outputs/transcriptomics/pheno_expr.rds
#
# Outputs:
#   outputs/correlation/tables/  *.csv  (one per sex × region)
#   outputs/correlation/plots/   *.pdf
# =============================================================================

BASE_DIR <- getwd()
source(file.path(BASE_DIR, "data_preprocessing.R"))
load_required_packages()

# --- Tuneable parameters -----------------------------------------------------
R_THRESHOLD <- 0.3    # minimum |rho| to call a correlation
P_THRESHOLD <- 0.05   # BH-adjusted p-value cutoff

# =============================================================================
# 1. Load all six matrices
# =============================================================================

message("Loading methylation and expression matrices ...")

meth_promoter_f  <- readRDS(file.path(BASE_DIR, "outputs/methylation/female/promoter_beta_female.rds"))
meth_genebody_f  <- readRDS(file.path(BASE_DIR, "outputs/methylation/female/genebody_beta_female.rds"))
meth_promoter_m  <- readRDS(file.path(BASE_DIR, "outputs/methylation/male/promoter_beta_male.rds"))
meth_genebody_m  <- readRDS(file.path(BASE_DIR, "outputs/methylation/male/genebody_beta_male.rds"))

expr_f <- readRDS(file.path(BASE_DIR, "outputs/transcriptomics/female/expr_female.rds"))
expr_m <- readRDS(file.path(BASE_DIR, "outputs/transcriptomics/male/expr_male.rds"))

message(sprintf("Female — methylation promoter: %d genes × %d samples",  nrow(meth_promoter_f), ncol(meth_promoter_f)))
message(sprintf("Female — methylation gene body: %d genes × %d samples", nrow(meth_genebody_f), ncol(meth_genebody_f)))
message(sprintf("Female — expression: %d genes × %d samples",            nrow(expr_f),           ncol(expr_f)))
message(sprintf("Male   — methylation promoter: %d genes × %d samples",  nrow(meth_promoter_m), ncol(meth_promoter_m)))
message(sprintf("Male   — methylation gene body: %d genes × %d samples", nrow(meth_genebody_m), ncol(meth_genebody_m)))
message(sprintf("Male   — expression: %d genes × %d samples",            nrow(expr_m),           ncol(expr_m)))

# =============================================================================
# 2. Match samples between GSE138747 (methylation) and GSE138746 (expression)
#
#    The two GEO series have different GSM column names for the same patient.
#    We match via the patient_id field stored in the phenotype tables.
#    Returns a list with:
#      $meth_cols  — column indices/names in methylation matrix
#      $expr_cols  — column indices/names in expression matrix
#      (same order = same patient at each position)
# =============================================================================

message("Loading phenotype tables for patient-ID-based sample matching ...")

pheno_meth <- readRDS(file.path(BASE_DIR, "outputs/methylation/pheno_methyl.rds"))
pheno_expr <- readRDS(file.path(BASE_DIR, "outputs/transcriptomics/pheno_expr.rds"))

# Normalize drug abbreviations so "Etn"/"Etanercept" and "Ada"/"Adalimumab" compare equal
normalize_drug <- function(x) {
  x <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    grepl("etn|etanercept", x) ~ "etn",
    grepl("ada|adalimumab", x) ~ "ada",
    TRUE                       ~ x
  )
}

# Build a composite key: sex | drug | response | age
# Unique per patient across both datasets once drug names are normalised
make_composite_key <- function(pheno_df) {
  sex      <- tolower(trimws(as.character(pheno_df[["Sex:ch1"]])))
  drug     <- normalize_drug(pheno_df[["drug:ch1"]])
  response <- tolower(trimws(as.character(pheno_df[["response:ch1"]])))
  age      <- as.character(as.numeric(trimws(as.character(pheno_df[["age:ch1"]]))))
  paste(sex, drug, response, age, sep = "|")
}

match_samples_by_patient_id <- function(meth_mat, expr_mat,
                                         pheno_meth, pheno_expr, sex_label) {
  pm <- pheno_meth[colnames(meth_mat), , drop = FALSE]
  pe <- pheno_expr[colnames(expr_mat),  , drop = FALSE]

  # ── Attempt 1: patient_id field ──────────────────────────────────────────
  shared_pids <- intersect(pm$patient_id, pe$patient_id)

  if (length(shared_pids) > 0) {
    meth_idx <- match(shared_pids, pm$patient_id)
    expr_idx <- match(shared_pids, pe$patient_id)
    message(sprintf("%s: %d patients matched via patient_id", sex_label, length(shared_pids)))
    return(list(
      meth_cols   = colnames(meth_mat)[meth_idx],
      expr_cols   = colnames(expr_mat)[expr_idx],
      patient_ids = shared_pids
    ))
  }

  # ── Attempt 2: composite key (sex + drug + response + age) ───────────────
  # Drug names differ between datasets (Etn vs Etanercept); we normalise both.
  message(sex_label, ": patient_id mismatch — matching via sex|drug|response|age key ...")

  key_meth <- make_composite_key(pm)
  key_expr <- make_composite_key(pe)
  shared_keys <- intersect(key_meth, key_expr)

  if (length(shared_keys) > 0) {
    meth_idx <- match(shared_keys, key_meth)
    expr_idx <- match(shared_keys, key_expr)
    patient_ids <- rownames(pm)[meth_idx]   # use methylation GSM as canonical ID

    message(sprintf("%s: %d patients matched via composite key (meth: %s | expr: %s ...)",
                    sex_label, length(shared_keys),
                    paste(head(colnames(meth_mat)[meth_idx], 2), collapse = ", "),
                    paste(head(colnames(expr_mat)[expr_idx], 2), collapse = ", ")))
    return(list(
      meth_cols   = colnames(meth_mat)[meth_idx],
      expr_cols   = colnames(expr_mat)[expr_idx],
      patient_ids = patient_ids
    ))
  }

  # ── Attempt 3: direct GSM column name overlap ─────────────────────────────
  shared_cols <- intersect(colnames(meth_mat), colnames(expr_mat))
  if (length(shared_cols) > 0) {
    message(sex_label, ": composite key failed — falling back to GSM column overlap.")
    return(list(meth_cols = shared_cols, expr_cols = shared_cols,
                patient_ids = shared_cols))
  }

  stop(sex_label, ": all matching strategies failed.\n",
       "  Meth keys: ", paste(head(key_meth, 2), collapse = ", "), " ...\n",
       "  Expr keys: ", paste(head(key_expr, 2), collapse = ", "), " ...")
}

match_f <- match_samples_by_patient_id(meth_promoter_f, expr_f, pheno_meth, pheno_expr, "Female")
match_m <- match_samples_by_patient_id(meth_promoter_m, expr_m, pheno_meth, pheno_expr, "Male")

# Report any methylomics samples that were dropped because they have no
# matching transcriptomics sample (e.g. failed RNA-seq QC).
report_unmatched <- function(meth_mat, match_obj, sex_label) {
  all_meth  <- colnames(meth_mat)
  matched   <- match_obj$meth_cols
  unmatched <- setdiff(all_meth, matched)
  if (length(unmatched) > 0) {
    message(sprintf(
      "NOTE — %s: %d methylomics sample(s) excluded (no paired expression data): %s",
      sex_label, length(unmatched), paste(unmatched, collapse = ", ")
    ))
  } else {
    message(sprintf("NOTE — %s: all methylomics samples have a paired expression sample.", sex_label))
  }
}

report_unmatched(meth_promoter_f, match_f, "Female")
report_unmatched(meth_promoter_m, match_m, "Male")

# Helper: subset and rename columns to patient_id so the correlation engine
# sees identical column names between methylation and expression.
align_matrices <- function(meth_mat, expr_mat, match_obj) {
  m <- meth_mat[, match_obj$meth_cols, drop = FALSE]
  e <- expr_mat[, match_obj$expr_cols, drop = FALSE]
  colnames(m) <- colnames(e) <- match_obj$patient_ids
  list(meth = m, expr = e)
}

aligned_f <- align_matrices(meth_promoter_f, expr_f, match_f)
aligned_m <- align_matrices(meth_promoter_m, expr_m, match_m)

# For gene body matrices, patient ordering is identical — reuse match objects
aligned_fb <- align_matrices(meth_genebody_f, expr_f, match_f)
aligned_mb <- align_matrices(meth_genebody_m, expr_m, match_m)

# =============================================================================
# 3. Run Spearman correlations — all four sex × region combinations
# =============================================================================

message("\n--- Running Spearman correlations (RA patients, per sex × region) ---")

cor_female_promoter  <- run_meth_expr_correlation(
  aligned_f$meth,  aligned_f$expr,
  r_threshold = R_THRESHOLD, p_threshold = P_THRESHOLD
)

cor_female_genebody  <- run_meth_expr_correlation(
  aligned_fb$meth, aligned_fb$expr,
  r_threshold = R_THRESHOLD, p_threshold = P_THRESHOLD
)

cor_male_promoter    <- run_meth_expr_correlation(
  aligned_m$meth,  aligned_m$expr,
  r_threshold = R_THRESHOLD, p_threshold = P_THRESHOLD
)

cor_male_genebody    <- run_meth_expr_correlation(
  aligned_mb$meth, aligned_mb$expr,
  r_threshold = R_THRESHOLD, p_threshold = P_THRESHOLD
)

# =============================================================================
# 4. Print group summaries
# =============================================================================

print_summary <- function(res, label) {
  tab <- table(res$correlation_group)
  pct <- round(100 * prop.table(tab), 1)
  message(sprintf("\n%s  (n genes = %d)", label, nrow(res)))
  for (grp in names(tab))
    message(sprintf("  %-20s  %5d  (%5.1f%%)", grp, tab[grp], pct[grp]))
}

print_summary(cor_female_promoter,  "Female | Promoter")
print_summary(cor_female_genebody,  "Female | Gene body")
print_summary(cor_male_promoter,    "Male   | Promoter")
print_summary(cor_male_genebody,    "Male   | Gene body")

# =============================================================================
# 5. Save result tables
# =============================================================================

table_dir <- file.path(BASE_DIR, "outputs/correlation/tables")

write.csv(cor_female_promoter,  file.path(table_dir, "female_promoter_correlation.csv"),  row.names = FALSE)
write.csv(cor_female_genebody,  file.path(table_dir, "female_genebody_correlation.csv"),  row.names = FALSE)
write.csv(cor_male_promoter,    file.path(table_dir, "male_promoter_correlation.csv"),    row.names = FALSE)
write.csv(cor_male_genebody,    file.path(table_dir, "male_genebody_correlation.csv"),    row.names = FALSE)

message("\nCorrelation tables saved to outputs/correlation/tables/")

# =============================================================================
# 6. Plots — group proportion bar charts (per sex, separate output folders)
# =============================================================================

plot_dir   <- file.path(BASE_DIR, "outputs/correlation/plots")
plot_dir_f <- file.path(plot_dir, "female")
plot_dir_m <- file.path(plot_dir, "male")
dir.create(plot_dir_f, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir_m, recursive = TRUE, showWarnings = FALSE)

n_samples_f <- length(match_f$meth_cols)
n_samples_m <- length(match_m$meth_cols)

# Helper: attach a caption to any ggplot object
add_gg_caption <- function(p, caption_text) {
  p +
    ggplot2::labs(caption = caption_text) +
    ggplot2::theme(
      plot.caption = ggplot2::element_text(
        size   = 7.5,
        colour = "grey30",
        hjust  = 0,
        margin = ggplot2::margin(t = 10)
      )
    )
}

# ── Female ──────────────────────────────────────────────────────────────────

pf1 <- add_gg_caption(
  plot_correlation_groups(cor_female_promoter, "Female | Promoter"),
  paste0(
    "Bar chart showing the proportion of genes classified as positively correlated, negatively correlated, ",
    "or showing no significant\ncorrelation between promoter methylation (mean beta across TSS200/TSS1500 ",
    "probes, Illumina EPIC array, GSE138747) and\nlog2 RNA-seq expression (GSE138746, PBMC) in female RA ",
    "patients (n = ", n_samples_f, "). Spearman correlation; thresholds: |rho| > ",
    R_THRESHOLD, ", BH-adjusted p < ", P_THRESHOLD, "."
  )
)

pf2 <- add_gg_caption(
  plot_correlation_groups(cor_female_genebody, "Female | Gene body"),
  paste0(
    "Bar chart showing the proportion of genes classified by direction of methylation-expression correlation ",
    "at the gene body (mean\nbeta across Body/ExonBnd probes, Illumina EPIC array, GSE138747) vs log2 ",
    "RNA-seq expression (GSE138746, PBMC) in\nfemale RA patients (n = ", n_samples_f,
    "). Spearman correlation; thresholds: |rho| > ", R_THRESHOLD,
    ", BH-adjusted p < ", P_THRESHOLD, "."
  )
)

png(file.path(plot_dir_f, "01_group_proportions_female.png"),
    width = 14, height = 8, units = "in", res = 300)
gridExtra::grid.arrange(pf1, pf2, ncol = 2)
dev.off()
message("Saved: 01_group_proportions_female.png")

# ── Male ────────────────────────────────────────────────────────────────────

pm1 <- add_gg_caption(
  plot_correlation_groups(cor_male_promoter, "Male | Promoter"),
  paste0(
    "Bar chart showing the proportion of genes classified as positively correlated, negatively correlated, ",
    "or showing no significant\ncorrelation between promoter methylation (mean beta across TSS200/TSS1500 ",
    "probes, Illumina EPIC array, GSE138747) and\nlog2 RNA-seq expression (GSE138746, PBMC) in male RA ",
    "patients (n = ", n_samples_m, "). Spearman correlation; thresholds: |rho| > ",
    R_THRESHOLD, ", BH-adjusted p < ", P_THRESHOLD, "."
  )
)

pm2 <- add_gg_caption(
  plot_correlation_groups(cor_male_genebody, "Male | Gene body"),
  paste0(
    "Bar chart showing the proportion of genes classified by direction of methylation-expression correlation ",
    "at the gene body (mean\nbeta across Body/ExonBnd probes, Illumina EPIC array, GSE138747) vs log2 ",
    "RNA-seq expression (GSE138746, PBMC) in\nmale RA patients (n = ", n_samples_m,
    "). Spearman correlation; thresholds: |rho| > ", R_THRESHOLD,
    ", BH-adjusted p < ", P_THRESHOLD, "."
  )
)

png(file.path(plot_dir_m, "01_group_proportions_male.png"),
    width = 14, height = 8, units = "in", res = 300)
gridExtra::grid.arrange(pm1, pm2, ncol = 2)
dev.off()
message("Saved: 01_group_proportions_male.png")

# =============================================================================
# 7. Plots — male vs female comparison (combined, saved to main plot folder)
# =============================================================================

sex_comp_caption <- function(region_label, probe_desc) {
  paste0(
    "Side-by-side comparison of the proportion of genes with positive, negative, or no significant ",
    "methylation-expression\ncorrelation at the ", region_label, " region (",
    probe_desc, ", Illumina EPIC array, GSE138747) between female (n = ",
    n_samples_f, ") and male\n(n = ", n_samples_m, ") RA patients (PBMC, GSE138746). ",
    "Spearman correlation; thresholds: |rho| > ", R_THRESHOLD,
    ", BH-adjusted p < ", P_THRESHOLD, "."
  )
}

png(file.path(plot_dir, "02_male_vs_female_comparison.png"),
    width = 14, height = 14, units = "in", res = 300)
gridExtra::grid.arrange(
  add_gg_caption(
    plot_sex_comparison(cor_female_promoter, cor_male_promoter, "Promoter"),
    sex_comp_caption("promoter", "TSS200/TSS1500 probes")
  ),
  add_gg_caption(
    plot_sex_comparison(cor_female_genebody, cor_male_genebody, "Gene body"),
    sex_comp_caption("gene body", "Body/ExonBnd probes")
  ),
  nrow = 2
)
dev.off()
message("Saved: 02_male_vs_female_comparison.png")

# =============================================================================
# 8. Plots — rho density curves (one file per sex)
# =============================================================================

build_rho_df <- function(res, sex, region) {
  res$sex    <- sex
  res$region <- region
  res
}

rho_density_plot <- function(rho_df, sex_colour, sex_label, n_samples) {
  ggplot2::ggplot(rho_df, ggplot2::aes(x = rho, linetype = region)) +
    ggplot2::geom_density(linewidth = 1.0, colour = sex_colour) +
    ggplot2::geom_vline(xintercept = c(-R_THRESHOLD, R_THRESHOLD),
                        linetype = "dashed", colour = "grey40") +
    ggplot2::scale_linetype_manual(
      values = c(Promoter = "solid", "Gene body" = "longdash")
    ) +
    ggplot2::labs(
      title    = paste(sex_label, "— Spearman rho distribution (methylation vs expression)"),
      subtitle = paste0("Vertical dashed lines mark the |rho| = ", R_THRESHOLD, " significance threshold"),
      x        = "Spearman rho",
      y        = "Density",
      linetype = "Genomic region",
      caption  = paste0(
        "Kernel density estimate of Spearman rho values for all tested genes in ",
        tolower(sex_label), " RA patients (n = ", n_samples, ", PBMC). Rho was computed\n",
        "separately for the promoter region (TSS200/TSS1500 probes, solid line) and gene body ",
        "(Body/ExonBnd probes, dashed line) using\nmean Illumina EPIC array beta values ",
        "(GSE138747) vs log2(count+1)-transformed quantile-normalised RNA-seq counts (GSE138746).\n",
        "Vertical dashed lines indicate the |rho| > ", R_THRESHOLD,
        " threshold. Significance cutoff: BH-adjusted p < ", P_THRESHOLD, "."
      )
    ) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      plot.caption = ggplot2::element_text(size = 7.5, colour = "grey30", hjust = 0,
                                           margin = ggplot2::margin(t = 10))
    )
}

rho_f <- do.call(rbind, list(
  build_rho_df(cor_female_promoter, "Female", "Promoter"),
  build_rho_df(cor_female_genebody, "Female", "Gene body")
))
png(file.path(plot_dir_f, "03_rho_density_female.png"),
    width = 10, height = 7, units = "in", res = 300)
print(rho_density_plot(rho_f, "#E91E8C", "Female", n_samples_f))
dev.off()
message("Saved: 03_rho_density_female.png")

rho_m <- do.call(rbind, list(
  build_rho_df(cor_male_promoter, "Male", "Promoter"),
  build_rho_df(cor_male_genebody, "Male", "Gene body")
))
png(file.path(plot_dir_m, "03_rho_density_male.png"),
    width = 10, height = 7, units = "in", res = 300)
print(rho_density_plot(rho_m, "#1E90E9", "Male", n_samples_m))
dev.off()
message("Saved: 03_rho_density_male.png")

# =============================================================================
# 9. Plots — volcano-style scatter (rho vs -log10 p_adj), one file per sex
# =============================================================================

make_volcano <- function(res, title, caption_text) {
  res$neg_log_padj <- -log10(res$p_adj + 1e-300)
  res$group        <- factor(res$correlation_group,
                              levels = c("Positive", "Negative", "No correlation"))
  ggplot2::ggplot(res, ggplot2::aes(x = rho, y = neg_log_padj, colour = group)) +
    ggplot2::geom_point(alpha = 0.4, size = 0.9) +
    ggplot2::geom_vline(xintercept = c(-R_THRESHOLD, R_THRESHOLD),
                        linetype = "dashed", colour = "grey50") +
    ggplot2::geom_hline(yintercept = -log10(P_THRESHOLD),
                        linetype = "dashed", colour = "grey50") +
    ggplot2::scale_colour_manual(values = GROUP_COLOURS) +
    ggplot2::labs(
      title   = title,
      x       = "Spearman rho",
      y       = expression(-log[10](p[adj])),
      colour  = NULL,
      caption = caption_text
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      legend.position = "bottom",
      plot.caption    = ggplot2::element_text(size = 7.5, colour = "grey30", hjust = 0,
                                               margin = ggplot2::margin(t = 8))
    )
}

volcano_caption <- function(sex_label, region_label, probe_desc, n_samples) {
  paste0(
    "Volcano plot of Spearman rho (x-axis) vs -log10 BH-adjusted p-value (y-axis) for all genes tested in ",
    tolower(sex_label), " RA patients\n(n = ", n_samples, ", PBMC, ", region_label, " region). ",
    "Methylation: mean beta across ", probe_desc, " (Illumina EPIC array, GSE138747).\n",
    "Expression: log2(count+1)-transformed, quantile-normalised RNA-seq (GSE138746). ",
    "Vertical dashed lines: |rho| = ", R_THRESHOLD, "; horizontal dashed line:\nBH-adj p = ",
    P_THRESHOLD, ". Red: positive (rho > ", R_THRESHOLD, "); Blue: negative (rho < -",
    R_THRESHOLD, "); Grey: no significant correlation."
  )
}

# Female
vf_p <- make_volcano(cor_female_promoter, "Female | Promoter",
                     volcano_caption("Female", "Promoter", "TSS200/TSS1500 probes", n_samples_f))
vf_b <- make_volcano(cor_female_genebody, "Female | Gene body",
                     volcano_caption("Female", "Gene body", "Body/ExonBnd probes", n_samples_f))
png(file.path(plot_dir_f, "04_volcano_female.png"),
    width = 14, height = 8, units = "in", res = 300)
gridExtra::grid.arrange(vf_p, vf_b, ncol = 2)
dev.off()
message("Saved: 04_volcano_female.png")

# Male
vm_p <- make_volcano(cor_male_promoter, "Male | Promoter",
                     volcano_caption("Male", "Promoter", "TSS200/TSS1500 probes", n_samples_m))
vm_b <- make_volcano(cor_male_genebody, "Male | Gene body",
                     volcano_caption("Male", "Gene body", "Body/ExonBnd probes", n_samples_m))
png(file.path(plot_dir_m, "04_volcano_male.png"),
    width = 14, height = 8, units = "in", res = 300)
gridExtra::grid.arrange(vm_p, vm_b, ncol = 2)
dev.off()
message("Saved: 04_volcano_male.png")

# =============================================================================
# 10. Plots — Venn diagrams (one PNG per region × correlation direction)
# =============================================================================

get_sig_genes <- function(res, group) {
  res$gene[res$correlation_group == group]
}

for (region_label in c("Promoter", "Gene body")) {

  f_res <- if (region_label == "Promoter") cor_female_promoter else cor_female_genebody
  m_res <- if (region_label == "Promoter") cor_male_promoter   else cor_male_genebody

  probe_desc <- if (region_label == "Promoter")
    "TSS200 and TSS1500 probes (Illumina EPIC array)"
  else
    "Body and ExonBnd probes (Illumina EPIC array)"

  region_tag <- gsub(" ", "_", tolower(region_label))

  for (grp in c("Positive", "Negative")) {

    f_genes  <- get_sig_genes(f_res, grp)
    m_genes  <- get_sig_genes(m_res, grp)
    n_f      <- length(f_genes)
    n_m      <- length(m_genes)
    n_shared <- length(intersect(f_genes, m_genes))

    rho_cond <- if (grp == "Positive")
      paste0("Spearman rho > ", R_THRESHOLD)
    else
      paste0("Spearman rho < -", R_THRESHOLD)

    caption_line1 <- paste0(
      grp, " methylation-expression correlation | ", region_label,
      " | Female (n = ", n_samples_f, ") vs Male (n = ", n_samples_m,
      ") RA patients. Tissue: PBMC. Datasets: GSE138747 (methylomics) + GSE138746 (transcriptomics)."
    )
    caption_line2 <- paste0(
      "Methylation: mean beta across ", probe_desc, " per gene. ",
      "Expression: log2(count+1)-transformed, quantile-normalised RNA-seq. ",
      rho_cond, " and BH-adjusted p < ", P_THRESHOLD, ". ",
      "Female: ", n_f, " genes; Male: ", n_m, " genes; Shared: ", n_shared, " genes."
    )

    out_file <- file.path(plot_dir,
      paste0("05_venn_", region_tag, "_", tolower(grp), ".png"))

    png(out_file, width = 10, height = 11, units = "in", res = 300)

    # Layout: 80% Venn + 20% caption
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(
      layout = grid::grid.layout(nrow = 2, heights = grid::unit(c(0.80, 0.20), "npc"))
    ))

    grid::pushViewport(grid::viewport(layout.pos.row = 1))
    venn_grob <- VennDiagram::draw.pairwise.venn(
      area1      = n_f,
      area2      = n_m,
      cross.area = n_shared,
      category   = c("Female", "Male"),
      fill       = c("#E91E8C", "#1E90E9"),
      alpha      = 0.4,
      cex        = 1.6,
      cat.cex    = 1.5,
      cat.col    = c("#E91E8C", "#1E90E9"),
      main       = paste(grp, "correlation —", region_label),
      main.cex   = 1.6,
      ind        = FALSE
    )
    grid::grid.draw(venn_grob)
    grid::popViewport()

    grid::pushViewport(grid::viewport(layout.pos.row = 2))
    grid::grid.text(caption_line1, x = 0.5, y = 0.72,
                    gp = grid::gpar(fontsize = 9.5, col = "grey15"), just = "centre")
    grid::grid.text(caption_line2, x = 0.5, y = 0.35,
                    gp = grid::gpar(fontsize = 9.5, col = "grey15"), just = "centre")
    grid::popViewport()

    grid::popViewport()
    dev.off()
    message("Saved: 05_venn_", region_tag, "_", tolower(grp), ".png")
  }
}

# =============================================================================
# 11. Plots — top correlated gene scatter plots (per sex, separate folders)
# =============================================================================

plot_top_genes_png <- function(aligned, cor_res, sex, region, n_samples_sex,
                                group = "Positive", n_top = 6, out_file) {
  top_genes <- cor_res$gene[cor_res$correlation_group == group]
  if (length(top_genes) == 0) return(invisible(NULL))
  top_genes <- head(top_genes, n_top)

  plots <- lapply(top_genes, function(g) {
    if (!(g %in% rownames(aligned$meth)) || !(g %in% rownames(aligned$expr))) return(NULL)
    m_vec  <- as.numeric(aligned$meth[g, ])
    e_vec  <- as.numeric(aligned$expr[g, ])
    n_used <- sum(!is.na(m_vec) & !is.na(e_vec))
    ct <- tryCatch(
      stats::cor.test(m_vec, e_vec, method = "spearman", exact = FALSE),
      error = function(e) NULL
    )
    rho_val <- if (!is.null(ct)) round(ct$estimate, 3) else NA
    p_val   <- if (!is.null(ct)) formatC(ct$p.value, format = "e", digits = 2) else "NA"

    plot_gene_scatter(
      meth_vec = m_vec, expr_vec = e_vec,
      gene_name = g, sex_label = sex, region_label = region
    ) +
      ggplot2::labs(
        caption = paste0(
          "Spearman rho = ", rho_val, ", p = ", p_val, ". ",
          "Mean beta (", region, " probes, EPIC array, GSE138747) vs log2 expression ",
          "(GSE138746, PBMC). ", sex, " RA patients (n = ", n_used, ")."
        )
      ) +
      ggplot2::theme(
        plot.caption = ggplot2::element_text(size = 7, colour = "grey30", hjust = 0,
                                              margin = ggplot2::margin(t = 6))
      )
  })
  plots <- Filter(Negate(is.null), plots)
  if (length(plots) == 0) return(invisible(NULL))

  page_title <- paste0(
    group, " methylation-expression correlation — ", sex, " | ", region,
    "  (top ", length(plots), " genes ranked by significance, n = ", n_samples_sex, " patients)"
  )

  png(out_file, width = 14, height = 11, units = "in", res = 300)
  gridExtra::grid.arrange(
    grobs = plots,
    ncol  = 2,
    top   = grid::textGrob(page_title, gp = grid::gpar(fontsize = 12, fontface = "bold"))
  )
  dev.off()
  message("Saved: ", basename(out_file))
}

for (grp in c("Positive", "Negative")) {
  # Female
  plot_top_genes_png(
    aligned_f,  cor_female_promoter, "Female", "Promoter",  n_samples_f, grp, 6,
    file.path(plot_dir_f, paste0("06_scatterplots_female_promoter_", tolower(grp), ".png"))
  )
  plot_top_genes_png(
    aligned_fb, cor_female_genebody, "Female", "Gene body", n_samples_f, grp, 6,
    file.path(plot_dir_f, paste0("06_scatterplots_female_genebody_", tolower(grp), ".png"))
  )
  # Male
  plot_top_genes_png(
    aligned_m,  cor_male_promoter,   "Male",   "Promoter",  n_samples_m, grp, 6,
    file.path(plot_dir_m, paste0("06_scatterplots_male_promoter_", tolower(grp), ".png"))
  )
  plot_top_genes_png(
    aligned_mb, cor_male_genebody,   "Male",   "Gene body", n_samples_m, grp, 6,
    file.path(plot_dir_m, paste0("06_scatterplots_male_genebody_", tolower(grp), ".png"))
  )
}

# =============================================================================
# 12. Sex-specific gene lists
# =============================================================================

message("\n--- Sex-specific correlated genes ---")

for (region_label in c("Promoter", "Gene body")) {
  f_res <- if (region_label == "Promoter") cor_female_promoter else cor_female_genebody
  m_res <- if (region_label == "Promoter") cor_male_promoter   else cor_male_genebody

  for (grp in c("Positive", "Negative")) {
    f_genes     <- get_sig_genes(f_res, grp)
    m_genes     <- get_sig_genes(m_res, grp)
    female_only <- setdiff(f_genes, m_genes)
    male_only   <- setdiff(m_genes, f_genes)
    shared      <- intersect(f_genes, m_genes)

    message(sprintf("\n%s | %s:", region_label, grp))
    message(sprintf("  Female-specific: %d genes",  length(female_only)))
    message(sprintf("  Male-specific:   %d genes",  length(male_only)))
    message(sprintf("  Shared:          %d genes",  length(shared)))

    fname   <- tolower(gsub(" ", "_", paste0(region_label, "_", grp)))
    max_len <- max(length(female_only), length(male_only), length(shared), 1)
    write.csv(
      data.frame(
        female_only = c(female_only, rep(NA, max_len - length(female_only))),
        male_only   = c(male_only,   rep(NA, max_len - length(male_only))),
        shared      = c(shared,      rep(NA, max_len - length(shared)))
      ),
      file.path(table_dir, paste0("sex_specific_genes_", fname, ".csv")),
      row.names = FALSE, na = ""
    )
  }
}

message("\n=== Correlation analysis complete ===")
message("Results saved to outputs/correlation/")