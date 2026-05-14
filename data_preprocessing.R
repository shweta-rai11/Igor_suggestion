# =============================================================================
# data_preprocessing.R
# Shared utilities for methylome-transcriptome correlation analysis
# Datasets: Methylomics (GSE747) | Transcriptomics (GSE746) | Human hg38
# =============================================================================

# --- Package installation ----------------------------------------------------

BIOC_PACKAGES <- c(
  "GEOquery",
  "minfi",
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
  "IlluminaHumanMethylation450kmanifest",
  "IlluminaHumanMethylationEPICmanifest",
  "limma",
  "preprocessCore",
  "org.Hs.eg.db",
  "AnnotationDbi"
)

CRAN_PACKAGES <- c(
  "dplyr", "tidyr", "ggplot2", "ggrepel",
  "pheatmap", "RColorBrewer",
  "VennDiagram", "scales", "stringr", "data.table"
)

install_required_packages <- function() {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  for (pkg in BIOC_PACKAGES) {
    if (!requireNamespace(pkg, quietly = TRUE))
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
  for (pkg in CRAN_PACKAGES) {
    if (!requireNamespace(pkg, quietly = TRUE))
      install.packages(pkg)
  }
  message("All required packages installed.")
}

load_required_packages <- function() {
  all_pkgs <- c(BIOC_PACKAGES, CRAN_PACKAGES)
  suppressPackageStartupMessages(
    invisible(lapply(all_pkgs, function(p) {
      if (requireNamespace(p, quietly = TRUE))
        library(p, character.only = TRUE)
      else
        warning("Package not available: ", p)
    }))
  )
}

# --- Directory setup ---------------------------------------------------------

setup_output_directories <- function(base_dir = getwd()) {
  subdirs <- c(
    "outputs/methylation/female",
    "outputs/methylation/male",
    "outputs/transcriptomics/female",
    "outputs/transcriptomics/male",
    "outputs/correlation/tables",
    "outputs/correlation/plots"
  )
  paths <- file.path(base_dir, subdirs)
  invisible(lapply(paths, dir.create, recursive = TRUE, showWarnings = FALSE))
  message("Output directories ready under: ", base_dir, "/outputs/")
}

# --- Methylation array utilities ---------------------------------------------

#' Detect array type from probe count
detect_array_type <- function(beta_matrix) {
  n <- nrow(beta_matrix)
  if (n > 800000) return("EPIC")
  if (n > 400000) return("450K")
  stop("Unexpected probe count (", n, "). Expected >400 K (450K array) or >800 K (EPIC).")
}

#' Load the appropriate Illumina annotation data frame
get_array_annotation <- function(array_type = c("450K", "EPIC")) {
  array_type <- match.arg(array_type)
  if (array_type == "EPIC") {
    if (!requireNamespace("IlluminaHumanMethylationEPICanno.ilm10b4.hg19", quietly = TRUE))
      BiocManager::install("IlluminaHumanMethylationEPICanno.ilm10b4.hg19", ask = FALSE)
    library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
    anno <- minfi::getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
  } else {
    if (!requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly = TRUE))
      BiocManager::install("IlluminaHumanMethylation450kanno.ilmn12.hg19", ask = FALSE)
    library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
    anno <- minfi::getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  }
  as.data.frame(anno)
}

#' Build probe-to-gene mapping for promoter or gene body probes
#'
#' Probe classification uses the UCSC RefGene group field in the Illumina
#' annotation manifest:
#'   Promoter  → TSS200, TSS1500
#'   Gene body → Body, ExonBnd
#'
#' A probe can be annotated to multiple genes (semicolon-delimited); each
#' gene-probe pair becomes its own row in the returned data frame.
build_probe_gene_map <- function(anno_df, region_type = c("promoter", "gene_body")) {
  region_type <- match.arg(region_type)

  region_tags <- switch(region_type,
    promoter  = c("TSS200", "TSS1500"),
    gene_body = c("Body", "ExonBnd")
  )

  mapping <- anno_df |>
    dplyr::filter(
      !is.na(UCSC_RefGene_Name),  UCSC_RefGene_Name  != "",
      !is.na(UCSC_RefGene_Group), UCSC_RefGene_Group != ""
    ) |>
    dplyr::select(probe = Name, UCSC_RefGene_Name, UCSC_RefGene_Group) |>
    dplyr::mutate(
      gene_list  = strsplit(UCSC_RefGene_Name,  ";"),
      group_list = strsplit(UCSC_RefGene_Group, ";")
    ) |>
    tidyr::unnest(cols = c(gene_list, group_list)) |>
    dplyr::rename(gene = gene_list, region = group_list) |>
    dplyr::filter(region %in% region_tags) |>
    dplyr::select(probe, gene) |>
    dplyr::distinct()

  mapping
}

#' Aggregate probe-level beta values to gene-level means
#'
#' For each gene, takes the column-wise mean across all probes assigned to it.
#' Only probes present in beta_matrix are used.
aggregate_to_gene <- function(beta_matrix, probe_gene_map) {
  available <- intersect(probe_gene_map$probe, rownames(beta_matrix))
  if (length(available) == 0)
    stop("No probes from probe_gene_map found in beta_matrix rownames.")

  map_sub <- probe_gene_map[probe_gene_map$probe %in% available, ]
  genes   <- unique(map_sub$gene)

  result <- matrix(
    NA_real_,
    nrow = length(genes),
    ncol = ncol(beta_matrix),
    dimnames = list(genes, colnames(beta_matrix))
  )

  for (g in genes) {
    probes <- map_sub$probe[map_sub$gene == g]
    vals   <- beta_matrix[probes, , drop = FALSE]
    result[g, ] <- if (nrow(vals) == 1) as.numeric(vals) else colMeans(vals, na.rm = TRUE)
  }

  result
}

# --- Sex identification from methylation data --------------------------------

#' Predict sample sex using median X- and Y-chromosome beta values.
#' Males cluster with high Y-methylation; females with low Y-methylation.
#' Returns a data frame with columns: sample, x_median, y_median, predicted_sex
identify_sex_from_beta <- function(beta_matrix, anno_df) {
  x_probes <- intersect(rownames(anno_df)[anno_df$chr == "chrX"], rownames(beta_matrix))
  y_probes <- intersect(rownames(anno_df)[anno_df$chr == "chrY"], rownames(beta_matrix))

  if (length(x_probes) < 10 || length(y_probes) < 5)
    warning("Too few sex-chromosome probes; sex prediction may be inaccurate.")

  x_med <- apply(beta_matrix[x_probes, , drop = FALSE], 2, median, na.rm = TRUE)
  y_med <- apply(beta_matrix[y_probes, , drop = FALSE], 2, median, na.rm = TRUE)

  sex_df <- data.frame(sample = colnames(beta_matrix), x_median = x_med, y_median = y_med)

  km <- kmeans(scale(sex_df[, c("x_median", "y_median")]), centers = 2, nstart = 10)
  cluster_y <- tapply(y_med, km$cluster, mean)
  male_cluster <- as.integer(names(which.max(cluster_y)))

  sex_df$predicted_sex <- ifelse(km$cluster == male_cluster, "Male", "Female")
  sex_df
}

# --- Spearman correlation engine ---------------------------------------------

#' Compute per-gene Spearman correlation between methylation and expression.
#'
#' Parameters:
#'   meth_gene_matrix : genes × samples matrix of mean beta values
#'   expr_gene_matrix : genes × samples matrix of log2 expression values
#'   r_threshold      : |rho| cutoff for calling positive/negative (default 0.3)
#'   p_threshold      : BH-adjusted p-value cutoff (default 0.05)
#'
#' Returns a data frame with columns:
#'   gene, rho, p_value, p_adj, n_samples, correlation_group
#'   where correlation_group ∈ {Positive, Negative, No correlation}
run_meth_expr_correlation <- function(meth_gene_matrix,
                                       expr_gene_matrix,
                                       r_threshold = 0.3,
                                       p_threshold = 0.05) {
  common_genes   <- intersect(rownames(meth_gene_matrix), rownames(expr_gene_matrix))
  common_samples <- intersect(colnames(meth_gene_matrix), colnames(expr_gene_matrix))

  if (length(common_genes) == 0)
    stop("No common genes between methylation and expression matrices.")
  if (length(common_samples) < 3)
    stop("Fewer than 3 matched samples — cannot compute meaningful correlations.")

  message(sprintf("  Correlating %d genes across %d matched samples ...",
                  length(common_genes), length(common_samples)))

  meth <- meth_gene_matrix[common_genes, common_samples]
  expr <- expr_gene_matrix[common_genes, common_samples]

  results <- data.frame(
    gene      = common_genes,
    rho       = NA_real_,
    p_value   = NA_real_,
    n_samples = length(common_samples),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(common_genes)) {
    m <- as.numeric(meth[i, ])
    e <- as.numeric(expr[i, ])
    if (sum(!is.na(m) & !is.na(e)) < 3) next
    if (stats::var(m, na.rm = TRUE) == 0 || stats::var(e, na.rm = TRUE) == 0) next

    ct <- tryCatch(
      stats::cor.test(m, e, method = "spearman", exact = FALSE),
      error = function(err) NULL
    )
    if (!is.null(ct)) {
      results$rho[i]     <- as.numeric(ct$estimate)
      results$p_value[i] <- ct$p.value
    }
  }

  results <- results[!is.na(results$p_value), ]
  results$p_adj <- stats::p.adjust(results$p_value, method = "BH")

  results$correlation_group <- dplyr::case_when(
    results$p_adj < p_threshold & results$rho >  r_threshold ~ "Positive",
    results$p_adj < p_threshold & results$rho < -r_threshold ~ "Negative",
    TRUE                                                       ~ "No correlation"
  )

  results[order(results$p_adj), ]
}

# --- Visualisation helpers ---------------------------------------------------

GROUP_COLOURS <- c(
  "Positive"       = "#E74C3C",
  "Negative"       = "#3498DB",
  "No correlation" = "#95A5A6"
)

#' Bar chart of correlation group proportions for one sex × region result
plot_correlation_groups <- function(cor_results, title = "") {
  counts <- table(cor_results$correlation_group)
  df <- data.frame(
    group = names(counts),
    n     = as.integer(counts),
    pct   = as.numeric(counts) / sum(counts) * 100
  )
  df$group <- factor(df$group, levels = c("Positive", "Negative", "No correlation"))

  ggplot2::ggplot(df, ggplot2::aes(x = group, y = pct, fill = group)) +
    ggplot2::geom_col(width = 0.6) +
    ggplot2::geom_text(
      ggplot2::aes(label = paste0(round(pct, 1), "%\n(n=", n, ")")),
      vjust = -0.3, size = 3.5
    ) +
    ggplot2::scale_fill_manual(values = GROUP_COLOURS) +
    ggplot2::labs(title = title, x = NULL, y = "% of genes") +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(legend.position = "none") +
    ggplot2::ylim(0, max(df$pct) * 1.2)
}

#' Scatter plot of methylation vs expression for a single gene
plot_gene_scatter <- function(meth_vec, expr_vec, gene_name,
                               sex_label, region_label) {
  df <- data.frame(methylation = meth_vec, expression = expr_vec)
  ct <- stats::cor.test(meth_vec, expr_vec, method = "spearman", exact = FALSE)

  ggplot2::ggplot(df, ggplot2::aes(x = methylation, y = expression)) +
    ggplot2::geom_point(alpha = 0.7, size = 2.5, colour = "#2C3E50") +
    ggplot2::geom_smooth(method = "lm", se = TRUE, colour = "#E74C3C") +
    ggplot2::labs(
      title    = paste0(gene_name, "  |  ", sex_label, "  |  ", region_label),
      subtitle = sprintf("Spearman rho = %.3f,  BH-adj p = %.3e",
                         ct$estimate, ct$p.value),
      x = "Mean beta (methylation)",
      y = "Log2 expression"
    ) +
    ggplot2::theme_classic(base_size = 12)
}

#' Side-by-side grouped bar chart comparing male vs female group proportions
plot_sex_comparison <- function(female_results, male_results, region_label) {
  make_df <- function(res, sex) {
    counts <- table(res$correlation_group)
    data.frame(
      sex   = sex,
      group = names(counts),
      pct   = as.numeric(counts) / sum(counts) * 100
    )
  }

  df <- rbind(make_df(female_results, "Female"), make_df(male_results, "Male"))
  df$group <- factor(df$group, levels = c("Positive", "Negative", "No correlation"))

  ggplot2::ggplot(df, ggplot2::aes(x = group, y = pct, fill = sex)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(0.7), width = 0.6) +
    ggplot2::scale_fill_manual(values = c(Female = "#E91E8C", Male = "#1E90E9")) +
    ggplot2::labs(
      title = paste("Male vs Female —", region_label),
      x = NULL, y = "% of genes", fill = "Sex"
    ) +
    ggplot2::theme_classic(base_size = 13)
}

message("data_preprocessing.R loaded.")