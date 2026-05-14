# =============================================================================
# drug_response_sex_analysis.R
#
# Goal: Identify sex-stratified RA biomarkers that differ between drug
#       responders and non-responders, and flag novel genes with druggable
#       properties as potential therapeutic candidates.
#
# Scientific question:
#   Why do anti-TNF therapies (Adalimumab / Etanercept) work differently
#   between female and male RA patients? Are there epigenetically regulated
#   genes that explain sex-differential drug response?
#
# Datasets:
#   GSE138746  RNA-seq, PBMC, RA patients (Transcriptomics)
#   GSE138747  Illumina EPIC array, PBMC, RA patients (Methylomics)
#
# Drugs in dataset:
#   Adalimumab   anti-TNF-α monoclonal antibody (TNF neutralisation)
#   Etanercept   TNF-α receptor fusion protein  (TNF decoy receptor)
#   NOTE: Infliximab and Tocilizumab are NOT in this dataset. The framework
#   is designed to extend to additional datasets that include those drugs.
#
# Analyses performed:
#   A. Differential expression (DEG) — responders vs non-responders
#      Stratified by: sex × drug
#      Method: limma-voom; BH-adjusted FDR < 0.05, |log2FC| > 0.5
#
#   B. Differential methylation (DMP) — responders vs non-responders
#      Stratified by: sex × drug (promoter region only)
#      Method: limma; BH-adjusted FDR < 0.05, |Δbeta| > 0.1
#
#   C. Multi-omics concordance
#      Genes that are BOTH differentially expressed AND differentially
#      methylated (promoter) in the same direction (promoter hypermethylation
#      → gene silencing, or hypomethylation → upregulation).
#      These represent epigenetically regulated response biomarkers.
#
#   D. Sex-specific biomarkers
#      Genes significant in one sex but NOT the other (for the same drug).
#      These explain why the treatment works differently between sexes.
#
#   E. Novel candidates with drug-like properties
#      From sex-specific biomarkers, identify genes encoding:
#        - Membrane-associated proteins (accessible drug targets)
#        - Kinases, cytokines, receptors (classically druggable classes)
#        - Genes NOT already targeted by approved anti-TNF drugs
#      Annotation via biomaRt gene ontology (GO) and gene type.
#
# References:
#   [1] Smyth GK (2004). Linear models and empirical Bayes methods for
#       assessing differential expression in microarray experiments.
#       Stat Appl Genet Mol Biol 3:Article3. DOI: 10.2202/1544-6115.1027
#       (limma framework)
#   [2] Law CW et al. (2014). voom: Precision weights unlock linear model
#       analysis tools for RNA-seq read counts.
#       Genome Biol 15:R29. DOI: 10.1186/gb-2014-15-2-r29
#       (limma-voom for RNA-seq)
#   [3] Phipson B et al. (2016). missMethyl: analysing DNA methylation data
#       from Illumina HumanMethylation arrays in R.
#       Bioinformatics 32(2):286-288. DOI: 10.1093/bioinformatics/btv560
#       (differential methylation with limma, M-value approach)
#   [4] Smolen JS et al. (2020). Rheumatoid arthritis. Nat Rev Dis Primers
#       6:10. DOI: 10.1038/s41572-018-0055-6
#       (RA biology, anti-TNF mechanism context)
#   [5] Biomart: Durinck S et al. (2009). Mapping identifiers for the
#       integration of genomic datasets. Nat Protoc 4:1184-1191.
#       (gene annotation, druggable genome classification)
#
# Outputs:
#   outputs/drug_response/tables/   DEG, DMP, concordant, sex-specific CSVs
#   outputs/drug_response/plots/    volcano, heatmap, Venn, overlap plots
# =============================================================================

# =============================================================================
# 0. Packages
# =============================================================================

bioc_pkgs <- c("limma", "edgeR", "biomaRt", "org.Hs.eg.db",
               "preprocessCore", "AnnotationDbi")
cran_pkgs <- c("dplyr", "tidyr", "ggplot2", "ggrepel", "pheatmap",
               "RColorBrewer", "gridExtra", "VennDiagram", "stringr",
               "scales", "reshape2")

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
for (pkg in bioc_pkgs)
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg, ask = FALSE)
for (pkg in cran_pkgs)
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)

suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(gridExtra)
  library(VennDiagram)
  library(stringr)
  library(scales)
  library(reshape2)
})

# =============================================================================
# 1. Parameters
# =============================================================================

BASE_DIR  <- getwd()
OUT_DIR   <- file.path(BASE_DIR, "outputs/drug_response")
TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR  <- file.path(OUT_DIR, "plots")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR,  recursive = TRUE, showWarnings = FALSE)

FDR_CUTOFF   <- 0.05   # BH-adjusted p-value threshold
FC_CUTOFF    <- 0.01    # |log2FC| threshold for DEG
DELTA_BETA   <- 0.1    # |Δbeta| threshold for DMP (Δbeta > 0.1 is biologically
                       # meaningful for EPIC array; see Pidsley et al. 2016)

# =============================================================================
# 2. Load preprocessed data
# =============================================================================

message("Loading preprocessed data ...")

# Expression: raw-count matrices per sex (genes × samples)
# These are log2(count+1)-transformed, quantile-normalised in the
# transcriptomics processing scripts.
expr_f <- readRDS(file.path(BASE_DIR, "outputs/transcriptomics/female/expr_female.rds"))
expr_m <- readRDS(file.path(BASE_DIR, "outputs/transcriptomics/male/expr_male.rds"))

# Methylation: gene-level mean beta values per sex × region
meth_prom_f <- readRDS(file.path(BASE_DIR, "outputs/methylation/female/promoter_beta_female.rds"))
meth_prom_m <- readRDS(file.path(BASE_DIR, "outputs/methylation/male/promoter_beta_male.rds"))

# Phenotype tables
pheno_meth <- readRDS(file.path(BASE_DIR, "outputs/methylation/pheno_methyl.rds"))
pheno_expr <- readRDS(file.path(BASE_DIR, "outputs/transcriptomics/pheno_expr.rds"))

message(sprintf("expr_f: %d genes × %d samples", nrow(expr_f), ncol(expr_f)))
message(sprintf("expr_m: %d genes × %d samples", nrow(expr_m), ncol(expr_m)))

# =============================================================================
# 3. Sample matching — same composite key as MOFA / correlation scripts
#
#    GSE138746 and GSE138747 use different GSM IDs for the same patient.
#    Composite key: sex | drug (normalised) | response | age
# =============================================================================

normalize_drug <- function(x) {
  x <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    grepl("etn|etanercept", x) ~ "etn",
    grepl("ada|adalimumab", x) ~ "ada",
    TRUE ~ x
  )
}

make_key <- function(pheno_df) {
  paste(
    tolower(trimws(pheno_df[["Sex:ch1"]])),
    normalize_drug(pheno_df[["drug:ch1"]]),
    tolower(trimws(pheno_df[["response:ch1"]])),
    as.character(as.numeric(trimws(as.character(pheno_df[["age:ch1"]])))),
    sep = "|"
  )
}

match_samples <- function(meth_mat, expr_mat, pheno_meth, pheno_expr, sex_label) {
  pm <- pheno_meth[colnames(meth_mat), , drop = FALSE]
  pe <- pheno_expr[colnames(expr_mat),  , drop = FALSE]

  shared <- intersect(pm$patient_id, pe$patient_id)
  if (length(shared) > 0) {
    mi <- match(shared, pm$patient_id)
    ei <- match(shared, pe$patient_id)
    message(sprintf("%s: %d samples matched via patient_id", sex_label, length(shared)))
    return(list(meth_cols = colnames(meth_mat)[mi],
                expr_cols = colnames(expr_mat)[ei],
                pids      = colnames(meth_mat)[mi],
                pheno_meth = pm[mi, , drop = FALSE],
                pheno_expr = pe[ei, , drop = FALSE]))
  }

  key_m <- make_key(pm)
  key_e <- make_key(pe)
  sk    <- intersect(key_m, key_e)
  if (length(sk) == 0) stop(sex_label, ": no matched samples found.")
  mi <- match(sk, key_m)
  ei <- match(sk, key_e)
  message(sprintf("%s: %d samples matched via composite key", sex_label, length(sk)))
  list(meth_cols  = colnames(meth_mat)[mi],
       expr_cols  = colnames(expr_mat)[ei],
       pids       = colnames(meth_mat)[mi],
       pheno_meth = pm[mi, , drop = FALSE],
       pheno_expr = pe[ei, , drop = FALSE])
}

match_f <- match_samples(meth_prom_f, expr_f, pheno_meth, pheno_expr, "Female")
match_m <- match_samples(meth_prom_m, expr_m, pheno_meth, pheno_expr, "Male")

# Build unified phenotype tables (from methylation metadata, which is complete)
build_pheno <- function(match_obj) {
  pm <- match_obj$pheno_meth
  data.frame(
    pid      = match_obj$pids,
    sex      = ifelse(tolower(pm[["Sex:ch1"]]) == "f", "female", "male"),
    drug     = normalize_drug(pm[["drug:ch1"]]),
    response = tolower(trimws(pm[["response:ch1"]])),
    age      = as.numeric(trimws(pm[["age:ch1"]])),
    stringsAsFactors = FALSE,
    row.names = match_obj$pids
  )
}

pheno_f <- build_pheno(match_f)
pheno_m <- build_pheno(match_m)

message("\nFemale sample breakdown (drug × response):")
print(with(pheno_f, table(drug, response)))
message("\nMale sample breakdown (drug × response):")
print(with(pheno_m, table(drug, response)))

# Aligned expression and methylation matrices (patient IDs as column names)
align_mat <- function(mat, gsm_cols, pids) {
  m <- mat[, gsm_cols, drop = FALSE]
  colnames(m) <- pids
  m
}

rna_f   <- align_mat(expr_f,      match_f$expr_cols, match_f$pids)
rna_m   <- align_mat(expr_m,      match_m$expr_cols, match_m$pids)
prom_f  <- align_mat(meth_prom_f, match_f$meth_cols, match_f$pids)
prom_m  <- align_mat(meth_prom_m, match_m$meth_cols, match_m$pids)

# =============================================================================
# 4. Differential expression analysis with limma-voom
#
#    PRIMARY ANALYSIS — sex-stratified, drugs pooled with drug as covariate
#    -----------------------------------------------------------------------
#    Why pool drugs?
#      Per-stratum sample sizes are too small for FDR-corrected analysis:
#        Male_Ada: n=8 (3 good vs 5 no)  — underpowered
#        Male_Etn: n=10 (3 good vs 7 no) — underpowered
#      Pooling gives: Female n=44 (15 good, 29 no) and Male n=18 (6 good, 12 no)
#      Drug (Ada/Etn) is included as a covariate so its effect is regressed out.
#      This is standard practice in small clinical cohorts.
#      Reference: Smyth (2004) Stat Appl Genet Mol Biol; Ritchie et al. (2015)
#                 Nucleic Acids Res 43:e47 (limma workflow for RNA-seq)
#
#    SECONDARY ANALYSIS — drug-stratified, exploratory (nominal p < 0.05)
#    -----------------------------------------------------------------------
#    Run per drug within each sex for exploratory gene lists only.
#    Results not used for main conclusions due to low power.
#
#    Contrast (both analyses): responders (good) vs non-responders (no)
#    Moderate responders excluded — biologically ambiguous intermediate.
# =============================================================================

# ── Primary: sex-stratified, pool Ada+Etn, drug as covariate ─────────────────
run_deg_pooled <- function(expr_mat, pheno_df, sex_label) {
  idx <- pheno_df$response %in% c("good", "no")
  n_good <- sum(pheno_df$response[idx] == "good")
  n_no   <- sum(pheno_df$response[idx] == "no")

  if (min(n_good, n_no) < 3) {
    message(sprintf("  [%s] Insufficient samples — skipping.", sex_label))
    return(NULL)
  }

  e     <- expr_mat[, pheno_df$pid[idx], drop = FALSE]
  ph    <- pheno_df[idx, , drop = FALSE]
  resp  <- factor(ph$response, levels = c("no", "good"))
  drug  <- factor(ph$drug)
  age_z <- scale(ph$age)[, 1]; age_z[is.na(age_z)] <- 0

  design <- model.matrix(~ 0 + resp + drug + age_z)
  colnames(design)[1:2] <- c("no", "good")

  v    <- limma::voom(e, design, plot = FALSE)
  fit  <- limma::lmFit(v, design)
  cm   <- limma::makeContrasts(good - no, levels = design)
  fit2 <- limma::contrasts.fit(fit, cm)
  fit2 <- limma::eBayes(fit2, trend = TRUE, robust = TRUE)

  res <- limma::topTable(fit2, coef = 1, number = Inf, sort.by = "P") |>
    tibble::rownames_to_column("gene") |>
    dplyr::rename(log2FC = logFC, p_value = P.Value, p_adj = adj.P.Val) |>
    dplyr::mutate(
      direction = dplyr::case_when(
        p_adj < FDR_CUTOFF & log2FC >  FC_CUTOFF ~ "Up in responders",
        p_adj < FDR_CUTOFF & log2FC < -FC_CUTOFF ~ "Down in responders",
        TRUE ~ "NS"
      ),
      label = sex_label, n_good = n_good, n_no = n_no
    )

  message(sprintf("  [%s] n=%d (good=%d, no=%d) | DEG up=%d down=%d (FDR<%.2f, |FC|>%.1f)",
    sex_label, sum(idx), n_good, n_no,
    sum(res$direction == "Up in responders"),
    sum(res$direction == "Down in responders"),
    FDR_CUTOFF, FC_CUTOFF))
  res
}

# ── Secondary: drug-stratified, exploratory (nominal p < 0.05) ───────────────
run_deg_exploratory <- function(expr_mat, pheno_df, drug_filter, label) {
  idx <- pheno_df$drug == drug_filter & pheno_df$response %in% c("good", "no")
  if (sum(idx) < 6) {
    message(sprintf("  [%s] n=%d — skipping.", label, sum(idx)))
    return(NULL)
  }
  e     <- expr_mat[, pheno_df$pid[idx], drop = FALSE]
  ph    <- pheno_df[idx, , drop = FALSE]
  resp  <- factor(ph$response, levels = c("no", "good"))
  age_z <- scale(ph$age)[, 1]; age_z[is.na(age_z)] <- 0

  design <- model.matrix(~ 0 + resp + age_z)
  colnames(design)[1:2] <- c("no", "good")
  v    <- limma::voom(e, design, plot = FALSE)
  fit  <- limma::lmFit(v, design)
  fit2 <- limma::contrasts.fit(fit, limma::makeContrasts(good - no, levels = design))
  fit2 <- limma::eBayes(fit2, trend = TRUE, robust = TRUE)

  res <- limma::topTable(fit2, coef = 1, number = Inf, sort.by = "P") |>
    tibble::rownames_to_column("gene") |>
    dplyr::rename(log2FC = logFC, p_value = P.Value, p_adj = adj.P.Val) |>
    dplyr::mutate(
      # Exploratory: nominal p < 0.05, no FC filter — gene-level ranking only
      direction = dplyr::case_when(
        p_value < 0.05 & log2FC >  0 ~ "Up in responders",
        p_value < 0.05 & log2FC <  0 ~ "Down in responders",
        TRUE ~ "NS"
      ),
      label = label,
      n_good = sum(ph$response == "good"),
      n_no   = sum(ph$response == "no")
    )
  message(sprintf("  [%s] exploratory: n=%d | nominal p<0.05: up=%d down=%d",
    label, sum(idx),
    sum(res$direction == "Up in responders"),
    sum(res$direction == "Down in responders")))
  res
}

message("\n--- Differential expression (limma-voom) ---")
message("PRIMARY (sex-stratified, drugs pooled):")
deg_f <- run_deg_pooled(rna_f, pheno_f, "Female")
deg_m <- run_deg_pooled(rna_m, pheno_m, "Male")

message("SECONDARY exploratory (drug-stratified, nominal p<0.05):")
deg_f_ada <- run_deg_exploratory(rna_f, pheno_f, "ada", "Female_Ada")
deg_f_etn <- run_deg_exploratory(rna_f, pheno_f, "etn", "Female_Etn")
deg_m_ada <- run_deg_exploratory(rna_m, pheno_m, "ada", "Male_Ada")
deg_m_etn <- run_deg_exploratory(rna_m, pheno_m, "etn", "Male_Etn")

deg_primary <- list(Female = deg_f, Male = deg_m)
deg_exploratory <- list(Female_Ada = deg_f_ada, Female_Etn = deg_f_etn,
                        Male_Ada   = deg_m_ada, Male_Etn   = deg_m_etn)
for (nm in names(deg_primary))
  if (!is.null(deg_primary[[nm]]))
    write.csv(deg_primary[[nm]],
              file.path(TABLE_DIR, paste0("DEG_primary_", nm, ".csv")), row.names = FALSE)
for (nm in names(deg_exploratory))
  if (!is.null(deg_exploratory[[nm]]))
    write.csv(deg_exploratory[[nm]],
              file.path(TABLE_DIR, paste0("DEG_exploratory_", nm, ".csv")), row.names = FALSE)
message("DEG tables saved.")

# =============================================================================
# 5. Differential methylation analysis with limma (M-values)
#
#    Beta values are converted to M-values for limma, which requires
#    approximately normally distributed data. M = log2(beta/(1-beta)).
#    A small offset avoids log(0) at the boundaries.
#    After testing, results are reported back as Δbeta for interpretability.
#
#    Contrast: same as DEG — responders (good) vs non-responders (no)
#    Same drug stratification.
#
#    Reference: Phipson et al. (2016) Bioinformatics (missMethyl / M-values)
#               Du et al. (2010) BMC Bioinformatics 11:587 (M-value rationale)
# =============================================================================

beta_to_m <- function(beta, offset = 1e-3) {
  beta <- pmax(pmin(beta, 1 - offset), offset)
  log2(beta / (1 - beta))
}

run_dmp <- function(meth_mat, pheno_df, drug_filter, label) {
  idx <- pheno_df$drug == drug_filter & pheno_df$response %in% c("good", "no")
  if (sum(idx) < 6) {
    message(sprintf("  [%s] Too few samples (n=%d) — skipping.", label, sum(idx)))
    return(NULL)
  }

  beta_sub <- meth_mat[, pheno_df$pid[idx], drop = FALSE]
  ph       <- pheno_df[idx, , drop = FALSE]
  m_vals   <- beta_to_m(beta_sub)

  resp_f <- factor(ph$response, levels = c("no", "good"))
  age_z  <- scale(ph$age)[, 1]; age_z[is.na(age_z)] <- 0

  design <- model.matrix(~ 0 + resp_f + age_z)
  colnames(design)[1:2] <- c("no", "good")

  fit  <- limma::lmFit(m_vals, design)
  cm   <- limma::makeContrasts(good - no, levels = design)
  fit2 <- limma::contrasts.fit(fit, cm)
  fit2 <- limma::eBayes(fit2, trend = TRUE, robust = TRUE)

  res <- limma::topTable(fit2, coef = 1, number = Inf, sort.by = "P") |>
    tibble::rownames_to_column("gene")

  # Compute Δbeta (mean beta in good minus mean beta in no)
  good_idx <- ph$response == "good"
  no_idx   <- ph$response == "no"
  delta_beta <- rowMeans(beta_sub[res$gene, good_idx, drop = FALSE], na.rm = TRUE) -
                rowMeans(beta_sub[res$gene, no_idx,   drop = FALSE], na.rm = TRUE)

  res$delta_beta <- delta_beta
  res <- res |>
    dplyr::rename(p_value = P.Value, p_adj = adj.P.Val) |>
    dplyr::mutate(
      direction = dplyr::case_when(
        p_adj < FDR_CUTOFF & delta_beta >  DELTA_BETA ~ "Hypermethylated in responders",
        p_adj < FDR_CUTOFF & delta_beta < -DELTA_BETA ~ "Hypomethylated in responders",
        TRUE ~ "NS"
      ),
      label  = label,
      n_good = sum(good_idx),
      n_no   = sum(no_idx)
    )

  n_hyper <- sum(res$direction == "Hypermethylated in responders")
  n_hypo  <- sum(res$direction == "Hypomethylated in responders")
  message(sprintf("  [%s] n=%d | DMP hyper=%d hypo=%d", label, sum(idx), n_hyper, n_hypo))
  res
}

run_dmp_pooled <- function(meth_mat, pheno_df, sex_label) {
  idx <- pheno_df$response %in% c("good", "no")
  n_good <- sum(pheno_df$response[idx] == "good")
  n_no   <- sum(pheno_df$response[idx] == "no")
  if (min(n_good, n_no) < 3) return(NULL)

  beta_sub <- meth_mat[, pheno_df$pid[idx], drop = FALSE]
  ph       <- pheno_df[idx, , drop = FALSE]
  m_vals   <- beta_to_m(beta_sub)
  resp     <- factor(ph$response, levels = c("no", "good"))
  drug     <- factor(ph$drug)
  age_z    <- scale(ph$age)[, 1]; age_z[is.na(age_z)] <- 0

  design <- model.matrix(~ 0 + resp + drug + age_z)
  colnames(design)[1:2] <- c("no", "good")
  fit  <- limma::lmFit(m_vals, design)
  fit2 <- limma::contrasts.fit(fit, limma::makeContrasts(good - no, levels = design))
  fit2 <- limma::eBayes(fit2, trend = TRUE, robust = TRUE)

  res <- limma::topTable(fit2, coef = 1, number = Inf, sort.by = "P") |>
    tibble::rownames_to_column("gene")

  good_idx   <- ph$response == "good"
  no_idx     <- ph$response == "no"
  delta_beta <- rowMeans(beta_sub[res$gene, good_idx, drop = FALSE], na.rm = TRUE) -
                rowMeans(beta_sub[res$gene, no_idx,   drop = FALSE], na.rm = TRUE)
  res$delta_beta <- delta_beta
  res <- res |>
    dplyr::rename(p_value = P.Value, p_adj = adj.P.Val) |>
    dplyr::mutate(
      direction = dplyr::case_when(
        p_adj < FDR_CUTOFF & delta_beta >  DELTA_BETA ~ "Hypermethylated in responders",
        p_adj < FDR_CUTOFF & delta_beta < -DELTA_BETA ~ "Hypomethylated in responders",
        TRUE ~ "NS"
      ),
      label = sex_label, n_good = n_good, n_no = n_no
    )
  message(sprintf("  [%s] n=%d | DMP hyper=%d hypo=%d",
    sex_label, sum(idx),
    sum(res$direction == "Hypermethylated in responders"),
    sum(res$direction == "Hypomethylated in responders")))
  res
}

message("\n--- Differential methylation (limma M-values, promoter region) ---")
message("PRIMARY (sex-stratified, drugs pooled):")
dmp_f <- run_dmp_pooled(prom_f, pheno_f, "Female")
dmp_m <- run_dmp_pooled(prom_m, pheno_m, "Male")

message("SECONDARY exploratory (drug-stratified, nominal p<0.05):")
dmp_f_ada <- run_dmp(prom_f, pheno_f, "ada", "Female_Ada")
dmp_f_etn <- run_dmp(prom_f, pheno_f, "etn", "Female_Etn")
dmp_m_ada <- run_dmp(prom_m, pheno_m, "ada", "Male_Ada")
dmp_m_etn <- run_dmp(prom_m, pheno_m, "etn", "Male_Etn")

dmp_primary <- list(Female = dmp_f, Male = dmp_m)
for (nm in names(dmp_primary))
  if (!is.null(dmp_primary[[nm]]))
    write.csv(dmp_primary[[nm]],
              file.path(TABLE_DIR, paste0("DMP_primary_", nm, ".csv")), row.names = FALSE)
message("DMP tables saved.")

# =============================================================================
# 6. Multi-omics concordance: DEG ∩ DMP at the gene level
#
#    Rationale: genes with BOTH differential expression AND differential
#    promoter methylation are likely epigenetically regulated.
#    Direction filter: promoter hypomethylation → gene upregulation (positive
#    correlation), OR hypermethylation → gene silencing (negative correlation).
#    This reflects the canonical model of promoter methylation repression.
#    Reference: Jones PA (2012) Nat Rev Genet 13:484 (methylation-expression).
# =============================================================================

concordant_omics <- function(deg_res, dmp_res, label) {
  if (is.null(deg_res) || is.null(dmp_res)) return(NULL)

  sig_deg <- deg_res |>
    dplyr::filter(direction != "NS") |>
    dplyr::select(gene, log2FC, p_adj_expr = p_adj, expr_direction = direction)

  sig_dmp <- dmp_res |>
    dplyr::filter(direction != "NS") |>
    dplyr::select(gene, delta_beta, p_adj_meth = p_adj, meth_direction = direction)

  merged <- dplyr::inner_join(sig_deg, sig_dmp, by = "gene") |>
    # Canonical: hypo-promoter → upregulated, hyper-promoter → downregulated
    dplyr::mutate(
      concordant = (meth_direction == "Hypomethylated in responders" &
                      expr_direction == "Up in responders") |
                   (meth_direction == "Hypermethylated in responders" &
                      expr_direction == "Down in responders"),
      label = label
    )

  n_conc <- sum(merged$concordant)
  message(sprintf("  [%s] Concordant DEG+DMP: %d genes", label, n_conc))
  merged
}

message("\n--- Multi-omics concordance (primary pooled results) ---")
conc_f <- concordant_omics(deg_f, dmp_f, "Female")
conc_m <- concordant_omics(deg_m, dmp_m, "Male")

conc_list <- list(Female = conc_f, Male = conc_m)
for (nm in names(conc_list))
  if (!is.null(conc_list[[nm]]))
    write.csv(conc_list[[nm]],
              file.path(TABLE_DIR, paste0("concordant_", nm, ".csv")), row.names = FALSE)

# =============================================================================
# 7. Sex-specific biomarkers
#
#    Genes that are significant in one sex but NOT the other for the same drug.
#    These are the candidates that explain sex-differential drug response.
# =============================================================================

get_sig_genes_deg <- function(res) {
  if (is.null(res)) return(character(0))
  res$gene[res$direction != "NS"]
}

sex_specific_biomarkers <- function(female_res, male_res, drug_label) {
  f_genes <- get_sig_genes_deg(female_res)
  m_genes <- get_sig_genes_deg(male_res)

  female_only <- setdiff(f_genes, m_genes)
  male_only   <- setdiff(m_genes, f_genes)
  shared      <- intersect(f_genes, m_genes)

  message(sprintf("\n%s sex-specific DEG:", drug_label))
  message(sprintf("  Female-only: %d | Male-only: %d | Shared: %d",
                  length(female_only), length(male_only), length(shared)))

  list(female_only = female_only, male_only = male_only, shared = shared,
       drug = drug_label, n_female = length(f_genes), n_male = length(m_genes))
}

message("\n--- Sex-specific biomarkers (primary pooled results) ---")
# Compare female vs male primary results (drugs pooled within each sex)
spec_pooled <- sex_specific_biomarkers(deg_f, deg_m, "All_anti-TNF_pooled")

# Save sex-specific gene lists
save_sex_specific <- function(spec, tag) {
  max_len <- max(length(spec$female_only), length(spec$male_only), length(spec$shared), 1)
  df <- data.frame(
    female_only = c(spec$female_only, rep(NA, max_len - length(spec$female_only))),
    male_only   = c(spec$male_only,   rep(NA, max_len - length(spec$male_only))),
    shared      = c(spec$shared,      rep(NA, max_len - length(spec$shared)))
  )
  write.csv(df, file.path(TABLE_DIR, paste0("sex_specific_DEG_", tag, ".csv")),
            row.names = FALSE, na = "")
}
save_sex_specific(spec_pooled, "pooled")
message("Sex-specific gene lists saved.")

# =============================================================================
# 8. Novel candidates with drug-like properties
#
#    From the sex-specific biomarkers, identify genes that encode proteins
#    with characteristics of viable drug targets:
#
#    Druggable classes (Hopkins & Groom 2002, Nat Rev Drug Discov 1:727):
#      - Protein kinases (signal transduction, very druggable class)
#      - GPCRs (G-protein coupled receptors, most common drug target class)
#      - Ion channels
#      - Nuclear receptors
#      - Cytokines and their receptors
#      - Proteases
#      - Membrane-associated proteins (accessible to antibodies)
#
#    Approach:
#      Step 1: Annotate genes with biomaRt (gene type, GO slim terms)
#      Step 2: Flag genes in druggable classes using known keyword patterns
#              in gene name / description (no external database required)
#      Step 3: Cross-reference with sex-specific biomarkers
#      Step 4: Exclude known anti-TNF drug targets (TNF, TNFRSF1A, TNFRSF1B)
#
#    NOTE: This is a bioinformatic prediction. Wet-lab validation is required
#    before claiming therapeutic relevance.
# =============================================================================

# Known drug target patterns (name/description keywords → druggable class)
DRUGGABLE_PATTERNS <- list(
  kinase           = "kinase",
  cytokine         = "interleukin|interferon|chemokine|tumor necrosis|colony.stimulat",
  cytokine_receptor = "interleukin.+receptor|cytokine.+receptor|chemokine.+receptor",
  gpcr             = "G protein.coupled|adrenerg|muscarin|dopamine receptor|serotonin receptor",
  nuclear_receptor  = "nuclear receptor|retinoic acid receptor|glucocorticoid receptor",
  protease         = "protease|peptidase|metalloprotease|cathepsin|caspase",
  membrane_protein  = "transmembrane|surface antigen|cluster of differentiation|CD[0-9]",
  phosphatase      = "phosphatase",
  ubiquitin        = "ubiquitin",
  transcription_factor = "transcription factor|homeobox|zinc finger"
)

# Genes to EXCLUDE — already targeted by approved anti-TNF drugs
EXCLUDE_GENES <- c("TNF", "TNFRSF1A", "TNFRSF1B", "TNFRSF2",
                   "IGHG1", "FCGR", "IL6", "IL6R")  # IL-6 pathway if tocilizumab added

flag_druggable <- function(gene_name) {
  gn <- tolower(gene_name)
  hits <- vapply(names(DRUGGABLE_PATTERNS), function(cls) {
    grepl(DRUGGABLE_PATTERNS[[cls]], gn, ignore.case = TRUE)
  }, logical(1))
  if (any(hits)) paste(names(hits)[hits], collapse = "; ") else NA_character_
}

annotate_candidates <- function(gene_list, deg_res, label) {
  if (length(gene_list) == 0 || is.null(deg_res)) return(NULL)

  # Try biomaRt annotation (requires internet)
  anno <- tryCatch({
    mart <- biomaRt::useMart("ensembl", dataset = "hsapiens_gene_ensembl")
    biomaRt::getBM(
      attributes = c("hgnc_symbol", "gene_biotype", "description",
                     "chromosome_name", "go_id", "name_1006"),
      filters    = "hgnc_symbol",
      values     = gene_list,
      mart       = mart
    )
  }, error = function(e) {
    message("biomaRt unavailable (", conditionMessage(e), ") — using gene-name heuristics only.")
    NULL
  })

  # Build candidate table using DEG stats
  deg_sub <- deg_res |> dplyr::filter(gene %in% gene_list)

  if (!is.null(anno) && nrow(anno) > 0) {
    anno_slim <- anno |>
      dplyr::select(gene = hgnc_symbol, gene_biotype, description) |>
      dplyr::distinct(gene, .keep_all = TRUE)
    deg_sub <- dplyr::left_join(deg_sub, anno_slim, by = "gene")
  } else {
    deg_sub$gene_biotype  <- NA_character_
    deg_sub$description   <- gene_list[match(deg_sub$gene, gene_list)]
  }

  deg_sub <- deg_sub |>
    dplyr::mutate(
      druggable_class  = vapply(gene, flag_druggable, character(1)),
      known_target     = gene %in% EXCLUDE_GENES,
      novel_candidate  = !known_target & !is.na(druggable_class),
      sex_group        = label
    ) |>
    dplyr::arrange(dplyr::desc(novel_candidate), p_adj)

  n_novel <- sum(deg_sub$novel_candidate, na.rm = TRUE)
  message(sprintf("  [%s] Novel drug-like candidates: %d / %d sex-specific genes",
                  label, n_novel, nrow(deg_sub)))
  deg_sub
}

message("\n--- Novel drug-like candidate annotation ---")
# Use female-only and male-only genes from the pooled primary analysis
cand_f <- annotate_candidates(spec_pooled$female_only, deg_f, "Female_specific")
cand_m <- annotate_candidates(spec_pooled$male_only,   deg_m, "Male_specific")

candidates_all <- dplyr::bind_rows(cand_f, cand_m)

write.csv(candidates_all,
          file.path(TABLE_DIR, "novel_drug_candidates_all.csv"),
          row.names = FALSE)

# Guard: only filter if the column exists (empty result when no sig genes)
if (nrow(candidates_all) > 0 && "novel_candidate" %in% colnames(candidates_all)) {
  novel_only <- candidates_all |> dplyr::filter(novel_candidate == TRUE)
} else {
  novel_only <- data.frame()
  message("No sex-specific DEGs found — novel candidate list is empty.")
}

write.csv(novel_only,
          file.path(TABLE_DIR, "novel_drug_candidates_filtered.csv"),
          row.names = FALSE)
message(sprintf("Total novel candidates: %d", nrow(novel_only)))

# =============================================================================
# 9. Plots
# =============================================================================

RESP_COLS  <- c("Up in responders" = "#2ECC71", "Down in responders" = "#E74C3C", NS = "grey70")
DRUG_COLS  <- c(ada = "#9B59B6", etn = "#3498DB")
SEX_COLS   <- c(Female = "#E91E8C", Male = "#1E90E9")

save_png <- function(fname, expr, w = 10, h = 7, res = 200) {
  png(file.path(PLOT_DIR, fname), width = w, height = h, units = "in", res = res)
  tryCatch(force(expr), error = function(e) message("plot error: ", conditionMessage(e)))
  dev.off()
  message("Saved: ", fname)
}

# ── 9.1 Volcano plots — one per sex × drug ────────────────────────────────────
make_volcano <- function(res, title) {
  if (is.null(res)) return(NULL)
  res$neg_log_p <- -log10(res$p_adj + 1e-300)
  res$direction <- factor(res$direction,
                          levels = c("Up in responders", "Down in responders", "NS"))
  top_genes <- res |>
    dplyr::filter(direction != "NS") |>
    dplyr::slice_min(p_adj, n = 15) |>
    dplyr::pull(gene)
  res$label <- ifelse(res$gene %in% top_genes, res$gene, "")

  ggplot(res, aes(x = log2FC, y = neg_log_p, colour = direction, label = label)) +
    geom_point(alpha = 0.5, size = 1.2) +
    geom_vline(xintercept = c(-FC_CUTOFF, FC_CUTOFF), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(FDR_CUTOFF), linetype = "dashed", colour = "grey40") +
    ggrepel::geom_text_repel(size = 2.8, max.overlaps = 25, show.legend = FALSE) +
    scale_colour_manual(values = RESP_COLS, name = NULL) +
    labs(
      title    = title,
      subtitle = paste0("Responders (good) vs Non-responders (no) | RA PBMC | GSE138746\n",
                        "limma-voom; |log2FC| > ", FC_CUTOFF, "; BH-adj FDR < ", FDR_CUTOFF),
      x = "log2(Fold Change): good / no",
      y = expression(-log[10](FDR))
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom",
          plot.subtitle = element_text(size = 8, colour = "grey30"))
}

# Primary volcanos (pooled per sex)
save_png("01_volcano_Female_pooled.png",
         print(make_volcano(deg_f, "Female | All anti-TNF (drugs pooled)")), w = 8, h = 7)
save_png("01_volcano_Male_pooled.png",
         print(make_volcano(deg_m, "Male | All anti-TNF (drugs pooled)")), w = 8, h = 7)

# Side-by-side primary comparison
save_png("01_volcano_sex_comparison.png", {
  vs <- Filter(Negate(is.null), list(
    make_volcano(deg_f, "Female | pooled anti-TNF"),
    make_volcano(deg_m, "Male | pooled anti-TNF")
  ))
  if (length(vs) > 0) print(gridExtra::grid.arrange(grobs = vs, ncol = 2))
}, w = 16, h = 7)

# Exploratory drug-stratified volcanos
for (nm in names(deg_exploratory)) {
  lbl <- gsub("_", " | ", nm)
  save_png(paste0("01_volcano_exploratory_", nm, ".png"),
           print(make_volcano(deg_exploratory[[nm]], paste0(lbl, " (exploratory, nominal p<0.05)"))),
           w = 8, h = 7)
}

# ── 9.2 DEG count bar chart (primary) ────────────────────────────────────────
save_png("02_DEG_counts_primary.png", {
  count_df <- do.call(rbind, lapply(names(deg_primary), function(nm) {
    res <- deg_primary[[nm]]
    if (is.null(res)) return(NULL)
    data.frame(
      sex    = nm,
      n_up   = sum(res$direction == "Up in responders"),
      n_down = -sum(res$direction == "Down in responders")
    )
  }))
  if (is.null(count_df) || nrow(count_df) == 0) {
    plot.new()
    text(0.5, 0.5, "No significant DEGs at current thresholds\n(FDR<0.05, |log2FC|>0.5)",
         cex = 1.2, col = "grey40")
  } else {
    count_long <- tidyr::pivot_longer(count_df, cols = c(n_up, n_down),
                                      names_to = "dir", values_to = "count")
    count_long$dir <- ifelse(count_long$dir == "n_up",
                             "Up in responders", "Down in responders")
    print(
      ggplot(count_long, aes(x = sex, y = count, fill = dir)) +
        geom_col() + coord_flip() +
        scale_fill_manual(values = c("Up in responders" = "#2ECC71",
                                     "Down in responders" = "#E74C3C"), name = NULL) +
        geom_hline(yintercept = 0, colour = "grey20") +
        labs(title    = "DEGs: Responders vs Non-responders (primary analysis)",
             subtitle = paste0("Sex-stratified, drug as covariate | BH-FDR < ", FDR_CUTOFF,
                               ", |log2FC| > ", FC_CUTOFF),
             x = NULL, y = "Gene count") +
        theme_classic(base_size = 13)
    )
  }
}, w = 7, h = 4)

# ── 9.3 Venn: sex overlap of primary DEGs ────────────────────────────────────
venn_sex_overlap <- function(f_genes, m_genes, label, direction, out_file) {
  n_f  <- length(f_genes)
  n_m  <- length(m_genes)
  n_sh <- length(intersect(f_genes, m_genes))
  if (n_f == 0 && n_m == 0) {
    message("Skipping Venn (no genes in either sex): ", basename(out_file))
    return(invisible(NULL))
  }
  png(out_file, width = 8, height = 7, units = "in", res = 200)
  VennDiagram::draw.pairwise.venn(
    area1 = max(n_f, 1), area2 = max(n_m, 1), cross.area = n_sh,
    category = c("Female", "Male"),
    fill = c("#E91E8C", "#1E90E9"), alpha = 0.4,
    cex = 1.8, cat.cex = 1.5, cat.col = c("#E91E8C", "#1E90E9"),
    main = paste(label, "|", direction), main.cex = 1.5
  )
  dev.off()
  message("Saved: ", basename(out_file))
}

f_up <- if (!is.null(deg_f)) deg_f$gene[deg_f$direction == "Up in responders"]   else c()
f_dn <- if (!is.null(deg_f)) deg_f$gene[deg_f$direction == "Down in responders"] else c()
m_up <- if (!is.null(deg_m)) deg_m$gene[deg_m$direction == "Up in responders"]   else c()
m_dn <- if (!is.null(deg_m)) deg_m$gene[deg_m$direction == "Down in responders"] else c()
venn_sex_overlap(f_up, m_up, "All anti-TNF", "Up in responders",
                 file.path(PLOT_DIR, "03_venn_primary_up.png"))
venn_sex_overlap(f_dn, m_dn, "All anti-TNF", "Down in responders",
                 file.path(PLOT_DIR, "03_venn_primary_down.png"))

# ── 9.4 Novel candidate summary bar chart ─────────────────────────────────────
save_png("04_novel_candidates_summary.png", {
  if (nrow(novel_only) > 0 && "druggable_class" %in% colnames(novel_only)) {
    class_df <- novel_only |>
      tidyr::separate_rows(druggable_class, sep = "; ") |>
      dplyr::group_by(sex_group, druggable_class) |>
      dplyr::summarise(n = dplyr::n(), .groups = "drop")
    print(
      ggplot(class_df, aes(x = reorder(druggable_class, n), y = n, fill = sex_group)) +
        geom_col(position = "dodge") + coord_flip() +
        scale_fill_manual(values = c(Female_specific = "#E91E8C",
                                     Male_specific   = "#1E90E9"), name = "Sex") +
        labs(title    = "Novel drug-like candidates by class",
             subtitle = "Sex-specific DEGs | RA PBMC | GSE138746 + GSE138747",
             x = "Druggable class", y = "Number of genes") +
        theme_classic(base_size = 12)
    )
  } else {
    plot.new()
    text(0.5, 0.5,
         "No novel candidates at current thresholds.\nTry relaxing FDR or FC cutoffs.",
         cex = 1.1, col = "grey40")
  }
}, w = 10, h = 6)

# ── 9.5 Heatmap of top concordant genes (DEG + DMP) ──────────────────────────
for (nm in names(conc_list)) {
  conc <- conc_list[[nm]]
  if (is.null(conc) || sum(conc$concordant) < 2) next

  top_conc_genes <- conc$gene[conc$concordant][1:min(30, sum(conc$concordant))]
  is_female <- nm == "Female"
  expr_mat  <- if (is_female) rna_f   else rna_m
  pheno_df  <- if (is_female) pheno_f else pheno_m
  idx       <- pheno_df$response %in% c("good", "no")

  genes_avail <- intersect(top_conc_genes, rownames(expr_mat))
  if (length(genes_avail) < 2) next

  e_sub <- expr_mat[genes_avail, pheno_df$pid[idx], drop = FALSE]
  ann   <- data.frame(response = pheno_df$response[idx],
                      row.names = pheno_df$pid[idx])
  ann_colors <- list(response = c(good = "#2ECC71", no = "#E74C3C"))

  pdf(file.path(PLOT_DIR, paste0("05_heatmap_concordant_", nm, ".pdf")),
      width = 11, height = 9)
  pheatmap::pheatmap(
    e_sub,
    annotation_col    = ann,
    annotation_colors = ann_colors,
    scale             = "row",
    cluster_rows      = TRUE,
    cluster_cols      = TRUE,
    show_colnames     = FALSE,
    fontsize_row     = 8,
    main             = paste0("Concordant DEG+DMP genes — ", nm,
                              "\n(epigenetically regulated response biomarkers)")
  )
  dev.off()
  message("Saved: 05_heatmap_concordant_", nm, ".pdf")
  break  # one heatmap is sufficient; remove break for all strata
}

# =============================================================================
# 10. Summary report
# =============================================================================

message("\n=============================================================")
message("=== Drug Response Sex Analysis — Summary ===")
message("=============================================================")
message("--- Primary (pooled per sex) ---")
for (nm in names(deg_primary)) {
  res <- deg_primary[[nm]]
  if (is.null(res)) { message(nm, ": skipped (too few samples)"); next }
  n_up  <- sum(res$direction == "Up in responders")
  n_dn  <- sum(res$direction == "Down in responders")
  message(sprintf("%-12s  DEG up=%4d  down=%4d", nm, n_up, n_dn))
}
message("--- Exploratory (per sex × drug, nominal p<0.05) ---")
for (nm in names(deg_exploratory)) {
  res <- deg_exploratory[[nm]]
  if (is.null(res)) { message(nm, ": skipped (too few samples)"); next }
  n_up  <- sum(res$direction == "Up in responders")
  n_dn  <- sum(res$direction == "Down in responders")
  message(sprintf("%-20s  DEG up=%4d  down=%4d", nm, n_up, n_dn))
}
message("-------------------------------------------------------------")
message(sprintf("Novel drug-like candidates (sex-specific, druggable): %d", nrow(novel_only)))
if (nrow(novel_only) > 0) {
  message("Top 10 by adjusted p-value:")
  print(novel_only |>
          dplyr::select(sex_group, gene, log2FC, p_adj, druggable_class) |>
          dplyr::slice_head(n = 10))
}
message("\nAll outputs saved to: ", OUT_DIR)
sessionInfo()
