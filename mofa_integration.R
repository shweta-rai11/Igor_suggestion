# =============================================================================
# mofa_integration.R
#
# MOFA2 (Multi-Omics Factor Analysis v2) integration of RA multi-omics data.
#
# Datasets:
#   Transcriptomics: GSE138746  RNA-seq PBMC, RA patients
#   Methylomics:     GSE138747  Illumina EPIC array PBMC, RA patients
#
# Three views (modalities):
#   "RNA"             log2(count+1) expression matrix (genes × samples)
#   "Meth_promoter"   mean beta per gene, TSS200/TSS1500 probes (genes × samples)
#   "Meth_genebody"   mean beta per gene, Body/ExonBnd probes  (genes × samples)
#
# Two groups (MOFA+):
#   "Female"   matched female RA patients
#   "Male"     matched male RA patients
#
# Sex-stratified multi-group analysis allows MOFA+ to decompose:
#   - Shared factors: same latent structure in both sexes
#   - Sex-specific factors: driven by one sex only
#
# Sample matching:
#   GSE138746 and GSE138747 use different GSM accessions for the same patient.
#   Matching uses a composite key: sex | drug (normalised) | response | age.
#   This is the same strategy used in correlation_methylome_transcriptome.R.
#
# Feature selection:
#   Top N_FEATURES most variable genes per view (variance across all samples).
#   Consistent with MOFA2 best practice: reduces noise, focuses on informative
#   features, and decreases computation time.
#   Reference: Argelaguet et al. (2018) Methods section; MOFA2 vignette.
#
# Likelihood model:
#   All three views: "gaussian"
#   - RNA is log2-transformed → approximately Gaussian
#   - Beta values are [0,1] continuous; Gaussian is the standard approximation
#     used in MOFA2 for methylation (see Argelaguet et al. 2018, Fig 1 & S2).
#     Alternative: convert to M-values (logit) for stricter Gaussianity — see
#     the beta_to_mvalue() helper below.
#
# References:
#   [1] Argelaguet R et al. (2018). Multi-Omics Factor Analysis — a framework
#       for unsupervised integration of multi-omics data sets.
#       Mol Syst Biol 14(6):e8124. DOI: 10.15252/msb.20178124
#   [2] Argelaguet R et al. (2020). MOFA+: a statistical framework for
#       comprehensive integration of multi-modal single-cell data.
#       Genome Biol 21:111. DOI: 10.1186/s13059-020-02015-1
#   [3] MOFA2 Bioconductor package:
#       https://bioconductor.org/packages/release/bioc/html/MOFA2.html
#   [4] Phipson B et al. (2016). missMethyl: analysing DNA methylation data
#       from Illumina HumanMethylation arrays. Bioinformatics 32(2):286-288.
#       (M-value rationale for methylation normalisation)
#
# Outputs:
#   outputs/mofa/MOFA2_RA_model.hdf5    trained MOFA2 model
#   outputs/mofa/plots/                 all downstream figures (PDF + PNG)
#   outputs/mofa/tables/                factor scores and top weights (CSV)
# =============================================================================

# =============================================================================
# 0. Packages
# =============================================================================

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!requireNamespace("MOFA2", quietly = TRUE))
  BiocManager::install("MOFA2", ask = FALSE)

required_pkgs <- c("dplyr", "tidyr", "ggplot2", "ggrepel",
                   "pheatmap", "RColorBrewer", "gridExtra", "stringr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg)
}

suppressPackageStartupMessages({
  library(MOFA2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(gridExtra)
  library(stringr)
})

# =============================================================================
# 1. Paths and tunable parameters
# =============================================================================

BASE_DIR    <- getwd()
OUT_DIR     <- file.path(BASE_DIR, "outputs/mofa")
PLOT_DIR    <- file.path(OUT_DIR, "plots")
TABLE_DIR   <- file.path(OUT_DIR, "tables")
MODEL_FILE  <- file.path(OUT_DIR, "MOFA2_RA_model.hdf5")

dir.create(PLOT_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

N_FEATURES <- 5000   # top N most variable genes per view (Argelaguet 2018)
N_FACTORS  <- 15     # MOFA will prune inactive factors via ARD priors
SEED       <- 42

USE_MVALUES <- FALSE  # set TRUE to convert beta → M-values (more Gaussian)

# =============================================================================
# 2. Load preprocessed RDS files
# =============================================================================

message("Loading preprocessed data ...")

meth_prom_f  <- readRDS(file.path(BASE_DIR, "outputs/methylation/female/promoter_beta_female.rds"))
meth_body_f  <- readRDS(file.path(BASE_DIR, "outputs/methylation/female/genebody_beta_female.rds"))
meth_prom_m  <- readRDS(file.path(BASE_DIR, "outputs/methylation/male/promoter_beta_male.rds"))
meth_body_m  <- readRDS(file.path(BASE_DIR, "outputs/methylation/male/genebody_beta_male.rds"))
expr_f       <- readRDS(file.path(BASE_DIR, "outputs/transcriptomics/female/expr_female.rds"))
expr_m       <- readRDS(file.path(BASE_DIR, "outputs/transcriptomics/male/expr_male.rds"))
pheno_meth   <- readRDS(file.path(BASE_DIR, "outputs/methylation/pheno_methyl.rds"))
pheno_expr   <- readRDS(file.path(BASE_DIR, "outputs/transcriptomics/pheno_expr.rds"))

message(sprintf("Loaded: female expr %d × %d | male expr %d × %d",
                nrow(expr_f), ncol(expr_f), nrow(expr_m), ncol(expr_m)))
message(sprintf("Loaded: female meth_prom %d × %d | male meth_prom %d × %d",
                nrow(meth_prom_f), ncol(meth_prom_f), nrow(meth_prom_m), ncol(meth_prom_m)))

# =============================================================================
# 3. Sample matching (methylation GSM ↔ expression GSM via composite key)
#
#    GSE138747 (meth) and GSE138746 (expr) assign different GSM accession
#    numbers to the same patient. We match on sex|drug|response|age — the
#    same composite key used in correlation_methylome_transcriptome.R.
# =============================================================================

normalize_drug <- function(x) {
  x <- tolower(trimws(as.character(x)))
  dplyr::case_when(
    grepl("etn|etanercept", x) ~ "etn",
    grepl("ada|adalimumab", x) ~ "ada",
    TRUE ~ x
  )
}

make_composite_key <- function(pheno_df) {
  sex      <- tolower(trimws(as.character(pheno_df[["Sex:ch1"]])))
  drug     <- normalize_drug(pheno_df[["drug:ch1"]])
  response <- tolower(trimws(as.character(pheno_df[["response:ch1"]])))
  age      <- as.character(as.numeric(trimws(as.character(pheno_df[["age:ch1"]]))))
  paste(sex, drug, response, age, sep = "|")
}

match_samples <- function(meth_mat, expr_mat, pheno_meth, pheno_expr, sex_label) {
  pm <- pheno_meth[colnames(meth_mat), , drop = FALSE]
  pe <- pheno_expr[colnames(expr_mat),  , drop = FALSE]

  # Attempt 1: direct patient_id field
  shared <- intersect(pm$patient_id, pe$patient_id)
  if (length(shared) > 0) {
    mi <- match(shared, pm$patient_id)
    ei <- match(shared, pe$patient_id)
    message(sprintf("%s: %d samples matched via patient_id", sex_label, length(shared)))
    return(list(meth_cols   = colnames(meth_mat)[mi],
                expr_cols   = colnames(expr_mat)[ei],
                patient_ids = colnames(meth_mat)[mi]))
  }

  # Attempt 2: composite key  sex|drug|response|age
  message(sex_label, ": patient_id mismatch — using composite key sex|drug|response|age ...")
  key_m <- make_composite_key(pm)
  key_e <- make_composite_key(pe)
  shared_keys <- intersect(key_m, key_e)

  if (length(shared_keys) == 0)
    stop(sex_label, ": no samples matched. Check phenotype tables.")

  mi <- match(shared_keys, key_m)
  ei <- match(shared_keys, key_e)
  message(sprintf("%s: %d samples matched via composite key", sex_label, length(shared_keys)))
  list(meth_cols   = colnames(meth_mat)[mi],
       expr_cols   = colnames(expr_mat)[ei],
       patient_ids = colnames(meth_mat)[mi])  # methylation GSM as canonical ID
}

match_f <- match_samples(meth_prom_f, expr_f, pheno_meth, pheno_expr, "Female")
match_m <- match_samples(meth_prom_m, expr_m, pheno_meth, pheno_expr, "Male")

message(sprintf("Matched samples — Female: %d | Male: %d",
                length(match_f$patient_ids), length(match_m$patient_ids)))

# =============================================================================
# 4. Align matrices to matched patient IDs
# =============================================================================

align_mat <- function(mat, gsm_cols, patient_ids) {
  m <- mat[, gsm_cols, drop = FALSE]
  colnames(m) <- patient_ids
  m
}

rna_f   <- align_mat(expr_f,      match_f$expr_cols, match_f$patient_ids)
prom_f  <- align_mat(meth_prom_f, match_f$meth_cols, match_f$patient_ids)
body_f  <- align_mat(meth_body_f, match_f$meth_cols, match_f$patient_ids)

rna_m   <- align_mat(expr_m,      match_m$expr_cols, match_m$patient_ids)
prom_m  <- align_mat(meth_prom_m, match_m$meth_cols, match_m$patient_ids)
body_m  <- align_mat(meth_body_m, match_m$meth_cols, match_m$patient_ids)

# =============================================================================
# 5. Optional: convert beta values to M-values
#
#    M-value = logit(beta) = log2(beta / (1 - beta))
#    M-values are more Gaussian than bounded beta values, which is preferable
#    for MOFA2's Gaussian likelihood. Small offset avoids log(0).
#    Reference: Du P et al. (2010) BMC Bioinformatics 11:587.
# =============================================================================

beta_to_mvalue <- function(mat, offset = 1e-3) {
  mat <- pmax(pmin(mat, 1 - offset), offset)
  log2(mat / (1 - mat))
}

if (USE_MVALUES) {
  message("Converting beta values to M-values (logit transformation) ...")
  prom_f <- beta_to_mvalue(prom_f)
  body_f <- beta_to_mvalue(body_f)
  prom_m <- beta_to_mvalue(prom_m)
  body_m <- beta_to_mvalue(body_m)
}

# =============================================================================
# 6. Feature selection: top N_FEATURES most variable genes per view
#
#    Variance is computed on all matched samples (female + male combined)
#    so the same feature set is used across both groups.
#    This is consistent with MOFA2 best practice: select variable features
#    before model fitting to remove noise and speed up training.
#    Reference: MOFA2 vignette https://biofam.github.io/MOFA2/MOFA2_vignette.html
# =============================================================================

select_top_var <- function(mat_f, mat_m, n) {
  # Restrict to genes present in both sexes first
  common_genes <- intersect(rownames(mat_f), rownames(mat_m))
  if (length(common_genes) == 0)
    stop("No common genes between female and male matrices.")
  mat_f <- mat_f[common_genes, , drop = FALSE]
  mat_m <- mat_m[common_genes, , drop = FALSE]

  # Select top N per group separately, then take the union.
  # MOFA2 multi-group best practice: HVF selection should account for group
  # structure, not pool samples across groups. The union ensures both female-
  # and male-specific variable features are captured.
  # Reference: MOFA2 multi-group FAQ (biofam.github.io/MOFA2)
  n_per <- min(n, length(common_genes))
  top_f <- names(sort(apply(mat_f, 1, var, na.rm = TRUE), decreasing = TRUE))[1:n_per]
  top_m <- names(sort(apply(mat_m, 1, var, na.rm = TRUE), decreasing = TRUE))[1:n_per]
  top_genes <- union(top_f, top_m)

  list(female = mat_f[top_genes, ], male = mat_m[top_genes, ])
}

message(sprintf("Selecting top %d most variable genes per group per view (union) ...", N_FEATURES))

rna_sel  <- select_top_var(rna_f,  rna_m,  N_FEATURES)
prom_sel <- select_top_var(prom_f, prom_m, N_FEATURES)
body_sel <- select_top_var(body_f, body_m, N_FEATURES)

message(sprintf("  RNA selected (union):           %d genes", nrow(rna_sel$female)))
message(sprintf("  Meth_promoter selected (union): %d genes", nrow(prom_sel$female)))
message(sprintf("  Meth_genebody selected (union): %d genes", nrow(body_sel$female)))

# =============================================================================
# 7. Build MOFA2 input (multi-group format)
#
#    create_mofa() requires:
#      data   — named list of feature × sample matrices, one per VIEW,
#               with ALL groups' samples concatenated as columns.
#      groups — named character vector: names = sample IDs, values = group name.
#    MOFA+ decomposes shared vs group-specific latent variation.
#    Reference: Argelaguet et al. (2020) Genome Biol 21:111 — MOFA+ extension.
# =============================================================================

# Concatenate female + male column-wise for each view
mofa_data <- list(
  RNA           = cbind(rna_sel$female,  rna_sel$male),
  Meth_promoter = cbind(prom_sel$female, prom_sel$male),
  Meth_genebody = cbind(body_sel$female, body_sel$male)
)

# Group vector: one entry per sample column, named by sample ID
groups <- c(
  rep("Female", ncol(rna_sel$female)),
  rep("Male",   ncol(rna_sel$male))
)
names(groups) <- colnames(mofa_data$RNA)

message("\nMOFA2 input dimensions:")
for (vw in names(mofa_data))
  message(sprintf("  [%s]: %d features × %d samples (%d Female + %d Male)",
                  vw, nrow(mofa_data[[vw]]), ncol(mofa_data[[vw]]),
                  ncol(rna_sel$female), ncol(rna_sel$male)))

# =============================================================================
# 8. Create MOFA object
# =============================================================================

message("\nCreating MOFA2 object ...")
MOFAobj <- create_mofa(mofa_data, groups = groups)
print(MOFAobj)

# =============================================================================
# 9. Model options
#
#    num_factors:   15 initial factors; ARD priors prune inactive ones to 0.
#                   Start higher than expected; MOFA prunes automatically.
#    likelihoods:   gaussian for all views (RNA is log2; beta values treated
#                   as continuous Gaussian per Argelaguet 2018).
#    spikeslab_weights: TRUE — sparse weights via spike-and-slab prior,
#                   identifying which features drive each factor.
# =============================================================================

model_opts <- get_default_model_options(MOFAobj)
model_opts$num_factors        <- N_FACTORS
model_opts$spikeslab_weights  <- TRUE  # sparse weights (default TRUE)
model_opts$likelihoods        <- rep("gaussian", 3)
names(model_opts$likelihoods) <- views_names(MOFAobj)

# =============================================================================
# 10. Data options
#
#    scale_views:     TRUE — divides each view by its total variance before
#                    training, ensuring all views contribute equally to factors.
#                    Critical when views have different scales (RNA vs beta).
#    center_features: TRUE (default) — zero-centres each feature per group.
# =============================================================================

data_opts <- get_default_data_options(MOFAobj)
data_opts$scale_views <- TRUE   # normalise variance across views (RNA vs beta scale)

# =============================================================================
# 11. Training options
# =============================================================================

train_opts <- get_default_training_options(MOFAobj)
train_opts$seed    <- SEED
train_opts$maxiter <- 1000   # default; ELBO convergence usually stops earlier

# =============================================================================
# 12. Prepare and run MOFA2
#
#    use_basilisk = TRUE: MOFA2 sets up its own Python environment via basilisk
#    and installs mofapy2 automatically. If this fails, set use_basilisk = FALSE
#    and configure Python manually:
#      reticulate::use_condaenv("base")
#    mofapy2 must be installed: conda run -n base pip install mofapy2
# =============================================================================

MOFAobj <- prepare_mofa(
  object           = MOFAobj,
  data_options     = data_opts,
  model_options    = model_opts,
  training_options = train_opts
)

if (file.exists(MODEL_FILE)) {
  message("\nTrained model found — loading from: ", MODEL_FILE)
  message("Delete ", MODEL_FILE, " and re-run to force retraining.")
  MOFAobj_trained <- load_model(MODEL_FILE)
} else {
  message("\nTraining MOFA2 model (this may take several minutes) ...")
  message("If basilisk fails: reticulate::use_condaenv('base') then use_basilisk=FALSE")
  MOFAobj_trained <- tryCatch(
    run_mofa(MOFAobj, outfile = MODEL_FILE, use_basilisk = TRUE),
    error = function(e) {
      message("basilisk training failed: ", conditionMessage(e))
      message("Retrying with use_basilisk = FALSE (using system Python) ...")
      reticulate::use_condaenv("base", required = TRUE)
      run_mofa(MOFAobj, outfile = MODEL_FILE, use_basilisk = FALSE)
    }
  )
  message("Model trained. Saved to: ", MODEL_FILE)
}

# =============================================================================
# 13. Build sample metadata and attach to model
#
#    Metadata data frame must contain a "sample" column matching sample names
#    in the MOFA object, plus a "group" column for multi-group models.
# =============================================================================

build_metadata <- function(patient_ids, pheno_meth, group_label) {
  pm <- pheno_meth[patient_ids, , drop = FALSE]
  data.frame(
    sample   = patient_ids,
    group    = group_label,
    sex      = ifelse(tolower(trimws(pm[["Sex:ch1"]])) == "f", "Female", "Male"),
    drug     = normalize_drug(pm[["drug:ch1"]]),
    response = tolower(trimws(pm[["response:ch1"]])),
    age      = as.numeric(trimws(pm[["age:ch1"]])),
    stringsAsFactors = FALSE
  )
}

meta_f <- build_metadata(match_f$patient_ids, pheno_meth, "Female")
meta_m <- build_metadata(match_m$patient_ids, pheno_meth, "Male")
meta   <- rbind(meta_f, meta_m)

# MOFA2 requires "sample" and "group" columns in the metadata
rownames(meta) <- NULL
samples_metadata(MOFAobj_trained) <- meta

message(sprintf("Metadata attached: %d samples", nrow(meta)))
message("Response breakdown:"); print(table(meta$response))
message("Drug breakdown:");     print(table(meta$drug))

# =============================================================================
# 14. Save factor scores and top weights to CSV
# =============================================================================

# Factor scores (Z matrix)
factors_df <- do.call(rbind, lapply(names(get_factors(MOFAobj_trained)), function(grp) {
  z <- get_factors(MOFAobj_trained)[[grp]]
  df <- as.data.frame(z)
  df$sample <- rownames(z)
  df$group  <- grp
  df
}))
write.csv(factors_df, file.path(TABLE_DIR, "factor_scores.csv"), row.names = FALSE)
message("Saved: factor_scores.csv")

# Top weights per view × factor (factor 1)
for (vw in views_names(MOFAobj_trained)) {
  w <- get_weights(MOFAobj_trained, views = vw, factors = 1)[[1]]
  top <- w[order(abs(w[, 1]), decreasing = TRUE)[1:50], , drop = FALSE]
  df  <- data.frame(gene = rownames(top), weight_factor1 = top[, 1])
  safe_vw <- gsub("[^A-Za-z0-9_]", "_", vw)
  write.csv(df, file.path(TABLE_DIR, paste0("top_weights_", safe_vw, "_factor1.csv")),
            row.names = FALSE)
  message("Saved: top_weights_", safe_vw, "_factor1.csv")
}

# =============================================================================
# 15. Downstream plots
# =============================================================================

RESP_COLS <- c(good = "#2ECC71", moderate = "#F39C12", no = "#E74C3C")
DRUG_COLS <- c(ada  = "#9B59B6", etn  = "#3498DB")
SEX_COLS  <- c(Female = "#E91E8C", Male = "#1E90E9")

save_pdf <- function(filename, expr, width = 10, height = 7) {
  pdf(file.path(PLOT_DIR, filename), width = width, height = height)
  tryCatch(force(expr), error = function(e) message("Plot warning: ", conditionMessage(e)))
  dev.off()
  message("Saved: ", filename)
}

save_png <- function(filename, expr, width = 10, height = 7, res = 200) {
  png(file.path(PLOT_DIR, filename), width = width, height = height,
      units = "in", res = res)
  tryCatch(force(expr), error = function(e) message("Plot warning: ", conditionMessage(e)))
  dev.off()
  message("Saved: ", filename)
}

# ── 15.1 Data overview (missingness per view per sample) ─────────────────────
save_pdf("01_data_overview.pdf",
  print(plot_data_overview(MOFAobj_trained)),
  width = 12, height = 5
)

# ── 15.2 Variance explained per factor per view ───────────────────────────────
#
#    R^2 bars show what fraction of variance in each view (RNA, Meth_promoter,
#    Meth_genebody) is captured by each latent factor.
#    Factors with <1% R^2 across all views are pruned (inactive).
#    Reference: Argelaguet et al. 2018, Fig 2a.
save_pdf("02_variance_explained.pdf",
  print(plot_variance_explained(MOFAobj_trained, max_r2 = 15)),
  width = 12, height = 6
)

save_pdf("02b_variance_explained_total.pdf",
  print(plot_variance_explained(MOFAobj_trained, plot_total = TRUE)[[2]]),
  width = 8, height = 5
)

# ── 15.3 Factor correlation with clinical covariates ──────────────────────────
#
#    correlate_factors_with_covariates() requires numeric covariates.
#    Categorical variables (response, drug, sex) are encoded as integers
#    so Pearson correlation gives a meaningful association test.
#    Reference: Argelaguet et al. 2018, Supplementary Methods.

meta_num <- meta
meta_num$response_num <- c(no = 0, moderate = 1, good = 2)[meta_num$response]
meta_num$drug_num     <- c(ada = 0, etn = 1)[meta_num$drug]
meta_num$sex_num      <- c(Female = 0, Male = 1)[meta_num$sex]
samples_metadata(MOFAobj_trained) <- meta_num

save_pdf("03_factor_covariate_correlation.pdf",
  print(correlate_factors_with_covariates(
    MOFAobj_trained,
    covariates = c("response_num", "drug_num", "sex_num", "age"),
    plot = "log_pval"
  )),
  width = 10, height = 6
)

# ── 15.4 Factor scatter plots — built from get_factors() directly ─────────────
#
#    We build scatter plots from raw factor scores instead of using
#    plot_factors(), to avoid MOFA2's internal colour scale conflicts.

n_active <- ncol(get_factors(MOFAobj_trained)[[1]])
f1 <- 1
f2 <- min(2, n_active)

# Build a single data frame: factor scores + all metadata
scores_all <- do.call(rbind, lapply(names(get_factors(MOFAobj_trained)), function(grp) {
  z  <- get_factors(MOFAobj_trained)[[grp]]
  df <- as.data.frame(z)
  df$sample <- rownames(z)
  df$group  <- grp
  df
}))
scores_all <- merge(scores_all, meta_num, by = "sample")

f1_col <- paste0("Factor", f1)
f2_col <- paste0("Factor", f2)
scores_all$response <- factor(scores_all$response, levels = c("good", "moderate", "no"))

make_scatter <- function(data, colour_col, colour_vals, title, legend_title) {
  ggplot(data, aes_string(x = f1_col, y = f2_col, colour = colour_col)) +
    geom_point(size = 3, alpha = 0.85) +
    scale_colour_manual(values = colour_vals, name = legend_title) +
    labs(title    = title,
         subtitle = "Each point = one RA patient (PBMC); GSE138746 + GSE138747",
         x = paste("Factor", f1), y = paste("Factor", f2)) +
    theme_classic(base_size = 13)
}

save_png("04a_factors_by_response.png",
  print(make_scatter(scores_all, "response", RESP_COLS,
    paste0("MOFA2 Factors ", f1, " vs ", f2, " — treatment response"),
    "Response")),
  width = 8, height = 6
)

save_png("04b_factors_by_drug.png",
  print(make_scatter(scores_all, "drug", DRUG_COLS,
    paste0("MOFA2 Factors ", f1, " vs ", f2, " — drug type"),
    "Drug (ada=Adalimumab, etn=Etanercept)")),
  width = 8, height = 6
)

save_png("04c_factors_by_sex.png",
  print(make_scatter(scores_all, "sex", SEX_COLS,
    paste0("MOFA2 Factors ", f1, " vs ", f2, " — sex"),
    "Sex")),
  width = 8, height = 6
)

# ── 15.5 Top feature weights per view for factor 1 ────────────────────────────
#
#    Weights (loadings) indicate how strongly each gene contributes to a factor.
#    Large positive weight: high expression/methylation → high factor score.
#    Large negative weight: low expression/methylation → high factor score.
#    Reference: Argelaguet et al. 2018, Fig 2b–d.

for (vw in views_names(MOFAobj_trained)) {
  safe_vw <- gsub("[^A-Za-z0-9_]", "_", vw)
  save_png(paste0("05_top_weights_", safe_vw, "_f1.png"),
    print(
      plot_top_weights(MOFAobj_trained,
                       view      = vw,
                       factor    = 1,
                       nfeatures = 20,
                       scale     = TRUE) +
        labs(title   = paste0("Top weights — ", vw, " | Factor 1"),
             subtitle = "Genes with largest absolute weight (scaled to [-1, 1])") +
        theme_classic(base_size = 12)
    ),
    width = 8, height = 7
  )
}

# ── 15.6 Weight scatter (factor 1 vs factor 2) for RNA view ──────────────────
save_png("06_weight_scatter_RNA_f1_f2.png", {
  w1 <- get_weights(MOFAobj_trained, views = "RNA", factors = 1)[[1]][, 1]
  w2 <- get_weights(MOFAobj_trained, views = "RNA", factors = min(2, n_active))[[1]][, 1]
  df_w <- data.frame(gene = names(w1), f1 = w1, f2 = w2)
  df_w$label <- ifelse(rank(-abs(df_w$f1)) <= 15, df_w$gene, "")
  print(
    ggplot(df_w, aes(x = f1, y = f2, label = label)) +
      geom_point(alpha = 0.4, size = 1.2, colour = "grey50") +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70") +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
      ggrepel::geom_text_repel(size = 3, max.overlaps = 20, colour = "#E74C3C") +
      labs(title    = "RNA view — gene weights Factor 1 vs Factor 2",
           subtitle = "Labels: top 15 genes by |Factor 1 weight|; GSE138746",
           x = "Weight Factor 1", y = "Weight Factor 2") +
      theme_classic(base_size = 12)
  )
}, width = 8, height = 7)

# ── 15.7 Expression heatmap: top genes driving factor 1 ──────────────────────
save_pdf("07_heatmap_RNA_factor1.pdf",
  plot_data_heatmap(
    MOFAobj_trained,
    view         = "RNA",
    factor       = 1,
    features     = 25,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_rownames = TRUE,
    show_colnames = FALSE,
    scale        = "row",
    annotation_samples = "response"
  ),
  width = 12, height = 8
)

# ── 15.8 Methylation promoter heatmap: top genes driving factor 1 ────────────
save_pdf("08_heatmap_Meth_promoter_factor1.pdf",
  plot_data_heatmap(
    MOFAobj_trained,
    view         = "Meth_promoter",
    factor       = 1,
    features     = 25,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    show_rownames = TRUE,
    show_colnames = FALSE,
    scale        = "row",
    annotation_samples = "response"
  ),
  width = 12, height = 8
)

# ── 15.9 Factor 1 scores per group (violin / boxplot) ────────────────────────
save_png("09_factor1_by_response_violin.png", {
  f_scores <- do.call(rbind, lapply(names(get_factors(MOFAobj_trained)), function(grp) {
    z <- get_factors(MOFAobj_trained)[[grp]]
    data.frame(sample = rownames(z), Factor1 = z[, 1], group = grp)
  }))
  f_scores <- merge(f_scores, meta[, c("sample", "response", "drug")], by = "sample")
  f_scores$response <- factor(f_scores$response, levels = c("good", "moderate", "no"))

  print(
    ggplot(f_scores, aes(x = response, y = Factor1, fill = response)) +
      geom_violin(alpha = 0.6, trim = FALSE) +
      geom_boxplot(width = 0.15, outlier.size = 1.5, fill = "white") +
      geom_jitter(width = 0.08, size = 1.2, alpha = 0.7) +
      facet_wrap(~ group) +
      scale_fill_manual(values = RESP_COLS) +
      labs(title    = "MOFA2 Factor 1 scores stratified by treatment response",
           subtitle = paste0("Female (n=", sum(meta$group=="Female"), ") vs Male (n=",
                             sum(meta$group=="Male"), ") RA patients — PBMC, GSE138746+GSE138747"),
           x = "Response", y = "Factor 1 score") +
      theme_classic(base_size = 13) +
      theme(legend.position = "none")
  )
}, width = 10, height = 6)

save_png("09b_factor1_by_drug_violin.png", {
  f_scores <- do.call(rbind, lapply(names(get_factors(MOFAobj_trained)), function(grp) {
    z <- get_factors(MOFAobj_trained)[[grp]]
    data.frame(sample = rownames(z), Factor1 = z[, 1], group = grp)
  }))
  f_scores <- merge(f_scores, meta[, c("sample", "drug")], by = "sample")

  print(
    ggplot(f_scores, aes(x = drug, y = Factor1, fill = drug)) +
      geom_violin(alpha = 0.6, trim = FALSE) +
      geom_boxplot(width = 0.15, outlier.size = 1.5, fill = "white") +
      geom_jitter(width = 0.08, size = 1.2, alpha = 0.7) +
      facet_wrap(~ group) +
      scale_fill_manual(values = DRUG_COLS) +
      labs(title    = "MOFA2 Factor 1 scores stratified by drug (Adalimumab vs Etanercept)",
           subtitle = "RA patients — PBMC",
           x = "Drug", y = "Factor 1 score") +
      theme_classic(base_size = 13) +
      theme(legend.position = "none")
  )
}, width = 10, height = 6)

# =============================================================================
# 16. Print session summary
# =============================================================================

message("\n=== MOFA2 integration complete ===")
message("Active factors: ", n_active)
message("Plots saved to: ", PLOT_DIR)
message("Tables saved to: ", TABLE_DIR)
message("Model saved to: ", MODEL_FILE)
message("\nTo reload the model in a new session:")
message("  MOFAobj <- load_model('", MODEL_FILE, "')")
message("  samples_metadata(MOFAobj) <- meta  # re-attach metadata")

sessionInfo()
