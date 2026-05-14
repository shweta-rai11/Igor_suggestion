# =============================================================================
# METHYLOMICS(GSE747).R
# Download and process Illumina methylation array data from GEO (GSE138747).
# Dataset: RA patients only (no controls) — male and female samples.
# Paired with transcriptomics dataset GSE138746 (same patients).
# Outputs:
#   outputs/methylation/female/promoter_beta_female.rds
#   outputs/methylation/female/genebody_beta_female.rds
#   outputs/methylation/male/promoter_beta_male.rds
#   outputs/methylation/male/genebody_beta_male.rds
# =============================================================================

GEO_METHYL_ID <- "GSE138747"
GPL_ID        <- "GPL21145"   # EPIC array platform (change to GPL20301 for 450K)
BASE_DIR      <- getwd()

source(file.path(BASE_DIR, "data_preprocessing.R"))

install_required_packages()
load_required_packages()
setup_output_directories(BASE_DIR)

# =============================================================================
# 1. Download from GEO — targets GPL21145 (EPIC array) specifically
#    Uses direct FTP download with retry so a single file failure does not
#    abort the whole run.
# =============================================================================

message("\n--- Downloading ", GEO_METHYL_ID, " (", GPL_ID, ") from GEO ---")

geo_dir <- file.path(BASE_DIR, "raw_data", "methylomics")
dir.create(geo_dir, recursive = TRUE, showWarnings = FALSE)

local_file <- file.path(geo_dir,
                         paste0(GEO_METHYL_ID, "-", GPL_ID, "_series_matrix.txt.gz"))

if (file.exists(local_file) && file.size(local_file) > 1e6) {
  message("Cached file found — skipping download: ", local_file)
} else {
  # Build the standard NCBI GEO FTP URL for the series matrix
  series_num  <- as.numeric(sub("GSE", "", GEO_METHYL_ID))
  nnn_prefix  <- paste0("GSE", floor(series_num / 1000), "nnn")
  matrix_url  <- sprintf(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/%s-%s_series_matrix.txt.gz",
    nnn_prefix, GEO_METHYL_ID, GEO_METHYL_ID, GPL_ID
  )
  message("URL: ", matrix_url)

  downloaded <- FALSE
  for (attempt in seq_len(3)) {
    message(sprintf("Download attempt %d / 3 ...", attempt))
    result <- tryCatch({
      options(timeout = 600)   # 10-minute timeout per attempt
      download.file(matrix_url, destfile = local_file, mode = "wb", quiet = FALSE)
      TRUE
    }, error = function(e) {
      message("  Attempt ", attempt, " failed: ", conditionMessage(e))
      FALSE
    })
    if (result) { downloaded <- TRUE; break }
    if (attempt < 3) Sys.sleep(10)
  }

  if (!downloaded)
    stop("All 3 download attempts failed for ", matrix_url,
         "\nCheck your internet connection or download the file manually to:\n  ", local_file)
}

message("Parsing series matrix ...")
eset <- GEOquery::getGEO(filename = local_file)

# =============================================================================
# 2. Extract beta values and phenotype data
# =============================================================================

message("Extracting beta matrix and phenotype data ...")

beta_raw <- Biobase::exprs(eset)        # probes × samples
pheno    <- Biobase::pData(eset)        # sample metadata

# Ensure beta values are numeric and in [0, 1]
beta_raw <- matrix(
  as.numeric(beta_raw),
  nrow = nrow(beta_raw),
  ncol = ncol(beta_raw),
  dimnames = dimnames(beta_raw)
)

# Some GEO series store M-values (log2 ratio) instead of beta values.
# Detect by range: beta ∈ [0,1], M-values typically in [-10, 10].
if (any(beta_raw < -0.1, na.rm = TRUE) || any(beta_raw > 1.1, na.rm = TRUE)) {
  message("Values outside [0,1] detected — converting M-values to beta values.")
  beta_raw <- 2^beta_raw / (2^beta_raw + 1)
}

message(sprintf("Beta matrix: %d probes × %d samples", nrow(beta_raw), ncol(beta_raw)))

# =============================================================================
# 3. Quality control
# =============================================================================

message("Running basic QC ...")

# Remove probes with >20% missing beta values across samples
missing_frac <- rowMeans(is.na(beta_raw))
beta_qc <- beta_raw[missing_frac <= 0.2, ]
message(sprintf("  Removed %d probes with >20%% missing values.",
                nrow(beta_raw) - nrow(beta_qc)))

# Remove samples with >10% missing probes
sample_missing <- colMeans(is.na(beta_qc))
keep_samples   <- sample_missing <= 0.1
beta_qc  <- beta_qc[, keep_samples]
pheno    <- pheno[keep_samples, ]
message(sprintf("  Removed %d samples with >10%% missing probes.",
                sum(!keep_samples)))

# =============================================================================
# 4. Detect array type and load annotation
# =============================================================================

array_type <- detect_array_type(beta_qc)
message("Array type detected: ", array_type)

anno_df <- get_array_annotation(array_type)

# Keep only probes in annotation
shared_probes <- intersect(rownames(beta_qc), rownames(anno_df))
beta_qc  <- beta_qc[shared_probes, ]
anno_sub <- anno_df[shared_probes, ]
message(sprintf("  %d probes retained after annotation filtering.", length(shared_probes)))

# =============================================================================
# 5. Remove sex-chromosome probes (analysed separately), SNP probes,
#    and cross-reactive probes
# =============================================================================

autosomal_mask <- !(anno_sub$chr %in% c("chrX", "chrY"))
snp_mask       <- is.na(anno_sub$Probe_rs)          # no known SNP at probe site
beta_auto <- beta_qc[autosomal_mask & snp_mask, ]
message(sprintf("  %d autosomal non-SNP probes retained for expression correlation.",
                nrow(beta_auto)))

# Sex-chromosome probes kept separately for sex identification
beta_sex <- beta_qc[!autosomal_mask, ]

# =============================================================================
# 6. Determine sample sex
#    Primary:  reported sex from GEO metadata (characteristics_ch1 fields)
#    Fallback: k-means on X/Y probe medians if metadata sex is unavailable
# =============================================================================

message("Determining sample sex ...")

# GEOquery stores characteristics as columns named "characteristics_ch1",
# "characteristics_ch1.1", etc., with values like "Sex: Male" or "gender: female"
char_cols <- grep("characteristics_ch1", colnames(pheno), ignore.case = TRUE, value = TRUE)
sex_from_meta <- NA_character_

for (col in char_cols) {
  vals <- tolower(as.character(pheno[[col]]))
  if (any(grepl("sex|gender", vals))) {
    sex_from_meta <- dplyr::case_when(
      grepl("female", vals) ~ "Female",
      grepl("male",   vals) ~ "Male",
      TRUE                  ~ NA_character_
    )
    break
  }
}

# Also search for a direct sex/gender column
if (all(is.na(sex_from_meta))) {
  direct_cols <- grep("^sex$|^gender$", colnames(pheno), ignore.case = TRUE, value = TRUE)
  if (length(direct_cols) > 0) {
    vals <- tolower(as.character(pheno[[direct_cols[1]]]))
    sex_from_meta <- dplyr::case_when(
      grepl("female|^f$", vals) ~ "Female",
      grepl("male|^m$",   vals) ~ "Male",
      TRUE                      ~ NA_character_
    )
  }
}

if (!all(is.na(sex_from_meta))) {
  pheno$reported_sex <- sex_from_meta
  message("Sex from GEO metadata:")
  print(table(pheno$reported_sex, useNA = "ifany"))
} else {
  message("No sex found in metadata — falling back to X/Y probe k-means prediction.")
  sex_pred <- identify_sex_from_beta(beta_sex, anno_sub[!autosomal_mask, ])
  pheno$reported_sex <- sex_pred$predicted_sex[match(colnames(beta_auto), sex_pred$sample)]
  message("Predicted sex distribution:")
  print(table(pheno$reported_sex, useNA = "ifany"))
}

# Cross-validate: predicted vs reported (when both available)
sex_pred_fallback <- identify_sex_from_beta(beta_sex, anno_sub[!autosomal_mask, ])
pheno$predicted_sex <- sex_pred_fallback$predicted_sex[match(colnames(beta_auto),
                                                             sex_pred_fallback$sample)]
mismatch <- sum(pheno$reported_sex != pheno$predicted_sex, na.rm = TRUE)
if (mismatch > 0)
  warning(mismatch, " sample(s) where reported sex differs from X/Y prediction — please review.")

# =============================================================================
# 6b. Extract patient IDs for cross-dataset matching with GSE138746
#     GEO typically stores patient/subject IDs in characteristics or title fields.
# =============================================================================

extract_patient_id <- function(pheno_df) {
  # Try characteristics columns for "patient id", "subject", "individual", "donor"
  char_cols <- grep("characteristics_ch1", colnames(pheno_df), ignore.case = TRUE, value = TRUE)
  for (col in char_cols) {
    vals <- as.character(pheno_df[[col]])
    if (any(grepl("patient|subject|individual|donor|sample.id", vals, ignore.case = TRUE))) {
      ids <- stringr::str_extract(vals, "(?<=:\\s{0,5})[^;]+")
      ids <- stringr::str_trim(ids)
      if (!all(is.na(ids))) return(ids)
    }
  }
  # Fall back to the GEO sample title, which often contains the subject ID
  if ("title" %in% colnames(pheno_df))
    return(as.character(pheno_df$title))
  rownames(pheno_df)
}

pheno$patient_id <- extract_patient_id(pheno)
message(sprintf("Patient IDs extracted (%d unique out of %d samples).",
                length(unique(pheno$patient_id)), nrow(pheno)))

# =============================================================================
# 7. Build probe → gene maps for promoter and gene body
# =============================================================================

message("Building probe-to-gene maps ...")

anno_auto <- anno_sub[autosomal_mask & snp_mask, ]
map_promoter  <- build_probe_gene_map(anno_auto, region_type = "promoter")
map_gene_body <- build_probe_gene_map(anno_auto, region_type = "gene_body")

message(sprintf("  Promoter map:  %d probe-gene pairs, %d unique genes",
                nrow(map_promoter),  length(unique(map_promoter$gene))))
message(sprintf("  Gene body map: %d probe-gene pairs, %d unique genes",
                nrow(map_gene_body), length(unique(map_gene_body$gene))))

# =============================================================================
# 8. Split by sex and aggregate to gene level
# =============================================================================

message("Splitting by sex and aggregating probes to gene-level means ...")

for (sex in c("Female", "Male")) {
  sex_samples <- pheno$reported_sex == sex
  if (sum(sex_samples, na.rm = TRUE) == 0) {
    warning("No ", sex, " samples found — skipping.")
    next
  }

  beta_sex_subset <- beta_auto[, sex_samples]
  message(sprintf("  %s: %d samples", sex, sum(sex_samples)))

  promoter_gene_matrix  <- aggregate_to_gene(beta_sex_subset, map_promoter)
  gene_body_gene_matrix <- aggregate_to_gene(beta_sex_subset, map_gene_body)

  sex_dir <- file.path(BASE_DIR, "outputs", "methylation", tolower(sex))

  saveRDS(promoter_gene_matrix,
          file.path(sex_dir, paste0("promoter_beta_", tolower(sex), ".rds")))
  saveRDS(gene_body_gene_matrix,
          file.path(sex_dir, paste0("genebody_beta_", tolower(sex), ".rds")))

  message(sprintf("    Saved: promoter (%d genes), gene body (%d genes)",
                  nrow(promoter_gene_matrix), nrow(gene_body_gene_matrix)))
}

# =============================================================================
# 9. Save phenotype table and run sex-specific scripts
# =============================================================================

saveRDS(pheno, file.path(BASE_DIR, "outputs", "methylation", "pheno_methyl.rds"))
message("Phenotype table saved.")

message("\n--- Sourcing sex-specific methylomics scripts ---")

female_script <- file.path(
  BASE_DIR,
  "data_processing_methylomics(GSE747)",
  "female_methylomics(GSE747)",
  "female_methylomics(GSE747).R"
)
male_script <- file.path(
  BASE_DIR,
  "data_processing_methylomics(GSE747)",
  "male_methylomics(GSE747)",
  "male_methylomics(GSE747).R"
)

source(female_script)
source(male_script)

message("\n=== Methylomics processing complete ===")