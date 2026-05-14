# =============================================================================
# TRANSCRIPTOMICS(GSE746).R
# Download and process gene expression data from GEO (GSE138746).
# Dataset: RA patients only (no controls) — male and female samples.
# Paired with methylomics dataset GSE138747 (same patients).
# Handles both microarray (log2-normalised) and RNA-seq (count) data.
# Outputs:
#   outputs/transcriptomics/female/expr_female.rds
#   outputs/transcriptomics/male/expr_male.rds
#   outputs/transcriptomics/pheno_expr.rds
# =============================================================================

GEO_EXPR_ID <- "GSE138746"
# Cell type to analyse. GSE138746 has three: "PBMC", "CD14", "CD4"
# The supplementary files are named: Counts_Normalization_PBMC / cd14 / cd4
CELL_TYPE   <- "PBMC"
BASE_DIR    <- getwd()

source(file.path(BASE_DIR, "data_preprocessing.R"))
install_required_packages()
load_required_packages()
setup_output_directories(BASE_DIR)

# =============================================================================
# 1. Download from GEO
# =============================================================================

message("\n--- Downloading ", GEO_EXPR_ID, " from GEO ---")

geo_dir <- file.path(BASE_DIR, "raw_data", "transcriptomics")
dir.create(geo_dir, recursive = TRUE, showWarnings = FALSE)

gse_list <- GEOquery::getGEO(
  GEO_EXPR_ID,
  destdir   = geo_dir,
  GSEMatrix = TRUE,
  AnnotGPL  = TRUE    # fetch platform annotation for gene symbol mapping
)

eset <- gse_list[[1]]

# =============================================================================
# 2. Extract expression matrix and phenotype data
#    For RNA-seq GEO datasets the series matrix contains metadata only;
#    expression values are stored as supplementary files.
#    We detect the empty matrix and fall back automatically.
# =============================================================================

message("Extracting phenotype data ...")
pheno <- Biobase::pData(eset)

# --- Diagnostic: show all phenotype column names and first sample row ----------
message("\nAll phenotype columns available:")
print(colnames(pheno))
message("\nFirst sample metadata (truncated to 200 chars per field):")
first_row <- as.data.frame(t(pheno[1, , drop = FALSE]))
first_row$value <- substr(as.character(first_row[, 1]), 1, 200)
print(first_row[, "value", drop = FALSE])
message("")
# ------------------------------------------------------------------------------

expr_raw <- Biobase::exprs(eset)
message(sprintf("Series matrix features: %d (rows) × %d (samples)", nrow(expr_raw), ncol(expr_raw)))

if (nrow(expr_raw) == 0) {
  # ── Supplementary file fallback ──────────────────────────────────────────
  # GSE138746 has three cell-type supplementary files; pick the one matching CELL_TYPE
  message("No expression data in series matrix — downloading supplementary files ...")
  supp_dir <- file.path(geo_dir, GEO_EXPR_ID)
  dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

  supp_df <- tryCatch(
    GEOquery::getGEOSuppFiles(GEO_EXPR_ID, makeDirectory = FALSE, baseDir = supp_dir),
    error = function(e) { message("getGEOSuppFiles error: ", e$message); NULL }
  )

  if (!is.null(supp_df)) {
    message("Supplementary files available:")
    print(rownames(supp_df))
  }

  # Map CELL_TYPE to the filename keyword used by this dataset
  ct_key <- switch(toupper(CELL_TYPE),
    "PBMC" = "PBMC",
    "CD14" = "cd14",
    "CD4"  = "cd4",
    CELL_TYPE
  )

  supp_files <- list.files(supp_dir, recursive = TRUE, full.names = TRUE)
  # Prefer the file matching CELL_TYPE; exclude raw reads
  target_files <- supp_files[grepl(ct_key, basename(supp_files), ignore.case = TRUE) &
                               !grepl("raw", basename(supp_files), ignore.case = TRUE)]

  if (length(target_files) == 0) {
    message("No file matching '", ct_key, "' — falling back to first normalised file.")
    target_files <- supp_files[grepl("Normaliz|counts|tpm|fpkm", basename(supp_files),
                                      ignore.case = TRUE)]
  }

  expr_raw <- NULL
  for (f in target_files) {
    message("Loading: ", basename(f))
    mat <- tryCatch({
      sep <- if (grepl("\\.csv(\\.gz)?$", f, ignore.case = TRUE)) "," else "\t"
      df  <- read.table(gzfile(f), header = TRUE, sep = sep,
                        row.names = 1, check.names = FALSE, comment.char = "")
      num_cols <- sapply(df, is.numeric)
      if (sum(num_cols) < 2) stop("fewer than 2 numeric columns")
      as.matrix(df[, num_cols, drop = FALSE])
    }, error = function(e) { message("  Error: ", e$message); NULL })

    if (!is.null(mat) && nrow(mat) > 100) {
      message(sprintf("  Loaded: %d genes × %d columns", nrow(mat), ncol(mat)))
      expr_raw <- mat
      break
    }
  }

  if (is.null(expr_raw))
    stop("Could not load expression data. Files tried: ",
         paste(basename(target_files), collapse = ", "))
}

expr_raw <- matrix(as.numeric(expr_raw), nrow = nrow(expr_raw), ncol = ncol(expr_raw),
                   dimnames = dimnames(expr_raw))
message(sprintf("Expression matrix: %d genes × %d columns", nrow(expr_raw), ncol(expr_raw)))

# ── Filter phenotype to the selected cell type ────────────────────────────
ct_pheno <- pheno[tolower(trimws(as.character(pheno[["cell type:ch1"]]))) ==
                   tolower(CELL_TYPE), , drop = FALSE]
message(sprintf("Phenotype rows for cell type '%s': %d", CELL_TYPE, nrow(ct_pheno)))

# ── Match expression columns to phenotype rows by sample title ────────────
# Supplementary file columns are named after GEO sample titles (e.g. PBMC_E_n_01)
title_idx <- match(colnames(expr_raw), ct_pheno$title)
n_matched <- sum(!is.na(title_idx))
message(sprintf("Matched %d / %d expression columns to phenotype by title.", n_matched, ncol(expr_raw)))

if (n_matched >= ncol(expr_raw) * 0.7) {
  keep       <- !is.na(title_idx)
  expr_raw   <- expr_raw[, keep, drop = FALSE]
  pheno      <- ct_pheno[title_idx[keep], , drop = FALSE]
  colnames(expr_raw) <- rownames(pheno)   # rename cols to GSM IDs
  message("Columns renamed to GEO accession IDs.")
} else if (ncol(expr_raw) == nrow(ct_pheno)) {
  message("Matching by position (same count).")
  pheno      <- ct_pheno
  colnames(expr_raw) <- rownames(pheno)
} else {
  message("WARNING: could not reliably match expression columns to phenotype; using as-is.")
  pheno      <- ct_pheno
}

# =============================================================================
# 3. Normalise
# =============================================================================

expr_range <- range(expr_raw, na.rm = TRUE)
message(sprintf("Value range: [%.2f, %.2f]", expr_range[1], expr_range[2]))

if (expr_range[2] > 50) {
  message("Large values — applying log2(x + 1) transformation.")
  expr_norm <- log2(expr_raw + 1)
} else {
  message("Values appear already log-scaled — using as-is.")
  expr_norm <- expr_raw
}

# Quantile-normalise across samples
if (requireNamespace("preprocessCore", quietly = TRUE)) {
  message("Applying quantile normalisation ...")
  dn          <- dimnames(expr_norm)
  expr_norm   <- preprocessCore::normalize.quantiles(expr_norm)
  dimnames(expr_norm) <- dn
}

# =============================================================================
# 4. Gene symbol mapping
#    Row names of supplementary RNA-seq files are usually already gene symbols
#    or Ensembl IDs. We handle both cases.
# =============================================================================

message("Mapping row names to gene symbols ...")

row_ids <- rownames(expr_norm)

# Case 1: already look like HGNC symbols (short, no version suffix, not numeric)
looks_like_symbol <- !grepl("^ENS|^\\d", row_ids) & nchar(row_ids) < 30
symbol_frac <- mean(looks_like_symbol)
message(sprintf("  %.1f%% of row IDs look like gene symbols already.", symbol_frac * 100))

if (symbol_frac > 0.5) {
  gene_symbols <- row_ids
  gene_symbols[!looks_like_symbol] <- NA_character_
  message("  Using row IDs as gene symbols directly.")
} else if (any(grepl("^ENSG", row_ids))) {
  # Ensembl → HGNC symbol
  message("  Ensembl IDs detected — mapping via org.Hs.eg.db ...")
  clean_ids <- sub("\\..*$", "", row_ids)   # strip version suffix
  gene_symbols <- tryCatch(
    as.character(AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = clean_ids, column = "SYMBOL",
      keytype = "ENSEMBL", multiVals = "first"
    )),
    error = function(e) { message("  Ensembl mapping failed: ", e$message); row_ids }
  )
} else {
  message("  Row IDs not recognised — using as-is.")
  gene_symbols <- row_ids
}

valid       <- !is.na(gene_symbols) & gene_symbols != "" & gene_symbols != "NA"
expr_sym    <- expr_norm[valid, , drop = FALSE]
gene_labels <- gene_symbols[valid]

message(sprintf("  %d / %d features have a valid gene symbol.", sum(valid), length(valid)))

# Collapse to gene-level means
message("Collapsing to gene-level means ...")
unique_genes <- unique(gene_labels)
expr_gene <- matrix(NA_real_, nrow = length(unique_genes), ncol = ncol(expr_sym),
                    dimnames = list(unique_genes, colnames(expr_sym)))
for (g in unique_genes) {
  rows <- which(gene_labels == g)
  expr_gene[g, ] <- if (length(rows) == 1) expr_sym[rows, ] else colMeans(expr_sym[rows, ], na.rm = TRUE)
}

message(sprintf("Gene-level matrix: %d genes × %d samples", nrow(expr_gene), ncol(expr_gene)))

# =============================================================================
# 5. Filter low-expression genes
# =============================================================================

median_expr   <- apply(expr_gene, 1, median, na.rm = TRUE)
expr_filtered <- expr_gene[median_expr > quantile(median_expr, 0.1, na.rm = TRUE), ]
message(sprintf("After low-expression filter: %d genes retained.", nrow(expr_filtered)))

# =============================================================================
# 6. Determine sample sex — wide-net search across ALL phenotype columns
# =============================================================================

message("Parsing sex from GEO metadata ...")

# This dataset stores sex in the 'Sex:ch1' column as "f" / "m"
# Also present in characteristics_ch1.2 as "Sex: f" / "Sex: m"

sex_from_meta <- rep(NA_character_, nrow(pheno))

# Priority 1: direct 'Sex:ch1' column (confirmed values: "f", "m")
if ("Sex:ch1" %in% colnames(pheno)) {
  vals <- tolower(trimws(as.character(pheno[["Sex:ch1"]])))
  sex_from_meta <- dplyr::case_when(
    vals == "f" | vals == "female" ~ "Female",
    vals == "m" | vals == "male"   ~ "Male",
    TRUE                           ~ NA_character_
  )
  message("Sex parsed from 'Sex:ch1' column.")
}

# Priority 2: any characteristics column containing "Sex: f" or "Sex: m"
if (all(is.na(sex_from_meta))) {
  char_cols <- grep("characteristics_ch1", colnames(pheno), ignore.case = TRUE, value = TRUE)
  for (col in char_cols) {
    vals <- tolower(as.character(pheno[[col]]))
    if (any(grepl("^sex:", vals))) {
      sex_from_meta <- dplyr::case_when(
        grepl("sex:.*\\bf\\b|sex:.*female", vals) ~ "Female",
        grepl("sex:.*\\bm\\b|sex:.*male",   vals) ~ "Male",
        TRUE                                      ~ NA_character_
      )
      message("Sex parsed from column '", col, "'.")
      break
    }
  }
}

pheno$reported_sex <- sex_from_meta
message("Sex distribution:")
print(table(pheno$reported_sex, useNA = "ifany"))

# =============================================================================
# 6b. Extract patient IDs for cross-dataset matching with GSE138747
# =============================================================================

extract_patient_id <- function(pheno_df) {
  # GSE138746 has 'studysubjectid:ch1' — use that first as it's a clean patient ID
  if ("studysubjectid:ch1" %in% colnames(pheno_df)) {
    ids <- trimws(as.character(pheno_df[["studysubjectid:ch1"]]))
    if (!all(is.na(ids))) return(ids)
  }
  # Generic fallback: scan characteristics columns
  char_cols <- grep("characteristics_ch1", colnames(pheno_df), ignore.case = TRUE, value = TRUE)
  for (col in char_cols) {
    vals <- as.character(pheno_df[[col]])
    if (any(grepl("patient|subject|individual|donor|sample.id", vals, ignore.case = TRUE))) {
      ids <- stringr::str_trim(stringr::str_extract(vals, "(?<=:\\s{0,5})[^;]+"))
      if (!all(is.na(ids))) return(ids)
    }
  }
  if ("title" %in% colnames(pheno_df))
    return(as.character(pheno_df$title))
  rownames(pheno_df)
}

pheno$patient_id <- extract_patient_id(pheno)
message(sprintf("Patient IDs extracted (%d unique out of %d samples).",
                length(unique(pheno$patient_id)), nrow(pheno)))

# =============================================================================
# 7. Split by sex and save
# =============================================================================

message("Splitting expression data by sex ...")

for (sex in c("Female", "Male")) {
  sex_samples <- which(pheno$reported_sex == sex)
  if (length(sex_samples) == 0) {
    warning("No ", sex, " samples found in expression data — skipping.")
    next
  }

  expr_sex <- expr_filtered[, sex_samples]
  message(sprintf("  %s: %d samples", sex, length(sex_samples)))

  out_dir <- file.path(BASE_DIR, "outputs", "transcriptomics", tolower(sex))
  saveRDS(expr_sex, file.path(out_dir, paste0("expr_", tolower(sex), ".rds")))
}

saveRDS(pheno, file.path(BASE_DIR, "outputs", "transcriptomics", "pheno_expr.rds"))
message("Phenotype table saved.")

# =============================================================================
# 8. Source sex-specific transcriptomics scripts
# =============================================================================

message("\n--- Sourcing sex-specific transcriptomics scripts ---")

source(file.path(
  BASE_DIR,
  "data_processing_transcriptomics(GSE746)",
  "Female_transcriptomics(GSE746)",
  "female_transcriptomics(GSE746).R"
))

source(file.path(
  BASE_DIR,
  "data_processing_transcriptomics(GSE746)",
  "Male_transcriptomics(GSE746)",
  "male_transcriptomics(GSE746).R"
))

message("\n=== Transcriptomics processing complete ===")