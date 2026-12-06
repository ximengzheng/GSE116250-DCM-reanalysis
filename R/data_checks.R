# Helper functions for downloading and checking GEO RNA-seq data.
# Used by notebooks/01_download_and_verify.ipynb, so that both datasets
# (GSE116250 and GSE141910) go through exactly the same checks.
# Requires R/setup.R to be sourced first (for DIR_RAW).

NCBI_BASE <- "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"

# Is this a real NCBI data file? A gzip file starts with the bytes 1f 8b.
# (NCBI sometimes returns an HTML "browser check" page instead of the file.)
is_gzip <- function(path) {
  file.exists(path) && identical(readBin(path, "raw", 2), as.raw(c(0x1f, 0x8b)))
}

# Return the usable local copy of a file: the .gz file, or an already
# decompressed .tsv (Safari may unzip downloads automatically); NA if none.
local_copy <- function(dest) {
  if (is_gzip(dest)) return(dest)
  tsv <- sub("\\.gz$", "", dest)
  if (file.exists(tsv) && startsWith(readLines(tsv, n = 1), "GeneID")) return(tsv)
  NA_character_
}

# Get a file: use a local copy if present, otherwise try to download it.
# If the download is blocked, remove the bad file and explain how to download
# it by hand in a web browser.
fetch_file <- function(url, dest) {
  found <- local_copy(dest)
  if (!is.na(found)) return(found)
  if (file.exists(dest)) file.remove(dest)  # remove an earlier failed download
  try(download.file(url, dest, mode = "wb", quiet = TRUE), silent = TRUE)
  if (is_gzip(dest)) return(dest)
  if (file.exists(dest)) file.remove(dest)
  message("Automatic download of ", basename(dest), " was blocked by NCBI ",
          "(it returned a browser-check page instead of the file).\n",
          "Download it by hand: open this link in a web browser,\n  ", url,
          "\nthen upload the file into:\n  ", dirname(dest))
  NA_character_
}

# NCBI human gene annotation (GeneID -> gene symbol), shared by all series.
# Required for everything else, so stop here if it is missing.
download_annotation <- function() {
  dest <- file.path(DIR_RAW, "Human.GRCh38.p13.annot.tsv.gz")
  path <- fetch_file(paste0(NCBI_BASE, "&file=", basename(dest)), dest)
  if (is.na(path)) stop("Gene annotation file missing: see the message above, then rerun.")
  path
}

# NCBI-generated raw count matrix for one GEO series; NA if not available.
download_counts <- function(gse) {
  dest <- file.path(DIR_RAW, paste0(gse, "_raw_counts_GRCh38.p13_NCBI.tsv.gz"))
  fetch_file(paste0(NCBI_BASE, "&acc=", gse, "&file=", basename(dest)), dest)
}

# Read a count matrix (genes x samples) and report basic integrity checks.
# Raw counts must be whole numbers >= 0 with one row per gene.
# Checks run column by column and the table is converted to an integer matrix,
# so the data are never copied as a whole (CoCalc has limited memory).
read_counts <- function(path) {
  dt <- data.table::fread(path)
  gene_ids <- as.character(dt[[1]])  # first column = NCBI GeneID
  dt[, (1) := NULL]
  n_na   <- sum(vapply(dt, function(x) sum(is.na(x)), numeric(1)))
  n_neg  <- sum(vapply(dt, function(x) sum(x < 0, na.rm = TRUE), numeric(1)))
  n_frac <- sum(vapply(dt, function(x) sum(x != round(x), na.rm = TRUE), numeric(1)))
  m <- as.matrix(dt)
  rm(dt); invisible(gc())
  if (n_frac == 0) storage.mode(m) <- "integer"  # half the memory of doubles
  rownames(m) <- gene_ids
  cat("Genes x samples:", nrow(m), "x", ncol(m), "\n")
  cat("Missing:", n_na, "| Negative:", n_neg, "| Non-integer:", n_frac,
      "| Duplicated GeneIDs:", sum(duplicated(gene_ids)), "\n")
  cat("Memory used by this matrix:", format(object.size(m), units = "MB"), "\n")
  m
}

# Sample metadata from GEO. A series can span several platforms (GPLs);
# if so, the tables are stacked on their shared columns.
get_metadata <- function(gse) {
  sets <- GEOquery::getGEO(gse, GSEMatrix = TRUE, destdir = DIR_RAW)
  phenos <- lapply(sets, Biobase::pData)
  common <- Reduce(intersect, lapply(phenos, colnames))
  pheno <- do.call(rbind, lapply(phenos, function(p) p[, common, drop = FALSE]))
  rownames(pheno) <- pheno$geo_accession
  cat("Samples in GEO metadata:", nrow(pheno), "| platforms:", length(sets), "\n")
  pheno
}

# Print every sample characteristic, to see how group, age and sex are recorded.
show_characteristics <- function(pheno) {
  cat("Example titles:\n"); print(head(pheno$title, 5))
  cat("\nsource_name_ch1:\n"); print(table(pheno$source_name_ch1, useNA = "ifany"))
  ch_cols <- grep(":ch1$", colnames(pheno), value = TRUE)
  for (col in ch_cols) {
    vals <- pheno[[col]]
    n <- length(unique(vals))
    cat("\n---", col, "(", n, "unique values ) ---\n")
    if (n <= 10) print(table(vals, useNA = "ifany")) else print(head(vals, 8))
  }
  invisible(ch_cols)
}

# Tentative disease group from the sample text. Patterns are tried in order and
# the first match wins, so more specific groups must come first.
assign_groups <- function(pheno, patterns) {
  ch_cols <- grep(":ch1$", colnames(pheno), value = TRUE)
  txt <- apply(pheno[, c("title", "source_name_ch1", ch_cols), drop = FALSE], 1,
               paste, collapse = " | ")
  grp <- rep(NA_character_, nrow(pheno))
  for (g in names(patterns)) {
    hit <- is.na(grp) & grepl(patterns[[g]], txt, ignore.case = TRUE, perl = TRUE)
    grp[hit] <- g
  }
  names(grp) <- pheno$geo_accession
  grp
}

# Are age and sex recorded, and how many of the kept samples lack them?
check_covariates <- function(pheno, keep) {
  ch_cols <- grep(":ch1$", colnames(pheno), value = TRUE)
  age_col <- grep("^age", ch_cols, ignore.case = TRUE, value = TRUE)
  sex_col <- grep("sex|gender", ch_cols, ignore.case = TRUE, value = TRUE)
  blank <- function(x) is.na(x) | trimws(x) == "" |
    tolower(trimws(x)) %in% c("na", "n/a", "unknown", "not available")
  age_missing <- if (length(age_col)) sum(blank(pheno[keep, age_col[1]])) else NA
  sex_missing <- if (length(sex_col)) sum(blank(pheno[keep, sex_col[1]])) else NA
  cat("Age column:", if (length(age_col)) age_col[1] else "none found",
      "| missing among kept samples:", age_missing, "\n")
  cat("Sex column:", if (length(sex_col)) sex_col[1] else "none found",
      "| missing among kept samples:", sex_missing, "\n")
  invisible(list(age_col = age_col, sex_col = sex_col,
                 age_missing = age_missing, sex_missing = sex_missing))
}
