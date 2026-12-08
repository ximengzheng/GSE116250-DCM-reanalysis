# Shared setup, sourced at the top of every notebook (after 00_setup).
# It makes the personal R library visible and defines project folders,
# so every notebook uses the same paths.

# Personal package library (created in 00_setup.ipynb); needed on CoCalc
# because we cannot install packages into the system library.
user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

# Notebooks live in notebooks/, so the project root is one level up.
PROJ     <- normalizePath("..")

# Raw input files. The course asks that data live in ~/P00_Final_Project_Data
# on CoCalc, so that folder is used when it exists. Otherwise the files are
# downloaded into data/raw/ inside this repository.
DATA_COURSE <- file.path(Sys.getenv("HOME"), "P00_Final_Project_Data")
DIR_RAW  <- if (dir.exists(DATA_COURSE)) DATA_COURSE else file.path(PROJ, "data", "raw")
message("Reading raw data from: ", DIR_RAW)
DIR_PROC <- file.path(PROJ, "data", "processed")  # intermediate files (not committed)
DIR_FIG  <- file.path(PROJ, "results", "figures") # figures (committed)
DIR_TAB  <- file.path(PROJ, "results", "tables")  # result tables (committed)
for (d in c(DIR_RAW, DIR_PROC, DIR_FIG, DIR_TAB)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Study accession and the three marker genes fixed before any analysis
# (Sweet et al., BMC Genomics 2018): NPPA and NPPB up, MYH6 down in DCM.
GSE <- "GSE116250"
MARKER_GENES <- c("NPPA", "NPPB", "MYH6")
