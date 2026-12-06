# Helper functions for quality control (notebook 02).
# Both cohorts go through exactly the same steps, following
# docs/implementation_plan.md. Requires R/setup.R to be sourced first.

# Sample table for one cohort: the DCM and NF samples that have counts.
# Group labels come from notebook 01 (checked against the GEO "disease" /
# "etiology" fields). NF is the reference level, so log fold changes are DCM vs NF.
make_samples <- function(gse, counts) {
  meta <- data.table::fread(file.path(DIR_PROC, paste0(gse, "_metadata.tsv")))
  meta <- meta[tentative_group %in% c("DCM", "NF") & gsm %in% colnames(counts)]
  s <- data.frame(
    gsm   = meta$gsm,
    group = factor(meta$tentative_group, levels = c("NF", "DCM")),
    age   = suppressWarnings(as.numeric(meta[["age:ch1"]])),
    sex   = factor(meta[["Sex:ch1"]]),
    stringsAsFactors = FALSE
  )
  if ("race:ch1" %in% names(meta)) s$race <- factor(meta[["race:ch1"]])
  rownames(s) <- s$gsm
  s
}

# Are age and sex balanced enough between groups, and can the planned model
# ~ group + age + sex be estimated? (Plan: check this before any DE results.)
covariate_balance <- function(s) {
  cat("Samples per group:\n"); print(table(s$group))
  cat("\nSex by group:\n"); print(table(sex = s$sex, group = s$group))
  cat("\nAge by group (years):\n")
  age_tab <- do.call(rbind, tapply(s$age, s$group, function(a) c(
    n = sum(!is.na(a)), mean = round(mean(a, na.rm = TRUE), 1),
    sd = round(sd(a, na.rm = TRUE), 1),
    min = min(a, na.rm = TRUE), max = max(a, na.rm = TRUE))))
  print(age_tab)
  cat("Samples with missing or non-numeric age:", sum(is.na(s$age)), "\n")
  design <- model.matrix(~ group + age + sex, data = s)
  cat("Planned model ~ group + age + sex is estimable:",
      qr(design)$rank == ncol(design), "\n")
  if ("race" %in% names(s)) { cat("\nRace by group:\n"); print(table(race = s$race, group = s$group)) }
}

# Total counts per sample. A library far smaller than the others would be a
# technical problem (the only accepted reason to remove a sample).
library_sizes <- function(counts) {
  ls <- colSums(counts)
  cat("Library size (million counts): min", round(min(ls) / 1e6, 1),
      "| median", round(median(ls) / 1e6, 1),
      "| max", round(max(ls) / 1e6, 1), "\n")
  low <- names(ls)[ls < 0.1 * median(ls)]
  cat("Samples with < 10% of the median library size:",
      if (length(low)) paste(low, collapse = ", ") else "none", "\n")
  invisible(ls)
}

# Remove lowly expressed genes (edgeR::filterByExpr, using the group factor)
# and compute TMM normalization factors.
filter_normalize <- function(counts, s) {
  y <- edgeR::DGEList(counts = counts, group = s$group)
  extra <- setdiff(names(s), "group")
  y$samples <- cbind(y$samples, s[colnames(y), extra, drop = FALSE])
  keep <- edgeR::filterByExpr(y, group = s$group)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  cat("Genes kept after filterByExpr:", sum(keep), "of", length(keep), "\n")
  cat("TMM normalization factors range from",
      paste(round(range(y$samples$norm.factors), 2), collapse = " to "), "\n")
  y
}

# PCA on log-CPM of the 500 most variable genes, coloured by group and shaped
# by sex. Samples more than 3 SD from the mean on PC1 or PC2 are flagged and
# labelled, but NOT removed (plan: a PCA position alone is not a reason).
pca_plot <- function(y, title, n_top = 500) {
  logcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)
  top <- order(apply(logcpm, 1, var), decreasing = TRUE)[seq_len(min(n_top, nrow(logcpm)))]
  pc <- prcomp(t(logcpm[top, ]))
  var_exp <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  d <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], group = y$samples$group,
                  sex = y$samples$sex, gsm = colnames(y))
  d$flag <- apply(abs(scale(d[, c("PC1", "PC2")])) > 3, 1, any)
  cat("Samples > 3 SD from the mean on PC1 or PC2:",
      if (any(d$flag)) paste(d$gsm[d$flag], collapse = ", ") else "none", "\n")
  ggplot2::ggplot(d, ggplot2::aes(PC1, PC2, colour = group, shape = sex)) +
    ggplot2::geom_point(size = 2.5, alpha = 0.8) +
    ggrepel::geom_text_repel(data = d[d$flag, ], ggplot2::aes(label = gsm),
                             size = 3, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c(NF = "#4C72B0", DCM = "#C44E52")) +
    ggplot2::labs(title = title,
                  x = paste0("PC1 (", var_exp[1], "% of variance)"),
                  y = paste0("PC2 (", var_exp[2], "% of variance)")) +
    ggplot2::theme_bw()
}

# Sex check (supplementary screening): compare the recorded sex with XIST
# (expressed in females) and two Y-chromosome genes, RPS4Y1 and KDM5D
# (expressed only in males). Uses unfiltered counts, because filterByExpr can
# remove sex-specific genes. A sample is flagged as a *suspected* mismatch only
# if all three markers disagree with the recorded sex. Flagged samples keep
# their labels and stay in the main analysis (see implementation plan).
sex_check <- function(counts, s, title) {
  annot <- data.table::fread(local_copy(file.path(DIR_RAW, "Human.GRCh38.p13.annot.tsv.gz")))
  ids <- with(annot[Symbol %in% c("XIST", "RPS4Y1", "KDM5D")], setNames(as.character(GeneID), Symbol))
  lib <- colSums(counts)
  log_cpm <- function(gene) log2(counts[ids[[gene]], ] / lib * 1e6 + 1)
  d <- data.frame(gsm = colnames(counts), XIST = log_cpm("XIST"),
                  RPS4Y1 = log_cpm("RPS4Y1"), KDM5D = log_cpm("KDM5D"),
                  recorded = as.character(s[colnames(counts), "sex"]),
                  group = s[colnames(counts), "group"])
  male_like   <- d$RPS4Y1 > d$XIST & d$KDM5D > d$XIST
  female_like <- d$RPS4Y1 < d$XIST & d$KDM5D < d$XIST
  d$suspected <- (d$recorded == "Female" & male_like) | (d$recorded == "Male" & female_like)
  cat("Recorded sex vs. marker pattern (male-like = both Y genes above XIST):\n")
  print(table(recorded = d$recorded,
              markers = ifelse(male_like, "male-like", ifelse(female_like, "female-like", "mixed"))))
  cat("Suspected mismatches (all three markers disagree with the record):",
      if (any(d$suspected)) paste(d$gsm[d$suspected], collapse = ", ") else "none", "\n")
  if (any(d$suspected)) print(d[d$suspected, c("gsm", "group", "recorded", "XIST", "RPS4Y1", "KDM5D")], row.names = FALSE)
  d$Y_mean <- (d$RPS4Y1 + d$KDM5D) / 2
  p <- ggplot2::ggplot(d, ggplot2::aes(XIST, Y_mean, colour = recorded)) +
    ggplot2::geom_point(size = 2.5, alpha = 0.8) +
    ggrepel::geom_text_repel(data = d[d$suspected, ], ggplot2::aes(label = gsm),
                             size = 3, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c(Female = "#DD8452", Male = "#55A868"),
                                 name = "Recorded sex") +
    ggplot2::labs(title = title, x = "XIST, log2(CPM + 1)",
                  y = "Mean of RPS4Y1 and KDM5D, log2(CPM + 1)") +
    ggplot2::theme_bw()
  invisible(list(plot = p, table = d))
}
