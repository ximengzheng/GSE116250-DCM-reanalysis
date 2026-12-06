# Helper functions for differential expression (notebook 03).
# Each cohort is fitted separately with the same code, following
# docs/implementation_plan.md. Requires R/setup.R to be sourced first.

# Fit limma-voom for one cohort and return DCM vs NF results for every tested gene.
# - voom turns counts into log2-CPM with precision weights (Ritchie et al., 2015);
#   plot = TRUE draws the mean-variance trend, a basic check that voom worked.
# - lmFit + eBayes fit the linear model gene by gene with empirical-Bayes
#   moderated variances.
# - topTable returns the "groupDCM" coefficient: log2 fold change DCM vs NF,
#   with 95% confidence intervals and Benjamini-Hochberg adjusted P values.
run_limma_voom <- function(y, formula) {
  design <- model.matrix(formula, data = y$samples)
  v <- limma::voom(y, design, plot = TRUE)
  fit <- limma::eBayes(limma::lmFit(v, design))
  tt <- limma::topTable(fit, coef = "groupDCM", number = Inf,
                        sort.by = "none", confint = TRUE)
  data.frame(GeneID = rownames(tt), tt, row.names = NULL)
}

# Add gene symbols from the NCBI annotation table.
add_symbols <- function(tt, annot) {
  sym <- setNames(annot$Symbol, as.character(annot$GeneID))
  tt$Symbol <- unname(sym[tt$GeneID])
  tt[, c("GeneID", "Symbol", setdiff(names(tt), c("GeneID", "Symbol")))]
}

# Number of tested genes and of genes up / down in DCM at FDR < 0.05.
summarise_de <- function(tt, label) {
  sig <- tt$adj.P.Val < 0.05
  cat(label, ": genes tested =", nrow(tt),
      "| FDR < 0.05 =", sum(sig),
      "(up in DCM:", sum(sig & tt$logFC > 0),
      "| down in DCM:", sum(sig & tt$logFC < 0), ")\n")
}

# Results for the pre-specified marker genes, reported regardless of significance.
marker_rows <- function(tt, label) {
  m <- tt[tt$Symbol %in% MARKER_GENES, c("Symbol", "logFC", "CI.L", "CI.R", "adj.P.Val")]
  m <- m[match(MARKER_GENES, m$Symbol), ]
  data.frame(analysis = label, m, row.names = NULL)
}
