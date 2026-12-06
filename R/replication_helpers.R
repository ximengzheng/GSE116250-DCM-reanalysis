# Helper functions for the cross-cohort comparison and the main figure
# (notebook 04), following the summaries pre-specified in
# docs/implementation_plan.md. Requires R/setup.R to be sourced first.

# Discovery genes (FDR < 0.05 in GSE116250) matched by NCBI GeneID to the
# validation results. Only genes tested in both cohorts are kept ("evaluable").
match_discovery <- function(disc, val) {
  d <- disc[disc$adj.P.Val < 0.05, c("GeneID", "Symbol", "logFC", "adj.P.Val")]
  m <- merge(d, val[, c("GeneID", "logFC", "adj.P.Val")], by = "GeneID",
             suffixes = c("_disc", "_val"))
  same <- sign(m$logFC_disc) == sign(m$logFC_val)
  m$category <- factor(
    ifelse(same & m$adj.P.Val_val < 0.05, "Same direction, FDR < 0.05 in MAGNet",
           ifelse(same, "Same direction, not significant in MAGNet", "Opposite direction")),
    levels = c("Same direction, FDR < 0.05 in MAGNet",
               "Same direction, not significant in MAGNet", "Opposite direction"))
  attr(m, "n_discovery") <- nrow(d)
  m
}

# The pre-specified summaries for one comparison. They are descriptive:
# genes are correlated with each other, so no p-values are attached.
replication_summary <- function(m, label) {
  same <- m$category != "Opposite direction"
  data.frame(
    analysis = label,
    discovery_genes = attr(m, "n_discovery"),
    evaluable_in_both = nrow(m),
    same_direction_pct = round(100 * mean(same), 1),                      # primary
    spearman_rho = round(cor(m$logFC_disc, m$logFC_val, method = "spearman"), 3),
    same_direction_and_FDR05_pct =
      round(100 * mean(m$category == "Same direction, FDR < 0.05 in MAGNet"), 1)
  )
}

# Shared look for both panels: light grid, no minor lines.
theme_fig <- function() {
  ggplot2::theme_bw(base_size = 8) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "grey92"),
                   legend.position = "bottom", legend.direction = "vertical",
                   plot.title = ggplot2::element_text(face = "bold", size = 8.5),
                   legend.key.height = ggplot2::unit(9, "pt"))
}

# Panel A: volcano plot of the discovery cohort. Points are coloured by
# FDR < 0.05 and direction; the dashed line marks the FDR = 0.05 boundary.
volcano_plot <- function(tt, title) {
  tt$category <- factor(
    ifelse(tt$adj.P.Val < 0.05 & tt$logFC > 0, "Higher in DCM (FDR < 0.05)",
           ifelse(tt$adj.P.Val < 0.05 & tt$logFC < 0, "Lower in DCM (FDR < 0.05)",
                  "Not significant")),
    levels = c("Higher in DCM (FDR < 0.05)", "Lower in DCM (FDR < 0.05)", "Not significant"))
  tt <- tt[order(tt$category == "Not significant", decreasing = TRUE), ]  # grey drawn first
  p_cut <- max(tt$P.Value[tt$adj.P.Val < 0.05])
  lab <- tt[tt$Symbol %in% MARKER_GENES, ]
  ggplot2::ggplot(tt, ggplot2::aes(logFC, -log10(P.Value))) +
    ggplot2::geom_point(ggplot2::aes(colour = category), size = 0.35, alpha = 0.6) +
    ggplot2::geom_hline(yintercept = -log10(p_cut), linetype = "dashed", colour = "grey40") +
    ggplot2::geom_point(data = lab, shape = 21, size = 1.8, fill = NA, colour = "black", stroke = 0.6) +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = Symbol), size = 2.7,
                             fontface = "italic", min.segment.length = 0, box.padding = 0.6) +
    ggplot2::scale_colour_manual(values = c("Higher in DCM (FDR < 0.05)" = "#ec4647",
                                            "Lower in DCM (FDR < 0.05)" = "#257de0",
                                            "Not significant" = "#c9c9c9"), name = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1))) +
    ggplot2::labs(title = title, x = "log2 fold change (DCM vs. NF)",
                  y = expression(-log[10]~italic(P))) +
    theme_fig()
}

# Panel B: discovery genes, log2 fold change in GSE116250 (x) vs. MAGNet (y).
# Points on the dashed y = x line would have the same effect in both cohorts.
replication_plot <- function(m, summ, title) {
  m <- m[order(match(m$category, c("Same direction, not significant in MAGNet",
                                    "Same direction, FDR < 0.05 in MAGNet",
                                    "Opposite direction"))), ]  # rare category drawn on top
  lim <- range(c(m$logFC_disc, m$logFC_val))
  lab <- m[m$Symbol %in% MARKER_GENES, ]
  note <- sprintf("%s genes in both cohorts\n%.1f%% same direction\n%.1f%% also FDR < 0.05 in MAGNet\nSpearman rho = %.2f",
                  format(summ$evaluable_in_both, big.mark = ","), summ$same_direction_pct,
                  summ$same_direction_and_FDR05_pct, summ$spearman_rho)
  ggplot2::ggplot(m, ggplot2::aes(logFC_disc, logFC_val)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60") +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_point(ggplot2::aes(colour = category), size = 0.35, alpha = 0.6) +
    ggplot2::geom_point(data = lab, shape = 21, size = 1.8, fill = NA, colour = "black", stroke = 0.6) +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = Symbol), size = 2.7,
                             fontface = "italic", min.segment.length = 0, box.padding = 0.6) +
    # Summary text in the bottom-right corner (an "opposite direction" quadrant with few points).
    ggplot2::annotate("text", x = lim[2], y = lim[1], label = note, hjust = 1, vjust = 0,
                      size = 2.3, lineheight = 1.05) +
    ggplot2::scale_colour_manual(values = c("Same direction, FDR < 0.05 in MAGNet" = "#00b894",
                                            "Same direction, not significant in MAGNet" = "#bdbdbd",
                                            "Opposite direction" = "#f47230"), name = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1))) +
    ggplot2::coord_equal(xlim = lim, ylim = lim) +
    ggplot2::labs(title = title,
                  x = "log2 fold change, GSE116250 (discovery)",
                  y = "log2 fold change, GSE141910 (MAGNet)") +
    theme_fig()
}
