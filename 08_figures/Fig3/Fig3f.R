#!/usr/bin/env Rscript
# Figure 3f: Neighbor gene colocalization at BTA19 SLC39A11

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig3_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig3",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig3")
  )) {
    if (file.exists(file.path(cand, "Fig3_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig3 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig3_common.R"))

slc_nb    <- read_tsv_fast(file.path(OUT_ROOT, "figure_data/fig1_architecture", "inputs", "FigS_Fig4_SLC39A11_neighbor_gene_H4_marks.tsv"))

dt_nb <- copy(slc_nb)
dt_nb[, `:=`(h4 = as.numeric(best_H4), foc = (as.character(is_focal_gene) %in% c("TRUE", "True", "true")))]
setorder(dt_nb, foc, h4)
dt_nb[, `:=`(y_idx = seq_len(.N), scol = fifelse(foc, "#5F9856", "#94A3B8"))]
p_slc_nb <- ggplot(dt_nb, aes(y = y_idx)) +
  geom_vline(xintercept = 0.80, linetype = "solid", colour = "#CC625F", linewidth = 0.34) +
  geom_segment(aes(x = 0, xend = h4, y = y_idx, yend = y_idx, colour = scol, linewidth = fifelse(foc, 0.90, 0.52))) +
  geom_point(data = dt_nb[foc == FALSE], aes(x = h4, y = y_idx), colour = "#64748B", size = 1.65) +
  geom_point(data = dt_nb[foc == TRUE], aes(x = h4, y = y_idx), fill = "#5F9856", colour = "#000000", shape = 21, stroke = 0.35, size = 2.25) +
  geom_text(aes(x = h4 + 0.068, y = y_idx, label = sprintf("%.3f", h4), fontface = fifelse(foc, "bold", "plain")),
            colour = "#000000", hjust = 0, vjust = 0.5, size = 5.40 / .pt, family = "Arial") +
  scale_colour_identity() + scale_linewidth_identity() +
  scale_y_continuous(breaks = dt_nb$y_idx, labels = dt_nb$gene_symbol, expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0, 0.25, 0.50, 0.75, 1.00), labels = c("0", "0.25", "0.5", "0.75", "1"), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 1.35), ylim = c(0.45, 6.55), clip = "off") +
  labs(x = "Maximum cis-window PP.H4", y = NULL) +
  guides(x = guide_axis(cap = "upper")) +
  theme_f3() +
  theme(axis.text.y = element_text(size = 5.40, face = "bold.italic", colour = "#000000"),
        axis.text.x = element_text(size = 5.40, colour = "#000000"),
        axis.title.x = element_text(size = 5.55, colour = "#000000"), plot.margin = margin(1.0, 1.0, 0.5, 0.4, "mm"))

save_panel_pdf("Fig3f", 61.9, 50.4, function() {
  print(p_slc_nb, newpage = FALSE)
})
