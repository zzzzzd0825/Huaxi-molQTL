#!/usr/bin/env Rscript
# Figure S3b: Neighboring gene maximum PP.H4 around CCDC69

resolve_common_dir <- function() {
  if (exists("COMMON_DIR", inherits = TRUE) && dir.exists(get("COMMON_DIR", inherits = TRUE))) {
    return(get("COMMON_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    for (cand in c(file.path(script_dir, "..", "common"), script_dir)) {
      if (file.exists(file.path(cand, "style_common.R"))) {
        return(normalizePath(cand, winslash = "/", mustWork = FALSE))
      }
    }
  }
  for (cand in c(
    "08_figures/common",
    "../common",
    "common",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "common")
  )) {
    if (file.exists(file.path(cand, "style_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/common directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
COMMON_DIR <- resolve_common_dir()
source(file.path(COMMON_DIR, "supp_common.R"))

ccd_nb <- read_tsv_fast(file.path(OUT_ROOT, "figure_data/fig1_architecture", "inputs", "FigS_Fig4_CCDC69_neighbor_gene_H4_marks.tsv"))

nb_c <- copy(ccd_nb)[order(-as.numeric(best_H4))][1:min(8L, .N)]
nb_c[, `:=`(h4 = as.numeric(best_H4), foc = (as.character(is_focal_gene) %in% c("TRUE", "True", "true")))]
setorder(nb_c, foc, h4)
nb_c[, `:=`(idx = seq_len(.N), scol = fifelse(foc, "#748EBB", "#94A3B8"))]
p_s5a <- ggplot(nb_c, aes(y = idx)) +
  geom_vline(xintercept = 0.80, colour = "#CC625F", alpha = 0.78, linewidth = 0.38) +
  geom_segment(aes(x = 0, xend = h4, y = idx, yend = idx, colour = scol, linewidth = fifelse(foc, 0.95, 0.55))) +
  geom_point(data = nb_c[foc == FALSE], aes(x = h4, y = idx), colour = "#64748B", size = 1.75) +
  geom_point(data = nb_c[foc == TRUE],  aes(x = h4, y = idx), fill = "#748EBB", colour = "#000000", shape = 21, stroke = 0.38, size = 2.40) +
  geom_text(data = nb_c[h4 < 0.68 | h4 >= 0.82],
            aes(x = h4 + 0.045, y = idx, label = sprintf("%.3f", h4), fontface = fifelse(foc, "bold", "plain")),
            hjust = 0, vjust = 0.5, size = 5.6 / .pt, family = "Arial", colour = "#000000") +
  geom_text(data = nb_c[h4 >= 0.68 & h4 < 0.82],
            aes(x = h4 - 0.042, y = idx - 0.36, label = sprintf("%.3f", h4), fontface = fifelse(foc, "bold", "plain")),
            hjust = 1, vjust = 0.5, size = 5.6 / .pt, family = "Arial", colour = "#000000") +
  scale_colour_identity() + scale_linewidth_identity() +
  scale_y_continuous(breaks = nb_c$idx, labels = nb_c$gene_symbol, expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0, 0.25, 0.50, 0.75, 1.00), labels = c("0", "0.25", "0.5", "0.75", "1"), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 1.25), ylim = c(0.45, 8.55), clip = "off") +
  labs(x = "Maximum PP.H4 (average daily gain, liver eQTL)", y = NULL) +
  guides(x = guide_axis(cap = "upper")) +
  theme_supp() +
  theme(axis.text.y = element_text(size = 6.0, face = "bold.italic", colour = "#000000"),
        axis.text.x = element_text(size = 5.8, colour = "#000000"),
        axis.title.x = element_text(size = 6.0, colour = "#000000"),
        plot.margin = margin(1.2, 1.2, 1.2, 1.2, "mm"))

save_panel_pdf("FigS3b", 77.8, 66.2, function() {
  print(p_s5a, newpage = FALSE)
})
