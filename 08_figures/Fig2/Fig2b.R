#!/usr/bin/env Rscript
# Figure 2b: Cross-modality gain in independent signals and regulated genes

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig2_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig2",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig2")
  )) {
    if (file.exists(file.path(cand, "Fig2_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig2 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig2_common.R"))

make_panel_b_top <- function() {
  lvls <- c(
    "Muscle multi-signal genes (+63.0%)",
    "Liver multi-signal genes (+83.4%)",
    "Muscle QTL genes (+16.5%)",
    "Liver QTL genes (+15.9%)",
    "Muscle signals (+40.0%)",
    "Liver signals (+35.5%)"
  )
  df_b1 <- data.frame(
    lbl = factor(lvls, levels = lvls),
    eq  = c(2000, 885, 7079, 5257, 9831, 6248),
    jt  = c(3260, 1623, 8246, 6092, 13762, 8465)
  )
  ggplot(df_b1, aes(y = lbl)) +
    geom_segment(aes(x = eq, xend = jt, yend = lbl), colour = "#94A3B8", linewidth = 0.68) +
    geom_point(aes(x = eq), shape = 21, fill = "white", colour = "#CC625F", size = 1.50, stroke = 0.60) +
    geom_point(aes(x = jt), shape = 23, fill = "#5F9856", colour = "#334155", size = 1.60, stroke = 0.30) +
    scale_x_continuous(limits = c(0, 16500), breaks = c(0, 7500, 15000), labels = c("0", "7,500", "15,000"), expand = c(0.01, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = "Independent cis signals or genes", y = NULL) +
    annotate("point", x = 9600, y = 2.08, shape = 21, fill = "white", colour = "#CC625F", size = 1.55, stroke = 0.60) +
    annotate("text",  x = 10550, y = 2.08, label = "eQTL", hjust = 0, size = 5.40 / .pt, family = "Arial", fontface = "bold", colour = "#000000") +
    annotate("point", x = 9600, y = 1.12, shape = 23, fill = "#5F9856", colour = "#334155", size = 1.60, stroke = 0.30) +
    annotate("text",  x = 10550, y = 1.12, label = "Cross-modality", hjust = 0, size = 5.40 / .pt, family = "Arial", fontface = "bold", colour = "#000000") +
    theme_f2() +
    theme(axis.text.y  = element_text(size = 5.30, face = "bold", colour = "#000000"),
          axis.text.x  = element_text(size = 5.30, colour = "#000000"),
          axis.title.x = element_text(size = 5.45, colour = "#000000"),
          plot.margin  = margin(0.6, 1.8, 0.5, 0.4, "mm"))
}

save_panel_pdf("Fig2b", 56.4, 30.9, function() {
  print(make_panel_b_top(), newpage = FALSE)
})
