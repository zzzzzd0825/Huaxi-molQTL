#!/usr/bin/env Rscript
# Figure 1c: Genomic distance distribution of lead variants from TSS

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig1_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig1",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig1")
  )) {
    if (file.exists(file.path(cand, "Fig1_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig1 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig1_common.R"))

dt_1d_p <- copy(dt_1d)
dt_1d_p[, qtl_full := factor(qtl, levels = qlev_full)]
dens_max <- max(vapply(split(dt_1d_p$plot_x, dt_1d_p$qtl_full), function(v) {
  max(density(v, adjust = 1.15, from = -1, to = 2)$y)
}, numeric(1)))
y_dens_top <- ceiling(dens_max * 1.18 * 10) / 10

p_c_dens <- ggplot(dt_1d_p, aes(x = plot_x, colour = qtl_full)) +
  annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = y_dens_top * 0.96, fill = "#F1F5F9", alpha = 0.90) +
  annotate("segment", x = c(0, 1), xend = c(0, 1), y = 0, yend = y_dens_top * 0.96,
           linetype = "solid", colour = "#94A3B8", linewidth = 0.34) +
  geom_density(adjust = 1.15, linewidth = 0.60, trim = TRUE, bounds = c(-1, 2)) +
  annotate("text", x = 0.5, y = y_dens_top * 0.90, label = "Gene body",
           family = "Arial", fontface = "bold", size = 5.45 / .pt, colour = "#000000") +
  scale_colour_manual(values = QCOL[qlev_full]) +
  scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1, 1.5, 2),
                     labels = c("\u2212100 kb", "\u221250 kb", "TSS", "50%", "TES", "+50 kb", "+100 kb"),
                     limits = c(-1.08, 2.04), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, y_dens_top), breaks = c(0, 0.5, 1.0, 1.5),
                     labels = c("0", "0.5", "1.0", "1.5"), expand = c(0, 0)) +
  labs(x = "Position relative to gene", y = "Lead variant\ndensity") +
  theme_nat_blk() +
  theme(
    axis.text.x  = element_text(family = "Arial", face = "bold", size = 5.40, colour = "#000000",
                                angle = 35, hjust = 1, vjust = 1, margin = margin(t = 0.8, unit = "pt")),
    axis.title.x = element_text(family = "Arial", face = "bold", size = 5.95, colour = "#000000",
                                margin = margin(t = 1.4, unit = "pt")),
    plot.margin  = margin(t = 0.6, r = 2.0, b = 0.4, l = 0.8, unit = "mm")
  )

save_panel_pdf("Fig1c", 73.5, 38.0, function() {
  print(p_c_dens, newpage = FALSE)
})
