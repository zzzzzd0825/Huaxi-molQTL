#!/usr/bin/env Rscript
# Figure 1d: SuSiE 95% credible set size across seven cis-molQTL modalities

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

dt_1b_p <- copy(dt_1b_stat)
dt_1b_p[, qtl_full := factor(qtl, levels = qlev_full)]
dt_1b_p[, x_idx := as.integer(qtl_full)]
dt_1b_p[, fill_col := QCOL[qtl]]
dt_1b_p[, edge_col := QCOL_STROKE[qtl]]

p_d_cs <- ggplot(dt_1b_p, aes(x = x_idx)) +
  geom_hline(yintercept = c(1, 5, 20, 100), colour = "#F3F5F8", linewidth = 0.28) +
  geom_segment(aes(xend = x_idx, y = q05, yend = q95, colour = I(edge_col)), linewidth = 0.42) +
  geom_rect(aes(xmin = x_idx - 0.28, xmax = x_idx + 0.28, ymin = q25, ymax = q75,
                fill = I(fill_col), colour = I(edge_col)), alpha = 0.30, linewidth = 0.38) +
  geom_segment(aes(x = x_idx - 0.28, xend = x_idx + 0.28, y = q50, yend = q50, colour = I(edge_col)),
               linewidth = 0.88) +
  scale_x_continuous(breaks = 1:7, labels = qlev_full, limits = c(0.45, 7.55), expand = c(0, 0)) +
  scale_y_log10(limits = c(0.8, 230), breaks = c(1, 5, 20, 100),
                labels = c("1", "5", "20", "100"), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "Variants per 95%\ncredible set") +
  theme_nat_blk() +
  theme(
    axis.text.x = element_text(family = "Arial", face = "bold", size = 5.45, colour = "#000000",
                               angle = 66, hjust = 1, vjust = 1, margin = margin(t = 2.4, unit = "mm")),
    plot.margin = margin(t = 0.6, r = 3.8, b = 0.4, l = 2.0, unit = "mm")
  )

save_panel_pdf("Fig1d", 51.4, 39.2, function() {
  print(p_d_cs, newpage = FALSE)
})
