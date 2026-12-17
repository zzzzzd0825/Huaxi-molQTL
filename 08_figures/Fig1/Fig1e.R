#!/usr/bin/env Rscript
# Figure 1e: Feature-level cis-heritability across seven cis-molQTL modalities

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

dt_1c_box_p <- copy(dt_1c_box)
dt_1c_box_p[, qtl_full := factor(qtl, levels = qlev_full)]
dt_1c_box_p[, x_idx := as.integer(qtl_full)]
dt_1c_box_p[, fill_col := QCOL[qtl]]
dt_1c_box_p[, edge_col := QCOL_STROKE[qtl]]

dt_1c_sub_p <- copy(dt_1c_sub)
dt_1c_sub_p[, qtl_full := factor(qtl, levels = qlev_full)]
dt_1c_sub_p[, x_idx := as.numeric(qtl_full)]
h2_ticks <- c(0, 0.05, 0.2, 0.5, 1.0)

p_e_h2 <- ggplot() +
  geom_hline(yintercept = sqrt(h2_ticks), colour = "#F3F5F8", linewidth = 0.28) +
  geom_violin(data = dt_1c_sub_p, aes(x = x_idx, y = sqrt_h2, group = qtl_full, fill = qtl_full),
              colour = NA, alpha = 0.24, width = 0.78, scale = "width", trim = TRUE) +
  geom_segment(data = dt_1c_box_p, aes(x = x_idx, xend = x_idx, y = q05, yend = q95, colour = I(edge_col)),
               linewidth = 0.42) +
  geom_rect(data = dt_1c_box_p, aes(xmin = x_idx - 0.22, xmax = x_idx + 0.22, ymin = q25, ymax = q75,
                                    colour = I(edge_col)), fill = "white", alpha = 0.88, linewidth = 0.38) +
  geom_segment(data = dt_1c_box_p, aes(x = x_idx - 0.22, xend = x_idx + 0.22, y = q50, yend = q50, colour = I(edge_col)),
               linewidth = 0.88) +
  scale_fill_manual(values = QCOL[qlev_full]) +
  scale_x_continuous(breaks = 1:7, labels = qlev_full, limits = c(0.45, 7.55), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.0), breaks = sqrt(h2_ticks),
                     labels = c("0", "0.05", "0.2", "0.5", "1.0"), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "cis-h\u00b2\n(sqrt scale)") +
  theme_nat_blk() +
  theme(
    axis.text.x = element_text(family = "Arial", face = "bold", size = 5.45, colour = "#000000",
                               angle = 66, hjust = 1, vjust = 1, margin = margin(t = 2.4, unit = "mm")),
    plot.margin = margin(t = 0.6, r = 0.8, b = 0.4, l = 2.0, unit = "mm")
  )

save_panel_pdf("Fig1e", 51.4, 39.2, function() {
  print(p_e_h2, newpage = FALSE)
})
