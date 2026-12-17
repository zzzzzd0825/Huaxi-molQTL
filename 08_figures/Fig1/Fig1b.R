#!/usr/bin/env Rscript
# Figure 1b: Number of conditionally independent cis-molQTL signals per gene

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

dt_1a_p <- copy(dt_1a)
dt_1a_p[, qtl_f := factor(qtl, levels = qlev_full)]
dt_1a_p[, x_idx := as.integer(qtl_f)]

p_act1_b <- ggplot(dt_1a_p, aes(x = x_idx)) +
  geom_hline(yintercept = c(0, 10, 20, 30, 40), colour = "#F3F5F8", linewidth = 0.28) +
  geom_segment(aes(xend = x_idx, y = liver, yend = muscle), colour = "#94A3B8", linewidth = 0.62) +
  geom_point(aes(y = liver), shape = 21, size = 1.95, stroke = 0.44,
             fill = TCOL["liver"], colour = TCOL_DARK["liver"]) +
  geom_point(aes(y = muscle), shape = 21, size = 1.95, stroke = 0.44,
             fill = TCOL["muscle"], colour = TCOL_DARK["muscle"]) +
  geom_text(aes(y = muscle + 2.6, label = sprintf("%.1f", muscle)),
            vjust = 0, family = "Arial", fontface = "bold", size = 5.40 / .pt, colour = "#000000") +
  geom_text(aes(y = liver - 2.6, label = sprintf("%.1f", liver)),
            vjust = 1, family = "Arial", fontface = "bold", size = 5.40 / .pt, colour = "#000000") +
  scale_x_continuous(breaks = 1:7, labels = qlev_full, limits = c(0.45, 7.55), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-4.0, 42.5), breaks = c(0, 10, 20, 30, 40),
                     labels = c("0", "10", "20", "30", "40"), expand = c(0, 0)) +
  labs(x = NULL, y = "Features with \u22652\nsignals (%)") +
  theme_nat_blk() +
  theme(
    axis.text.x = element_text(family = "Arial", face = "bold", size = 5.55, colour = "#000000",
                               angle = 66, hjust = 1, vjust = 1),
    plot.margin = margin(t = 2.53, r = 0.8, b = 0.4, l = 1.6, unit = "mm")
  )

save_panel_pdf("Fig1b", 56.4, 44.5, function() {
  print(p_act1_b, newpage = FALSE)
})
