#!/usr/bin/env Rscript
# Figure 6b: GTEx v8 baseline LAP3 exon skipping evidence

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig6_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig6",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig6")
  )) {
    if (file.exists(file.path(cand, "Fig6_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig6 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig6_common.R"))

gtex_j <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws4_gtex_tissue_junctions.tsv"))

j_spec <- data.table(
  junction = c("skip_E7_E11_317nt_ORTHO", "skip_E7_E9_125nt_NMD", "skip_E9_E11_103nt_NMD",
               "skip_E7_E10_214nt_NMD", "skip_E8_E11_192nt_INFRAME_CTRL",
               "skip_E3_E5_106nt_ENST1036908", "skip_E8_E10_89nt_ENST1036906"),
  jlbl = c("Exon 7-11 (317 nt)", "Exon 7-9 (125 nt)", "Exon 9-11 (103 nt)",
           "Exon 7-10 (214 nt)", "Exon 8-11 (192 nt)", "Exon 3-5 (106 nt)", "Exon 8-10 (89 nt)"),
  yidx = 7:1,
  is_foc = c(TRUE, rep(FALSE, 6))
)
gt_sub <- merge(gtex_j[tissue_group %in% c("All_GTEx_n19081", "Muscle_Skeletal", "Liver")], j_spec, by = "junction")
gt_sub[, grp := factor(ifelse(tissue_group == "All_GTEx_n19081", "All GTEx",
                       ifelse(tissue_group == "Muscle_Skeletal", "Muscle", "Liver")),
                       levels = c("All GTEx", "Muscle", "Liver"))]
gt_sub[, y_f := factor(jlbl, levels = rev(j_spec$jlbl))]
gt_rng <- gt_sub[, .(xmin = min(as.numeric(pct_positive)), xmax = max(as.numeric(pct_positive))), by = y_f]
gt_psi_sub <- copy(gt_sub[as.numeric(pooled_psi_pct) > 0])
gt_psi_sub[, psi := as.numeric(pooled_psi_pct)]
gt_psi_rng <- gt_psi_sub[, .(xmin = min(psi), xmax = max(psi)), by = y_f]

p6f1 <- ggplot(gt_sub, aes(x = as.numeric(pct_positive), y = y_f)) +
  annotate("rect", xmin = 0.075, xmax = 480, ymin = 6.55, ymax = 7.45, fill = "#FEE2E2", alpha = 0.55) +
  geom_segment(data = gt_rng, aes(x = xmin, xend = xmax, y = y_f, yend = y_f), colour = COL_BORDER, linewidth = 0.80) +
  geom_point(aes(colour = grp, shape = grp), size = 1.90, stroke = 0.45) +
  annotate("text", x = 2.6, y = 7.0, label = "0.11% muscle", hjust = 0, vjust = 0.5,
           size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_colour_manual(values = c("All GTEx" = "#000000", "Muscle" = COL_BLUE, "Liver" = COL_CRIM), guide = "none") +
  scale_shape_manual(values  = c("All GTEx" = 16,        "Muscle" = 18,       "Liver" = 17),       guide = "none") +
  scale_x_log10(limits = c(0.075, 480), breaks = c(0.1, 1, 10, 100), labels = c("0.1", "1", "10", "100"), expand = c(0, 0)) +
  labs(x = "GTEx v8 sample detection (%)", y = NULL) +
  theme_f6(base_pt = 5.75) +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 5.30, face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.35, colour = "#000000"),
        axis.title.x = element_text(size = 5.45, colour = "#000000"),
        panel.grid.major.y = element_line(colour = "#F1F5F9", linewidth = 0.35),
        plot.margin = margin(0.4, 1.4, 0.4, 0.4, "mm"))

p6f2 <- ggplot(gt_psi_sub, aes(x = psi, y = y_f)) +
  annotate("rect", xmin = 0.0007, xmax = 80, ymin = 6.55, ymax = 7.45, fill = "#FCC3B4", alpha = 0.28) +
  geom_segment(data = gt_psi_rng, aes(x = xmin, xend = xmax, y = y_f, yend = y_f), colour = COL_BORDER, linewidth = 0.80, inherit.aes = FALSE) +
  geom_point(aes(colour = grp, shape = grp), size = 1.80, stroke = 0.42) +
  annotate("text", x = 0.035, y = 7.0, label = "0.0011%\nmuscle", hjust = 0, vjust = 0.5, lineheight = 0.88,
           size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_colour_manual(values = c("All GTEx" = "#000000", "Muscle" = COL_BLUE, "Liver" = COL_CRIM), guide = "none") +
  scale_shape_manual(values  = c("All GTEx" = 16,        "Muscle" = 18,       "Liver" = 17),       guide = "none") +
  scale_x_log10(limits = c(0.0007, 80), breaks = c(0.001, 0.01, 0.1, 1, 10), labels = c("0.001", "0.01", "0.1", "1", "10"), expand = c(0, 0)) +
  labs(x = "Pooled PSI (%)", y = NULL) +
  theme_f6(base_pt = 5.75) +
  theme(legend.position = "none",
        axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        axis.text.x = element_text(size = 5.25, colour = "#000000"), axis.title.x = element_text(size = 5.45, colour = "#000000"),
        panel.grid.major.y = element_line(colour = "#F1F5F9", linewidth = 0.35),
        plot.margin = margin(0.4, 0.8, 0.4, 1.2, "mm"))

save_panel_pdf("Fig6b", 89.0, 52.9, function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))
  pushViewport(viewport(x = 0.08, y = 0.915, width = 0.88, height = 0.080, just = c("left", "bottom")))
  grid.points(x = unit(c(0.06, 0.42, 0.76), "npc"), y = unit(c(0.5, 0.5, 0.5), "npc"),
              pch = c(16, 18, 17), size = unit(1.40, "mm"),
              gp = gpar(col = c("#000000", COL_BLUE, COL_CRIM)))
  grid.text(c("All GTEx", "Muscle", "Liver"),
            x = unit(c(0.11, 0.47, 0.81), "npc"), y = unit(c(0.5, 0.5, 0.5), "npc"), just = "left",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = "#000000"))
  popViewport()
  gf1 <- ggplotGrob(p6f1); gf2 <- ggplotGrob(p6f2)
  mlwh_f <- grid::unit.pmax(gf1$heights, gf2$heights)
  gf1$heights <- mlwh_f; gf2$heights <- mlwh_f
  pushViewport(viewport(x = 0.00, y = 0.0, width = 0.630, height = 0.910, just = c("left", "bottom")))
  grid.draw(gf1); popViewport()
  pushViewport(viewport(x = 0.635, y = 0.0, width = 0.365, height = 0.910, just = c("left", "bottom")))
  grid.draw(gf2); popViewport()
})
