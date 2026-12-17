#!/usr/bin/env Rscript
# Figure 6e: AlphaGenome 2 total vs poly(A)+ NMD clearance predictions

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

la_100 <- read_tsv_fast(file.path(AG2_RES, "lap3_317skip_100kb_junctions.tsv"))
la_hg  <- read_tsv_fast(file.path(AG2_RES, "lap3_317skip_hg38_ortholog.tsv"))
sm_100 <- read_tsv_fast(file.path(AG2_RES, "smdt1_chain_100kb_junctions.tsv"))
ord_4j <- data.table(
  short_label = c("Muscle cell", "Myotube", "SkM myoblast", "SkM satellite (MuSC)",
                  "Primary hepatocyte", "Adipose MSC (FAP-like)", "Vein endothelial", "CD14+ monocyte",
                  "Skeletal muscle (bulk)", "Psoas muscle (bulk)", "Liver (bulk)"),
  idx = 11:1,
  lbl = c("Muscle cell", "Myotube", "Skeletal myoblast", "Muscle satellite cell",
          "Primary hepatocyte", "Adipose stromal cell", "Vein endothelial cell", "CD14+ monocyte",
          "Muscle (bulk)", "Psoas muscle (bulk)", "Liver (bulk)")
)

cw_base <- la_100[seq_id == "NATIVE_REF", .(short_label, pa = as.numeric(psi_skip_317_pct_polya_mean), tot = as.numeric(psi_skip_317_pct_tot_enc), cw_r = as.numeric(tot_vs_polya_psi317_ratio))]
hg_base <- la_hg[, .(short_label, hg_r = as.numeric(cattle_ref_psi_317_tot_pct) / as.numeric(cattle_ref_psi_317_polya_pct))]
sm_base <- sm_100[seq_id == "H1_G_BOS_REF", .(short_label, sm_r = as.numeric(tot_vs_polya_psi71_ratio))]
dt_6i <- Reduce(function(a, b) merge(a, b, by = "short_label"), list(ord_4j, cw_base, hg_base, sm_base))
setorder(dt_6i, -idx)
dt_6i[, `:=`(bmin = pmin(pa, tot), bmax = pmax(pa, tot))]

p6i1 <- ggplot(dt_6i) +
  annotate("rect", xmin = 0, xmax = 0.0185, ymin = 7.55, ymax = 11.45, fill = "#EFF6FF") +
  annotate("rect", xmin = 0, xmax = 0.0185, ymin = 3.55, ymax = 7.45,  fill = "#F8FAFC") +
  annotate("rect", xmin = 0, xmax = 0.0185, ymin = 0.55, ymax = 3.45,  fill = "#FFFBEB") +
  geom_segment(aes(x = bmin, xend = bmax, y = idx, yend = idx), colour = COL_BORDER, linewidth = 0.65) +
  geom_point(aes(x = pa,  y = idx, colour = "polyA+"), size = 1.55) +
  geom_point(aes(x = tot, y = idx, colour = "Total RNA"), size = 1.55) +
  scale_colour_manual(values = c("polyA+" = COL_BLUE, "Total RNA" = COL_CRIM), guide = "none") +
  scale_y_continuous(breaks = dt_6i$idx, labels = dt_6i$lbl, limits = c(0.45, 11.55), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 0.0185), breaks = c(0, 0.008, 0.016), labels = c("0", "0.008", "0.016"), expand = c(0, 0)) +
  labs(x = "AlphaGenome 2 PSI (%)", y = NULL) +
  theme_f6(base_pt = 5.75) +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 5.30, face = "bold"),
        axis.text.x = element_text(size = 5.30),
        axis.title.x = element_text(size = 5.45),
        plot.margin = margin(0.2, 0.4, 0.4, 0.2, "mm"))

p6i2 <- ggplot(dt_6i) +
  annotate("rect", xmin = 0.55, xmax = 1.00, ymin = 0.45, ymax = 11.55, fill = COL_MINT, alpha = 0.14) +
  annotate("rect", xmin = 1.00, xmax = 2.80, ymin = 0.45, ymax = 11.55, fill = COL_PINK, alpha = 0.14) +
  geom_vline(xintercept = 1.0, colour = COL_DARK, linewidth = 0.40) +
  geom_segment(aes(x = sm_r, xend = pmax(cw_r, hg_r), y = idx, yend = idx), colour = COL_BORDER, linewidth = 0.55) +
  geom_point(aes(x = sm_r, y = idx,        colour = "SMDT1",       shape = "SMDT1"),       size = 1.55) +
  geom_point(aes(x = cw_r, y = idx - 0.14, colour = "Cattle LAP3", shape = "Cattle LAP3"), size = 1.50) +
  geom_point(aes(x = hg_r, y = idx + 0.14, colour = "Human LAP3",  shape = "Human LAP3"),  size = 1.44) +
  scale_colour_manual(values = c("SMDT1" = "#F9B063", "Cattle LAP3" = "#5F9856", "Human LAP3" = "#748EBB"), guide = "none") +
  scale_shape_manual(values  = c("SMDT1" = 17,        "Cattle LAP3" = 16,        "Human LAP3" = 15),        guide = "none") +
  scale_y_continuous(breaks = dt_6i$idx, labels = NULL, limits = c(0.45, 11.55), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0.55, 2.80), breaks = c(0.6, 1.0, 1.8, 2.6), expand = c(0, 0)) +
  labs(x = "Total / polyA+ ratio", y = NULL) +
  theme_f6(base_pt = 5.75) +
  theme(legend.position = "none",
        axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        axis.text.x = element_text(size = 5.30), axis.title.x = element_text(size = 5.45),
        plot.margin = margin(0.2, 0.4, 0.4, 0.2, "mm"))

save_panel_pdf("Fig6e", 178.6, 64.0, function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))
  pushViewport(viewport(x = 0.140, y = 0.926, width = 0.270, height = 0.070, just = c("left", "bottom")))
  grid.points(x = unit(c(0.10, 0.54), "npc"), y = unit(c(0.5, 0.5), "npc"), pch = 16, size = unit(1.30, "mm"),
              gp = gpar(col = c(COL_BLUE, COL_CRIM)))
  grid.text(c("polyA+ RNA", "Total RNA"), x = unit(c(0.16, 0.60), "npc"), y = unit(c(0.5, 0.5), "npc"), just = "left",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.35, col = "#000000"))
  popViewport()
  pushViewport(viewport(x = 0.535, y = 0.926, width = 0.440, height = 0.070, just = c("left", "bottom")))
  grid.points(x = unit(c(0.04, 0.36, 0.70), "npc"), y = unit(c(0.5, 0.5, 0.5), "npc"), pch = c(17, 16, 15), size = unit(1.30, "mm"),
              gp = gpar(col = c("#F9B063", "#5F9856", "#748EBB")))
  grid.text(c("Cattle SMDT1", "Cattle LAP3", "Human LAP3"), x = unit(c(0.08, 0.40, 0.74), "npc"), y = unit(c(0.5, 0.5, 0.5), "npc"), just = "left",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.35, col = "#000000"))
  popViewport()
  gi1 <- ggplotGrob(p6i1); gi2 <- ggplotGrob(p6i2)
  mlwh_all <- grid::unit.pmax(gi1$heights, gi2$heights)
  gi1$heights <- mlwh_all; gi2$heights <- mlwh_all
  pushViewport(viewport(x = 0.00, y = 0.0, width = 0.512, height = 0.920, just = c("left", "bottom")))
  grid.draw(gi1); popViewport()
  pushViewport(viewport(x = 0.524, y = 0.0, width = 0.476, height = 0.920, just = c("left", "bottom")))
  grid.draw(gi2); popViewport()
})
