#!/usr/bin/env Rscript
# Figure 4c: Alternative 5' splice donor coverage and sashimi plot

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig4_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig4",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig4")
  )) {
    if (file.exists(file.path(cand, "Fig4_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig4 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig4_common.R"))

cov_rows  <- read_tsv_fast(file.path(FIG5_DAT, "genotype_coverage_profiles.tsv"))
pool_rows <- read_tsv_fast(file.path(PAL_DIR, "SMDT1", "genotype_pooled_junction_counts.tsv"))
dt_cov <- copy(cov_rows[genotype %in% c("GG", "GA", "AA") & as.numeric(position1) >= 113040975 & as.numeric(position1) <= 113041275])
dt_cov[, `:=`(
  px = as.numeric(position1) - 113040975,
  py = as.numeric(mean_relative_common_CDS_depth),
  gt_f = factor(genotype, levels = c("GG", "GA", "AA"), labels = c("GG", "GA", "AA"))
)]
setorder(dt_cov, gt_f, px)
ymx_c <- 2.82
pb_cov <- ggplot(dt_cov, aes(x = px, y = py, colour = gt_f)) +
  annotate("rect", xmin = 113041132 - 113040975, xmax = 113041203 - 113040975,
           ymin = 0, ymax = 1.58, fill = "#FA9B99", alpha = 0.26) +
  annotate("segment", x = c(113041132, 113041203) - 113040975, xend = c(113041132, 113041203) - 113040975,
           y = 0, yend = 2.25, colour = c("#E31A1C", "#1D78B5"), linewidth = 0.34, alpha = 0.72) +
  geom_line(linewidth = 0.68) +
  annotate("text", x = 147, y = 2.48, label = "Alternative 5' splice site\nCAG|GT", hjust = 1, vjust = 0.5,
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 1.02) +
  annotate("text", x = 232, y = 2.48, label = "Canonical 5' splice site\nAAA|GT", hjust = 0, vjust = 0.5,
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 1.02) +
  scale_colour_manual(values = c("GG" = "#1D78B5", "GA" = "#FB7E00", "AA" = "#E31A1C"), name = NULL) +
  scale_x_continuous(breaks = c(25, 125, 225), labels = c("113,041.0", "113,041.1", "113,041.2"), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = c(0, 0.5, 1.0, 1.5), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 342), ylim = c(0, ymx_c), clip = "off") +
  labs(x = "Exon 1 position (kb)", y = "Relative RNA depth") +
  guides(colour = guide_legend(ncol = 1)) +
  theme_f4(5.9) +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.key.width = unit(2.1, "mm"), legend.key.height = unit(1.75, "mm"),
        legend.text = element_text(size = 5.35, face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.40, colour = "#000000"),
        axis.text.y = element_text(size = 5.40, colour = "#000000"),
        axis.title.x = element_text(size = 5.60, colour = "#000000"),
        axis.title.y = element_text(size = 5.55, colour = "#000000"),
        plot.margin = margin(0.5, 0.8, 0.3, 0.5, "mm"))

draw_4c_sashimi <- function() {
  mus <- pool_rows[tissue == "muscle"]
  draw_arc <- function(x0, x1, y0, h, col_a, lw_a) {
    grid.bezier(x = c(x0, x0, x1, x1), y = c(y0, y0 + h, y0 + h, y0), gp = gpar(col = col_a, lwd = lw_a))
  }
  sp_b <- list(list("0", "GG", 0.69), list("2", "AA", 0.28))
  for (sp in sp_b) {
    pr <- mus[grepl(paste0("^", sp[[1]]), as.character(dosage))][1]
    alt_n <- as.numeric(pr$alternative); ref_n <- as.numeric(pr$reference)
    pct_alt <- 100.0 * alt_n / (alt_n + ref_n)
    y0 <- sp[[3]]
    grid.text(sprintf("%s: %.1f%% alternative", sp[[2]], pct_alt), x = 0.01, y = y0 + 0.025, just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.35, col = "#000000"))
    grid.lines(x = c(0.28, 0.98), y = c(y0, y0), gp = gpar(col = "#94A3B8", lwd = 0.65))
    grid.rect(x = 0.335, y = y0, width = 0.10, height = 0.072, gp = gpar(fill = "#1D78B5", col = "#000000", lwd = 0.4))
    grid.rect(x = 0.420, y = y0, width = 0.065, height = 0.072, gp = gpar(fill = "#FB7E00", col = "#000000", lwd = 0.4))
    grid.rect(x = 0.675, y = y0, width = 0.135, height = 0.072, gp = gpar(fill = "#1D78B5", col = "#000000", lwd = 0.4))
    grid.rect(x = 0.910, y = y0, width = 0.10, height = 0.072, gp = gpar(fill = "#1D78B5", col = "#000000", lwd = 0.4))
    lw_alt <- 0.8 + 1.1 * (pct_alt / 45.0)
    lw_ref <- 0.8 + 1.1 * ((100 - pct_alt) / 65.0)
    draw_arc(0.452, 0.608, y0 + 0.036, 0.095, "#1D78B5", lw_ref)
    draw_arc(0.385, 0.608, y0 + 0.036, 0.175, "#E31A1C", lw_alt)
    grid.text(sprintf("\u221271 nt: %s", trimws(format(alt_n, big.mark = ","))), x = 0.495, y = y0 + 0.196, just = c("center", "bottom"),
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.35, col = "#000000"))
    grid.text(sprintf("Reference: %s", trimws(format(ref_n, big.mark = ","))), x = 0.530, y = y0 - 0.052, just = c("center", "top"),
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.35, col = "#000000"))
    grid.lines(x = c(0.662, 0.662), y = c(y0 - 0.042, y0 + 0.042), gp = gpar(col = "#E31A1C", lwd = 0.85))
    grid.lines(x = c(0.695, 0.695), y = c(y0 - 0.042, y0 + 0.042), gp = gpar(col = "#6A3D9A", lwd = 0.85))
  }
  grid.lines(x = c(0.662, 0.662), y = c(0.115, 0.225), gp = gpar(col = "#E31A1C", lwd = 0.55, alpha = 0.72))
  grid.lines(x = c(0.695, 0.695), y = c(0.115, 0.225), gp = gpar(col = "#6A3D9A", lwd = 0.58, alpha = 0.72))
  grid.text("Exon 1 (\u221271 nt)", x = 0.37, y = 0.055, gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.35, col = "#000000"))
  grid.text("Exon 2 (PTC | rs41257417)", x = 0.678, y = 0.055, gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.35, col = "#000000"))
  grid.text("Exon 3", x = 0.91, y = 0.055, gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.35, col = "#000000"))
}

save_panel_pdf("Fig4c", 93.0, 51.4, function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))
  pushViewport(viewport(x = 0.0, y = 0.495, width = 1.0, height = 0.505, just = c("left", "bottom")))
  print(pb_cov, newpage = FALSE); popViewport()
  pushViewport(viewport(x = 0.015, y = 0.0, width = 0.980, height = 0.488, just = c("left", "bottom")))
  draw_4c_sashimi(); popViewport()
})
