#!/usr/bin/env Rscript
# Figure 3c: SLC39A11 read coverage profile by genotype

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

slc_cov <- read_tsv_fast(file.path(FIG4_DATA, "SLC39A11_genotype_coverage.tsv"))

dt_cov <- copy(slc_cov[window == "donor_21nt" & genotype %in% c("CC", "CT", "TT")])
dt_cov[, `:=`(
  px = as.numeric(position_1based) - 58324900,
  py = as.numeric(relative_coverage),
  gt_f = factor(genotype, levels = c("CC", "CT", "TT"), labels = c("CC", "CT", "TT"))
)]
setorder(dt_cov, gt_f, px)
ymx_cov <- max(1.62, max(dt_cov$py, na.rm = TRUE) * 1.28)
p_slc_cov <- ggplot(dt_cov, aes(x = px, y = py, colour = gt_f)) +
  annotate("rect", xmin = 135, xmax = 155, ymin = 0, ymax = ymx_cov * 0.97, fill = "#FAF5B5", alpha = 0.65) +
  annotate("text", x = 145.0, y = ymx_cov * 0.92, label = "21 nt",
           size = 5.40 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  geom_line(linewidth = 0.68) +
  scale_colour_manual(values = c("CC" = "#748EBB", "CT" = "#F9B063", "TT" = "#CC625F"), name = NULL) +
  scale_x_continuous(breaks = c(0, 100, 200), expand = c(0.02, 0)) +
  scale_y_continuous(breaks = c(0, 0.5, 1.0, 1.5), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, ymx_cov), clip = "off") +
  labs(x = "Coding exon 5 offset (bp)", y = "Relative RNA coverage") +
  theme_f3() +
  theme(legend.position = "inside", legend.position.inside = c(0.84, 0.80),
        legend.key.height = unit(2.1, "mm"), legend.text = element_text(size = 5.40, family = "Arial", face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.40, colour = "#000000"),
        axis.text.y = element_text(size = 5.40, colour = "#000000"),
        axis.title.x = element_text(size = 5.65, colour = "#000000"), axis.title.y = element_text(size = 5.65, colour = "#000000"),
        plot.margin = margin(1.0, 0.8, 0.5, 0.5, "mm"))

save_panel_pdf("Fig3c", 42.5, 65.2, function() {
  print(p_slc_cov, newpage = FALSE)
})
