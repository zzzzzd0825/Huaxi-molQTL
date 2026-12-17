#!/usr/bin/env Rscript
# Figure 4h: AlphaFold 3 EMRE-MCU interaction confidence across seeds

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

af3_rows <- read_tsv_fast(file.path(SM_AF3, "model_metrics.tsv"))

dt_af3 <- copy(af3_rows)
dt_af3[, `:=`(
  grp_f  = factor(group, levels = c("reference", "skip", "shuffle"),
                  labels = c("Reference (107 aa)", "Alternative (60 aa)", "Shuffle")),
  seed_f = factor(seed, levels = c(31, 77, 109), labels = c("Seed 31", "Seed 77", "Seed 109")),
  v      = as.numeric(mcu_peptide_pair_iptm_mean)
)]
af3_med <- dt_af3[, .(med = median(v), mx = max(v)), by = grp_f]

set.seed(42L)
pg_af3 <- ggplot(dt_af3, aes(x = grp_f, y = v)) +
  geom_boxplot(aes(fill = grp_f, colour = grp_f), width = 0.46, outlier.shape = NA, alpha = 0.30,
               linewidth = 0.42, show.legend = FALSE) +
  geom_jitter(aes(shape = seed_f, colour = grp_f), fill = "#FFFFFF", width = 0.14, size = 1.25, stroke = 0.45) +
  geom_text(data = af3_med, aes(x = grp_f, y = mx + 0.032, label = sprintf("%.3f", med)),
            colour = "#000000", vjust = 0, size = 5.35 / .pt, fontface = "bold", family = "Arial", show.legend = FALSE) +
  scale_fill_manual(values   = c("Reference (107 aa)" = "#1D78B5", "Alternative (60 aa)" = "#E31A1C", "Shuffle" = "#94A3B8")) +
  scale_colour_manual(values = c("Reference (107 aa)" = "#1D78B5", "Alternative (60 aa)" = "#E31A1C", "Shuffle" = "#475569"), guide = "none") +
  scale_shape_manual(values  = c("Seed 31" = 21, "Seed 77" = 22, "Seed 109" = 24), name = NULL) +
  scale_y_continuous(breaks = c(0, 0.2, 0.4, 0.6), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0.08, 0.68), clip = "off") +
  labs(x = "AlphaFold 3 complex", y = "Peptide\u2013MCU chain-pair ipTM") +
  guides(fill = "none", shape = guide_legend(ncol = 1, override.aes = list(fill = "#FFFFFF", colour = "#000000", size = 1.45))) +
  theme_f4(5.9) +
  theme(legend.position = "inside", legend.position.inside = c(0.82, 0.84),
        legend.key.size = unit(1.5, "mm"), legend.key.height = unit(2.1, "mm"),
        legend.text = element_text(size = 5.30, face = "bold", colour = "#000000"),
        axis.text.x = element_text(angle = 32, hjust = 1, vjust = 1, size = 5.35, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.35, colour = "#000000"),
        axis.title.x = element_text(size = 5.50, colour = "#000000"),
        axis.title.y = element_text(size = 5.55, colour = "#000000"),
        plot.margin = margin(0.7, 0.6, 0.4, 0.3, "mm"))

save_panel_pdf("Fig4h", 40.6, 52.4, function() {
  print(pg_af3, newpage = FALSE)
})
