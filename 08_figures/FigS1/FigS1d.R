#!/usr/bin/env Rscript
# Figure S1d: Between-modality phenotype correlation matrix

resolve_common_dir <- function() {
  if (exists("COMMON_DIR", inherits = TRUE) && dir.exists(get("COMMON_DIR", inherits = TRUE))) {
    return(get("COMMON_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    for (cand in c(file.path(script_dir, "..", "common"), script_dir)) {
      if (file.exists(file.path(cand, "style_common.R"))) {
        return(normalizePath(cand, winslash = "/", mustWork = FALSE))
      }
    }
  }
  for (cand in c(
    "08_figures/common",
    "../common",
    "common",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "common")
  )) {
    if (file.exists(file.path(cand, "style_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/common directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
COMMON_DIR <- resolve_common_dir()
source(file.path(COMMON_DIR, "supp_common.R"))

cor_rows <- read_tsv_fast(file.path(OUT_ROOT, "figure_data/rna_classes", "source_data", "class_correlations.tsv"))

cor_sub <- cor_rows[mode == "joint_10rna_pc"]
grid_e <- CJ(i = 1:7, j = 1:7)
grid_e[, `:=`(qa = QLEV[i], qb = QLEV[j])]
grid_e[, val := vapply(seq_len(.N), function(idx) {
  ii <- grid_e$i[idx]; jj <- grid_e$j[idx]; a <- grid_e$qa[idx]; b <- grid_e$qb[idx]
  if (ii == jj) return(1.0)
  tk <- if (ii < jj) "liver" else "muscle"
  h <- cor_sub[tolower(tissue) == tk & ((class_a == a & class_b == b) | (class_a == b & class_b == a))]
  if (nrow(h)) as.numeric(h$median_abs_rho[1]) else 0.0
}, numeric(1))]
pal_e <- colorRampPalette(c("#FFFFFF", "#FCECCA", "#FCC3B4", "#F07874", "#CC625F"))(101)
p_s1e <- ggplot(grid_e, aes(x = j, y = i)) +
  geom_tile(data = grid_e[i != j], aes(fill = val), colour = "white", linewidth = 0.40) +
  geom_tile(data = grid_e[i == j], fill = "#E2E8F0", colour = "white", linewidth = 0.40) +
  geom_text(aes(label = ifelse(i == j, "", sprintf("%.2f", val)),
                colour = ifelse(i != j & val >= 0.72, "white", "#000000")),
            size = 5.6 / .pt, fontface = "bold", family = "Arial") +
  scale_fill_gradientn(
    colours = pal_e, limits = c(0, 1), breaks = c(0, 0.5, 1),
    labels = c("0.0", "0.5", "1.0"), name = "|Spearman \u03c1|",
    guide = guide_colorbar(raster = FALSE, nbin = 64, barwidth = unit(20, "mm"), barheight = unit(2.0, "mm"),
                           title.position = "left", title.vjust = 0.8,
                           ticks.colour = "#000000", frame.colour = "#000000", frame.linewidth = 0.25)
  ) +
  scale_colour_identity() +
  scale_x_continuous(breaks = 1:7, labels = map_phen(QLEV), expand = c(0, 0)) +
  scale_y_reverse(breaks = 1:7, labels = map_phen(QLEV), expand = c(0, 0)) +
  coord_fixed(ratio = 1.0) +
  labs(x = "Upper: Liver | Lower: Muscle", y = NULL) +
  theme_supp() +
  theme(legend.position = "top",
        legend.title = element_text(size = 5.4, face = "bold", colour = "#000000"),
        legend.text = element_text(size = 5.3, colour = "#000000"),
        legend.margin = margin(b = -1.2, unit = "mm"),
        axis.text.x = element_text(angle = 40, hjust = 1, size = 5.8, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.8, face = "bold", colour = "#000000"),
        axis.title.x = element_text(size = 6.2, colour = "#000000", margin = margin(t = 1.0, unit = "mm")),
        panel.border = element_rect(fill = NA, colour = "#000000", linewidth = 0.40),
        axis.line = element_blank(), axis.ticks = element_blank(),
        plot.margin = margin(1.2, 1.2, 1.0, 1.2, "mm"))

save_panel_pdf("FigS1d", 83.3, 66.2, function() {
  print(p_s1e, newpage = FALSE)
})
