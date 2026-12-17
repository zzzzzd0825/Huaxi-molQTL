#!/usr/bin/env Rscript
# Figure S2e: Paired |beta| before vs after gene expression adjustment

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

pair_r <- read_tsv_fast(file.path(PAL_DIR, "effect_sizes", "paired_effect_sizes.tsv.gz"))

dt_p <- pair_r[tolower(estimated_pair) %in% c("true", "1", "t")]
dt_p[, `:=`(xb = pmin(abs(as.numeric(beta_before)), 2.199), ya = pmin(abs(as.numeric(beta_after)), 2.199),
            q_clean = map_qdisp(qtl),
            rat = suppressWarnings(as.numeric(absolute_beta_ratio)),
            rat_ok = tolower(ratio_eligible) %in% c("true", "1", "t"))]
dt_p <- dt_p[is.finite(xb) & is.finite(ya)]
n_pt  <- nrow(dt_p[q_clean %in% c("sQTL", "stQTL", "apaQTL", "edQTL")])
n_ei  <- nrow(dt_p[q_clean %in% c("exonQTL", "isoQTL")])
m_pt  <- median(dt_p[rat_ok & q_clean %in% c("sQTL", "stQTL", "apaQTL", "edQTL")]$rat, na.rm = TRUE)
m_ei  <- median(dt_p[rat_ok & q_clean %in% c("exonQTL", "isoQTL")]$rat, na.rm = TRUE)
brks <- seq(0, 2.2, length.out = 33)
dt_p[, `:=`(ix = findInterval(xb, brks, rightmost.closed = TRUE), iy = findInterval(ya, brks, rightmost.closed = TRUE))]
bins_e <- dt_p[, .(cnt = .N), by = .(ix, iy)]
hmx <- log10(max(bins_e$cnt) + 1)
pal_g <- colorRampPalette(c("#FFFFFF", "#FCECCA", "#FCC3B4", "#F07874", "#CC625F"))(101)
bins_e[, `:=`(x0 = brks[ix], x1 = brks[ix + 1], y0 = brks[iy], y1 = brks[iy + 1], lv = log10(cnt + 1))]
p_s3e <- ggplot(bins_e) +
  geom_rect(aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = lv), colour = NA) +
  geom_abline(slope = 1, intercept = 0, colour = "#000000", linewidth = 0.52) +
  annotate("text", x = 0.08, y = 2.12,
           label = sprintf("Post-transcr.: %s (med. %.2f)\nexon/isoQTL: %s (med. %.2f)",
                           trimws(format(n_pt, big.mark = ",")), m_pt,
                           trimws(format(n_ei, big.mark = ",")), m_ei),
           hjust = 0, vjust = 1, lineheight = 0.90, size = 5.3 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_gradientn(
    colours = pal_g, limits = c(0, hmx),
    breaks = c(0, 1, 2), labels = c("1", "10", "100"),
    name = "Pairs/bin",
    guide = guide_colorbar(raster = FALSE, nbin = 64, barwidth = unit(18, "mm"), barheight = unit(2.0, "mm"),
                           title.position = "left", title.vjust = 0.8,
                           ticks.colour = "#000000", frame.colour = "#000000", frame.linewidth = 0.25)
  ) +
  scale_x_continuous(limits = c(0, 2.2), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 2.2), expand = c(0, 0)) +
  coord_fixed(ratio = 1.0) +
  labs(x = "Unadjusted |\u03b2|", y = "Adjusted |\u03b2|") +
  theme_supp() +
  theme(legend.position = "top",
        legend.title = element_text(size = 5.4, face = "bold", colour = "#000000"),
        legend.text = element_text(size = 5.3, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"),
        plot.margin = margin(1.2, 1.5, 1.2, 1.2, "mm"))

save_panel_pdf("FigS2e", 76.9, 77.8, function() {
  print(p_s3e, newpage = FALSE)
})
