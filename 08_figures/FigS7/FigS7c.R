#!/usr/bin/env Rscript
# Figure S7c: BTA6 trait-by-modality colocalization heatmap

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

coloc <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws3_unified_coloc_results.tsv"))

full_c <- coloc[window == "Full_1Mb", .(
  sh4 = suppressWarnings(max(as.numeric(susie_H4_1e5), na.rm = TRUE)),
  ah4 = suppressWarnings(max(as.numeric(abf_H4_1e5), na.rm = TRUE))
), by = .(trait1, trait2)]

feats_c <- c("muscle_LAP3_Orig_stQTL", "muscle_LAP3_Constit10_All12_stQTL_ge10", "muscle_LAP3_BAM_317skip_PSI",
             "muscle_LAP3_sQTL_37151070_37163239", "muscle_LAP3_exonQTL_E6_constit", "muscle_LAP3_Orig_eQTL")
feat_l  <- c("stQTL", "Constitutive 10 exons", "317 nt skip", "sQTL (Exons 7\u201311)", "Exon 6", "eQTL")
traits_c <- c("spleenweight", "boneweight", "knuckle", "hind_shin", "carcass_length", "heartweight", "hind_leg_length")
grid_c <- CJ(ri = 1:7, ci = 1:6)
grid_c[, pp := vapply(seq_len(.N), function(idx) {
  h <- full_c[trait1 == traits_c[grid_c$ri[idx]] & trait2 == feats_c[grid_c$ci[idx]]]
  if (!nrow(h)) return(0.0)
  mx <- suppressWarnings(max(c(h$sh4[1], h$ah4[1]), na.rm = TRUE))
  if (is.finite(mx)) mx else 0.0
}, numeric(1))]
pal_c <- colorRampPalette(c("#FFFFFF", "#FCECCA", "#FCC3B4", "#F07874", "#CC625F"))(101)
grid_c[, fill_h := pal_c[pmin(101L, pmax(1L, as.integer(round(1 + 100 * pmin(pp, 1.0)))))]]
grid_c[, tcol_h := tile_text_col(fill_h, 136)]
p_s8c <- ggplot(grid_c, aes(x = ci, y = ri)) +
  geom_tile(aes(fill = pmin(pp, 1.0)), colour = "white", linewidth = 0.40) +
  geom_text(aes(label = sprintf("%.2f", pp), colour = tcol_h),
            size = 5.4 / .pt, fontface = "bold", family = "Arial") +
  scale_fill_gradientn(
    colours = pal_c, limits = c(0, 1), breaks = c(0, 0.5, 1),
    labels = c("0.0", "0.5", "1.0"), name = "Max PP.H4",
    guide = guide_colorbar(raster = FALSE, nbin = 64, barwidth = unit(18, "mm"), barheight = unit(2.0, "mm"),
                           title.position = "left", title.vjust = 0.8,
                           ticks.colour = "#000000", frame.colour = "#000000", frame.linewidth = 0.25)
  ) +
  scale_colour_identity() +
  scale_x_continuous(breaks = 1:6, labels = feat_l, expand = c(0, 0)) +
  scale_y_reverse(breaks = 1:7, labels = pretty_trait_full(traits_c), expand = c(0, 0)) +
  coord_fixed(ratio = 1.0) +
  labs(x = NULL, y = NULL) +
  theme_supp() +
  theme(legend.position = "top",
        legend.title = element_text(size = 5.4, face = "bold", colour = "#000000"),
        legend.text = element_text(size = 5.3, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"),
        axis.text.x = element_text(angle = 48, hjust = 1, size = 5.4, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.4, face = "bold", colour = "#000000"),
        panel.border = element_rect(fill = NA, colour = "#000000", linewidth = 0.35),
        plot.margin = margin(0.8, 0.6, 0.6, 0.8, "mm"))

save_panel_pdf("FigS7c", 75.0, 73.1, function() {
  print(p_s8c, newpage = FALSE)
})
