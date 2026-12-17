#!/usr/bin/env Rscript
# Figure S4b: AlphaGenome 2 bovine native 16-kb single-cell ATAC deltas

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

cells6  <- c("Type I myofiber", "Type II myofiber", "Satellite cell (MuSC)", "Muscle FAP", "Muscle endothelial", "Liver hepatocyte")
c_short <- cell_concise_lbl(cells6)
pal_div <- colorRampPalette(c("#748EBB", "#8EB4D0", "#FFFFFF", "#FCC3B4", "#CC625F"))(101)
arm_b <- read_tsv_fast(file.path(AG2_RES, "armB_bovine_native_cell_deltas.tsv"))

role_map <- c(
  SMDT1_113032731_G_C    = "SMDT1 upstream",
  SMDT1_113043067_G_A    = "SMDT1 Exon 2 sQTL",
  LAP3_37140287_T_C      = "LAP3 \u2212465 bp promoter",
  LAP3_37151618_A_G      = "LAP3 eQTL lead",
  LAP3_37159844_G_C      = "LAP3 exonQTL lead",
  LAP3_37163223_C_G      = "LAP3 Exon 11 \u221216 bp",
  LAP3_37163224_A_G      = "LAP3 Exon 11 \u221215 bp",
  LAP3_37163223_24_CA_GG = "LAP3 Exon 11 \u221216/\u221215 bp",
  LAP3_37166897_G_A      = "LAP3 skipping sQTL",
  LAP3_37168746_C_T      = "LAP3/MED28 CRE",
  LAP3_37183090_G_A      = "LAP3 stQTL lead",
  NCAPG_37326947_G_A     = "NCAPG eQTL lead"
)
vars_u <- unique(arm_b[, .(contrast_id, role)])
vars_u[, `:=`(ri = seq_len(.N), rlbl = ifelse(contrast_id %in% names(role_map), role_map[contrast_id], sub(" \\(.*", "", role)))]
dt_10c <- CJ(ri = vars_u$ri, ci = 1:6)
dt_10c[, `:=`(contrast_id = vars_u$contrast_id[ri], short_label = cells6[ci])]
dt_10c <- merge(dt_10c, arm_b[, .(contrast_id, short_label, val = as.numeric(sc_atac_lfc_501bp))],
                by = c("contrast_id", "short_label"), all.x = TRUE)
dt_10c[is.na(val), val := 0.0]
dt_10c[, fill_h := pal_div[pmin(101L, pmax(1L, as.integer(round(1 + 100 * (0.5 + 0.5 * pmin(pmax(val / 0.25, -1), 1))))))]]
dt_10c[, tcol_h := tile_text_col(fill_h, 136)]
p_s10c <- ggplot(dt_10c, aes(x = ci, y = ri)) +
  geom_tile(aes(fill = pmin(pmax(val, -0.25), 0.25)), colour = "white", linewidth = 0.40) +
  geom_text(aes(label = ifelse(abs(val) < 0.005, "0.00", fmt_minus(sprintf("%+.2f", val))),
                fontface = ifelse(abs(val) >= 0.1, "bold", "plain"),
                colour = tcol_h),
            size = 5.3 / .pt, family = "Arial") +
  scale_fill_gradientn(
    colours = pal_div, limits = c(-0.25, 0.25),
    breaks = c(-0.25, 0, 0.25),
    labels = fmt_minus(c("-0.25", "0.00", "+0.25")),
    name = "scATAC log2FC",
    guide = guide_colorbar(raster = FALSE, nbin = 64, barwidth = unit(18, "mm"), barheight = unit(2.0, "mm"),
                           title.position = "left", title.vjust = 0.8,
                           ticks.colour = "#000000", frame.colour = "#000000", frame.linewidth = 0.25)
  ) +
  scale_colour_identity() +
  scale_x_continuous(breaks = 1:6, labels = c_short, expand = c(0, 0)) +
  scale_y_reverse(breaks = vars_u$ri, labels = vars_u$rlbl, expand = c(0, 0)) +
  coord_fixed(ratio = 0.34) +
  labs(x = NULL, y = NULL) +
  theme_supp() +
  theme(legend.position = "top",
        legend.title = element_text(size = 5.3, face = "bold", colour = "#000000"),
        legend.text = element_text(size = 5.25, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"),
        axis.text.x = element_text(angle = 44, hjust = 1, size = 5.3, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.4, face = "bold", colour = "#000000"),
        panel.border = element_rect(fill = NA, colour = "#000000", linewidth = 0.35),
        plot.margin = margin(0.8, 0.8, 0.6, 1.2, "mm"))

save_panel_pdf("FigS4b", 86.0, 88.2, function() {
  print(p_s10c, newpage = FALSE)
})
