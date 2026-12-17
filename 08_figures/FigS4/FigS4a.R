#!/usr/bin/env Rscript
# Figure S4a: AlphaGenome 2 1-Mb human ortholog single-cell RNA scores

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

arm_a <- read_tsv_fast(file.path(AG2_RES, "armA_focal_gene_cell_scores.tsv"))

cells6  <- c("Type I myofiber", "Type II myofiber", "Satellite cell (MuSC)", "Muscle FAP", "Muscle endothelial", "Liver hepatocyte")
c_short <- cell_concise_lbl(cells6)

a_sub <- arm_a[output_type == "SC_GENE_EXPRESSION" & grepl("GeneMaskLFCScorer", variant_scorer) & focal_target == candidate_gene & short_label %in% cells6]
loci_u <- unique(a_sub[, .(candidate_gene, cow_site)])[1:min(7L, .N)]
loci_u[, `:=`(ri = seq_len(.N), rlbl = sprintf("%s (%s)", candidate_gene, sub("^chr", "", cow_site)))]
dt_10a <- CJ(ri = loci_u$ri, ci = 1:6)
dt_10a[, `:=`(candidate_gene = loci_u$candidate_gene[ri], cow_site = loci_u$cow_site[ri], short_label = cells6[ci])]
dt_10a <- merge(dt_10a, a_sub[, .(candidate_gene, cow_site, short_label, val = as.numeric(mean_cattle_signed_raw_score))],
                by = c("candidate_gene", "cow_site", "short_label"), all.x = TRUE)
dt_10a[is.na(val), val := 0.0]
vm_a <- max(c(abs(dt_10a$val), 0.015))
pal_div <- colorRampPalette(c("#748EBB", "#8EB4D0", "#FFFFFF", "#FCC3B4", "#CC625F"))(101)
dt_10a[, fill_h := pal_div[pmin(101L, pmax(1L, as.integer(round(1 + 100 * (0.5 + 0.5 * val / vm_a)))))]]
dt_10a[, tcol_h := tile_text_col(fill_h, 136)]
p_s10a <- ggplot(dt_10a, aes(x = ci, y = ri)) +
  geom_tile(aes(fill = pmin(pmax(val, -vm_a), vm_a)), colour = "white", linewidth = 0.40) +
  geom_text(aes(label = ifelse(abs(val) < 0.0005, "0.000", fmt_minus(sprintf("%+.3f", val))),
                colour = tcol_h),
            size = 5.3 / .pt, fontface = "bold", family = "Arial") +
  scale_fill_gradientn(
    colours = pal_div, limits = c(-vm_a, vm_a),
    breaks = c(-vm_a, 0, vm_a),
    labels = fmt_minus(c(sprintf("-%.2f", vm_a), "0.00", sprintf("+%.2f", vm_a))),
    name = "scRNA log2FC",
    guide = guide_colorbar(raster = FALSE, nbin = 64, barwidth = unit(18, "mm"), barheight = unit(2.0, "mm"),
                           title.position = "left", title.vjust = 0.8,
                           ticks.colour = "#000000", frame.colour = "#000000", frame.linewidth = 0.25)
  ) +
  scale_colour_identity() +
  scale_x_continuous(breaks = 1:6, labels = c_short, expand = c(0, 0)) +
  scale_y_reverse(breaks = loci_u$ri, labels = loci_u$rlbl, expand = c(0, 0)) +
  coord_fixed(ratio = 0.42) +
  labs(x = NULL, y = NULL) +
  theme_supp() +
  theme(legend.position = "top",
        legend.title = element_text(size = 5.3, face = "bold", colour = "#000000"),
        legend.text = element_text(size = 5.25, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"),
        axis.text.x = element_text(angle = 44, hjust = 1, size = 5.3, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.4, face = "bold", colour = "#000000"),
        panel.border = element_rect(fill = NA, colour = "#000000", linewidth = 0.35),
        plot.margin = margin(1.0, 0.8, 0.6, 1.2, "mm"))

save_panel_pdf("FigS4a", 86.9, 88.2, function() {
  print(p_s10a, newpage = FALSE)
})
