#!/usr/bin/env Rscript
# Figure 5g: LAP3 GRM-REML conditional stability and splicing models

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig5_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig5",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig5")
  )) {
    if (file.exists(file.path(cand, "Fig5_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig5 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig5_common.R"))

norm_sq <- read_tsv_fast(file.path(SKIP_DIR, "LAP3_normalized_feature_models.tsv"))[
  tissue == "muscle" & variant_id == "chr6:37183090" & model == "Covariates + GRM" &
    phenotype_id == "sQTL|ENSBTAG00000005989__6_37151070_37163239_clu_36673_+"
][1]
ws1 <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws1_stqtl_iqtl_reml_models.tsv"))[variant_id == "chr6:37183090"]
st_pick <- data.table(
  phenotype = c("07_Orig_Published_eQTL", "03_Constit10Exon_over_All12Intron_INT_ge10",
                "06_REMBRANDTS_Resid_Constit10Exon_given_UnsplConstit8Intron",
                "09_Constit10Exon_CPM"),
  covariate_set = c("joint_cov_plus_depth", "stQTL_cov_plus_depth",
                    "stQTL_cov_plus_depth", "joint_cov_plus_depth"),
  slbl = c("Total mRNA levels", "Constitutive 10-exon stability",
           "REMBRANDTS RNA stability", "Mature constitutive exon RNA"),
  idx  = 4:1
)
dt_5g_6 <- merge(ws1[tissue %in% c("muscle", "liver")], st_pick, by = c("phenotype", "covariate_set"))
dt_5g_6[, `:=`(
  b = as.numeric(beta), lo = as.numeric(ci_low), hi = as.numeric(ci_high), pval = as.numeric(p),
  tis_f = factor(ifelse(tissue == "muscle", "Muscle", "Liver"), levels = c("Muscle", "Liver")),
  yy = idx + ifelse(tissue == "muscle", 0.16, -0.16),
  pfill = ifelse(tissue == "muscle", COL_BLUE, "#FFFFFF")
)]
dt_5g_r7 <- data.table(
  tissue = "muscle", idx = 5L, yy = 5.0,
  tis_f = factor("Muscle", levels = c("Muscle", "Liver")),
  b = as.numeric(norm_sq$beta), lo = as.numeric(norm_sq$ci_low), hi = as.numeric(norm_sq$ci_high),
  pval = as.numeric(norm_sq$p), pfill = COL_CRIM
)
dt_5g_m <- rbind(dt_5g_r7[, .(idx, b, pval)], dt_5g_6[tissue == "muscle", .(idx, b, pval)])
dt_5g_m[, `:=`(
  blbl = ifelse(b < 0, paste0("\u2212", sprintf("%.2f", abs(b))), sprintf("+%.2f", b)),
  plbl = vapply(pval, fmt_p, character(1))
)]

p5g_reml <- ggplot(dt_5g_6, aes(y = yy, colour = tis_f, shape = tis_f)) +
  annotate("rect", xmin = -0.82, xmax = 1.38, ymin = 4.55, ymax = 5.45, fill = "#FEE2E2", alpha = 0.45) +
  annotate("rect", xmin = -0.82, xmax = 1.38, ymin = 0.55, ymax = 4.45, fill = "#EFF6FF", alpha = 0.42) +
  geom_vline(xintercept = 0, linetype = "solid", colour = "#94A3B8", linewidth = 0.38) +
  annotate("segment", x = -0.82, xend = 0.65, y = 0.45, yend = 0.45, colour = COL_BLK, linewidth = 0.35) +
  geom_segment(aes(x = lo, xend = hi, y = yy, yend = yy), linewidth = 0.70, show.legend = FALSE) +
  geom_point(aes(x = b, fill = pfill), size = 1.72, stroke = 0.46) +
  geom_segment(data = dt_5g_r7, aes(x = lo, xend = hi, y = yy, yend = yy),
               colour = COL_CRIM, linewidth = 0.78, inherit.aes = FALSE) +
  geom_point(data = dt_5g_r7, aes(x = b, y = yy),
             shape = 21L, fill = COL_CRIM, colour = COL_CRIM, size = 1.82, stroke = 0.46, inherit.aes = FALSE) +
  annotate("text", x = 0.78, y = 5.56, label = "Muscle \u03b2", hjust = 0.5, vjust = 0,
           size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = COL_BLK) +
  annotate("text", x = 1.18, y = 5.56, label = "P value", hjust = 0.5, vjust = 0,
           size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = COL_BLK) +
  geom_text(data = dt_5g_m, aes(x = 0.78, y = idx, label = blbl),
            colour = COL_BLK, inherit.aes = FALSE, hjust = 0.5, vjust = 0.5, size = 5.30 / .pt,
            fontface = "bold", family = "Arial") +
  geom_text(data = dt_5g_m, aes(x = 1.18, y = idx, label = plbl),
            colour = COL_BLK, inherit.aes = FALSE, hjust = 0.5, vjust = 0.5, size = 5.30 / .pt,
            fontface = "plain", family = "Arial") +
  scale_colour_manual(values = c("Muscle" = COL_BLUE, "Liver" = COL_TERRA), name = NULL) +
  scale_shape_manual(values = c("Muscle" = 21L, "Liver" = 22L), name = NULL) +
  scale_fill_identity() +
  scale_y_continuous(breaks = 5:1, labels = c("E7-E11 skipping (\u0394E8-10)", st_pick$slbl), expand = c(0, 0)) +
  scale_x_continuous(breaks = c(-0.6, -0.3, 0.0, 0.3, 0.6), expand = c(0, 0)) +
  coord_cartesian(xlim = c(-0.82, 1.38), ylim = c(0.45, 5.98), expand = FALSE, clip = "off") +
  labs(title = NULL, x = "Restricted maximum likelihood \u03b2 \u00b1 95% CI, chr6:37,183,090 G>A", y = NULL) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(fill = c(COL_BLUE, "#FFFFFF"), size = 1.8))) +
  theme_f5(base_pt = 5.75) +
  theme(legend.position = "inside", legend.position.inside = c(0.14, 0.24),
        legend.key.size = unit(1.7, "mm"), legend.key.height = unit(2.3, "mm"),
        legend.text = element_text(size = 5.35, face = "bold", colour = COL_BLK),
        axis.line.x = element_blank(),
        axis.title.x = element_text(hjust = 0.25, size = 5.45, face = "bold", colour = COL_BLK),
        axis.text.y = element_text(size = 5.35, face = "bold", colour = COL_BLK),
        axis.text.x = element_text(size = 5.35, colour = COL_BLK),
        plot.margin = margin(0.4, 0.8, 0.4, 0.4, "mm"))

save_panel_pdf("Fig5g", 105.0, 35.6, function() {
  print(p5g_reml, newpage = FALSE)
})
