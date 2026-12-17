#!/usr/bin/env Rscript
# Figure 4i: Signed Z-scores across all seven cis-molQTL modalities at SMDT1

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

marks_dt  <- read_tsv_fast(MARKS_F)
stqtl_sig <- read_tsv_fast(file.path(ABC_INP, "muscle.stQTL.BH_significant.tsv"))
pair_430  <- read_tsv_fast(file.path(FIG5_DAT, "SMDT1_paired_genotype_values.tsv"))
grm_rows  <- read_tsv_fast(file.path(OUT_ROOT, "figure_data/fig1_architecture", "inputs", "Fig5d_SMDT1_three_model_effects.tsv"))
p2z_signed <- function(p, s) {
  pc <- pmax(pmin(as.numeric(p), 1.0), 1e-300)
  ifelse(s >= 0, 1, -1) * (-qnorm(pc / 2.0))
}

mk_57 <- marks_dt[SNP == "chr5:113043067"]
get_mk_p <- function(trk_pattern) {
  rw <- mk_57[grepl(trk_pattern, track, fixed = TRUE)][1]
  as.numeric(rw$P)
}

p430 <- copy(pair_430)
r_ds <- cor(as.numeric(p430$dosage), as.numeric(p430$alternative_donor_percent))
r_de <- cor(as.numeric(p430$dosage), as.numeric(p430$expression_normalized))
stopifnot(nrow(stqtl_sig[grepl("ENSBTAG00000009508|SMDT1", phe_id)]) == 0L)

p_m_sq  <- get_mk_p("muscle__sQTL::ENSBTAG00000009508__5_113041132")
p_m_eq  <- get_mk_p("muscle__eQTL::ENSBTAG00000009508")
p_m_exq <- get_mk_p("muscle__exonQTL::ENSBTAE00000101953")
p_m_iso <- get_mk_p("muscle__isoQTL::ENSBTAT00000012511")
p_l_eq  <- get_mk_p("liver__eQTL::ENSBTAG00000009508")
p_l_sq  <- as.numeric(grm_rows[tissue == "liver" & model_step == "Base model"]$p[1])

dt_4h_m <- data.table(
  idx  = 7:1,
  lbl  = c("sQTL (\u221271 nt)", "eQTL", "exonQTL", "isoQTL", "stQTL (exon/intron)", "apaQTL", "edQTL"),
  zv   = c(p2z_signed(p_m_sq, -1), p2z_signed(p_m_eq, -1), p2z_signed(p_m_exq, -1), p2z_signed(p_m_iso, -1), NA_real_, NA_real_, NA_real_),
  col  = c(QCOL_STROKE[["sQTL"]], QCOL_STROKE[["eQTL"]], QCOL_STROKE[["exonQTL"]], QCOL_STROKE[["isoQTL"]],
           QCOL_STROKE[["stQTL"]], QCOL_STROKE[["apaQTL"]], "#475569"),
  rtxt = c(paste0("P = ", fmt_sci_p(p_m_sq)),
           paste0("P = ", fmt_sci_p(p_m_eq)),
           paste0("P = ", fmt_sci_p(p_m_exq)),
           paste0("P = ", fmt_sci_p(p_m_iso)),
           "FDR = 0.19 (n.s.)",
           "FDR = 1.00 (n.s.)",
           "No A-to-I site"),
  rfce = c("bold", "bold", "bold", "bold", "bold", "plain", "plain")
)
dt_4h_pts <- rbind(
  dt_4h_m[!is.na(zv), .(idx, zv, col, tis = "Muscle")],
  data.table(idx = c(7, 6), zv = c(p2z_signed(p_l_sq, -1), p2z_signed(p_l_eq, -1)),
             col = c(QCOL_STROKE[["sQTL"]], QCOL_STROKE[["eQTL"]]), tis = "Liver")
)
dt_4h_pts[, tis := factor(tis, levels = c("Muscle", "Liver"))]

ph_multi <- ggplot() +
  annotate("rect", xmin = -11.4, xmax = 11.2, ymin = 2.55, ymax = 3.45, fill = "#C4E3CC", alpha = 0.24) +
  geom_vline(xintercept = 0, colour = "#64748B", linewidth = 0.34) +
  geom_segment(data = dt_4h_m[!is.na(zv)], aes(x = 0, xend = zv, y = idx, yend = idx, colour = col), linewidth = 0.85, show.legend = FALSE) +
  geom_point(data = dt_4h_pts, aes(x = zv, y = idx, shape = tis, fill = ifelse(tis == "Muscle", col, "#FFFFFF"),
                                   colour = col), size = 1.60, stroke = 0.50) +
  geom_text(data = dt_4h_m, aes(x = 0.45, y = idx, label = rtxt, fontface = rfce),
            colour = "#000000", hjust = 0, vjust = 0.5, size = 5.35 / .pt, family = "Arial", show.legend = FALSE) +
  scale_colour_identity() + scale_fill_identity() +
  scale_shape_manual(values = c("Muscle" = 21, "Liver" = 23), name = NULL) +
  scale_y_continuous(breaks = dt_4h_m$idx, labels = dt_4h_m$lbl, limits = c(0.45, 7.60), expand = c(0, 0)) +
  scale_x_continuous(limits = c(-11.4, 11.2), breaks = c(-9, -6, -3, 0),
                     labels = fmt_minus(c("-9", "-6", "-3", "0")), expand = c(0, 0)) +
  labs(x = expression(bolditalic("SMDT1") * bold(" multi-QTL Z (rs41257417 A)")), y = NULL) +
  guides(shape = guide_legend(ncol = 1, override.aes = list(fill = c("#748EBB", "#FFFFFF"), colour = "#000000", size = 1.55))) +
  theme_f4(5.9) +
  theme(legend.position = "inside", legend.position.inside = c(0.20, 0.17),
        legend.key.size = unit(1.6, "mm"), legend.key.height = unit(2.3, "mm"),
        legend.text = element_text(size = 5.40, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.35, face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.35, colour = "#000000"),
        axis.title.x = element_text(size = 5.55, colour = "#000000"),
        plot.margin = margin(0.8, 0.6, 0.4, 0.4, "mm"))

save_panel_pdf("Fig4i", 59.7, 47.9, function() {
  print(ph_multi, newpage = FALSE)
})
