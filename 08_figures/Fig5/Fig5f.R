#!/usr/bin/env Rscript
# Figure 5f: LAP3 exon 8-10 skipping PSI and WASP2 allelic splicing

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

obs_m <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws1_sample_level_phenotypes.tsv"))[
  tissue == "muscle" & is.finite(as.numeric(dos_chr6_37166897))
]
obs_m[, `:=`(
  sk  = as.numeric(j_skip_7_11),
  i1  = as.numeric(j_inc_7_8),
  i2  = as.numeric(j_inc_10_11),
  dos = as.integer(round(as.numeric(dos_chr6_37166897)))
)]
obs_m[, den := sk + 0.5 * (i1 + i2)]
obs_m[, psi_pct := ifelse(den > 0, 100.0 * sk / den, 0.0)]
obs_m[, gt_f := factor(ifelse(dos == 0L, "GG", ifelse(dos == 1L, "GA", "AA")), levels = c("GG", "GA", "AA"))]
obs_m[, y_sq := sqrt(psi_pct)]
gt_stat <- obs_m[, .(
  n        = .N,
  mean_y   = sqrt(mean(psi_pct, na.rm = TRUE)),
  pool_psi = 100.0 * sum(sk, na.rm = TRUE) / sum(den, na.rm = TRUE)
), by = gt_f]
gt_stat[, lbl_top := sprintf("%.2f%%\n(n = %d)", pool_psi, n)]
gt_stat[, gcol := c("GG" = COL_CRIM, "GA" = COL_TERRA, "AA" = "#748EBB")[as.character(gt_f)]]
obs_m[, gcol := c("GG" = COL_CRIM, "GA" = COL_TERRA, "AA" = "#748EBB")[as.character(gt_f)]]

setorder(obs_m, gt_f, y_sq, sample_id)
obs_m[, jx := as.numeric(gt_f) + 0.19 * (((seq_len(.N) * 37L) %% 19L) / 9 - 1), by = gt_f]

p5f_gt <- ggplot() +
  geom_point(data = obs_m, aes(x = jx, y = y_sq), shape = 21, size = 0.80,
             fill = "#FFFFFF", colour = "#64748B", stroke = 0.25, alpha = 0.62) +
  geom_boxplot(data = obs_m, aes(x = as.numeric(gt_f), y = y_sq, group = gt_f, fill = gcol),
               width = 0.34, alpha = 0.38, outlier.shape = NA, colour = COL_BLK, linewidth = 0.38) +
  geom_point(data = gt_stat, aes(x = as.numeric(gt_f), y = mean_y, fill = gcol),
             shape = 23, size = 1.85, colour = COL_BLK, stroke = 0.42) +
  geom_text(data = gt_stat, aes(x = as.numeric(gt_f), y = sqrt(16.6), label = lbl_top),
            colour = COL_BLK, vjust = 0, lineheight = 0.95, size = 5.25 / .pt, fontface = "bold", family = "Arial") +
  scale_fill_identity() +
  scale_x_continuous(breaks = 1:3, labels = c("GG", "GA", "AA"), expand = c(0, 0)) +
  scale_y_continuous(breaks = sqrt(c(0, 1, 4, 9, 16)), labels = c("0", "1", "4", "9", "16")) +
  coord_cartesian(xlim = c(0.42, 3.58), ylim = c(-0.08, sqrt(24.5)), expand = FALSE, clip = "off") +
  labs(x = NULL, y = "E7-E11 skipping PSI (%, square root)") +
  theme_f5(base_pt = 5.75) +
  theme(axis.text.x = element_text(size = 5.40, face = "bold", colour = COL_BLK),
        axis.text.y = element_text(size = 5.45, colour = COL_BLK),
        axis.title.y = element_text(size = 5.45, colour = COL_BLK),
        plot.margin = margin(1.2, 1.0, 2.4, 0.8, "mm"))

conc_libs <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws2_dna_rna_concordance_audit.tsv"))[
  tissue == "muscle" & concordance_status == "RNA_concordant_het", lib
]
ws2_tab <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws2_per_sample_haplotype_counts.tsv"))[
  tissue == "muscle" & mode == "wasp2_ss" & anchor_pos == 37166897 & anchor_zyg == "het" & lib %in% conc_libs
]
ws2_tab[, `:=`(
  sa = as.integer(skip_E7_E11_alt), sr = as.integer(skip_E7_E11_ref),
  ca = as.integer(cassette_inc_any_alt), cr = as.integer(cassette_inc_any_ref)
)]
ws2_inf <- ws2_tab[(sa + sr) > 0 & (sa + ca) > 0 & (sr + cr) > 0]
stopifnot(nrow(ws2_inf) == 36L)
ws2_inf[, `:=`(
  pct_ref = 100 * sr / (sr + cr),
  pct_alt = 100 * sa / (sa + ca)
)]
ws2_inf[, `:=`(y_ref = sqrt(pct_ref), y_alt = sqrt(pct_alt),
               lcol = ifelse(pct_alt < pct_ref, "#CC625F", COL_MUTE))]
ws2_sum <- jsonlite::fromJSON(file.path(LAP3_BASE, "tables", "ws2_summary.json"))$power_2A_37166897$muscle
ws2_m <- data.table(x = c(1, 2), y = c(sqrt(mean(ws2_inf$pct_ref)), sqrt(mean(ws2_inf$pct_alt))),
                    fill_c = c("#CC625F", "#748EBB"))

p5f_wasp <- ggplot() +
  geom_segment(data = ws2_inf, aes(x = 1.05, xend = 1.95, y = y_ref, yend = y_alt, colour = lcol),
               linewidth = 0.36, alpha = 0.58) +
  geom_point(data = ws2_inf, aes(x = 1.04, y = y_ref), shape = 21, size = 1.05, fill = "#FFFFFF", colour = COL_BLK, stroke = 0.28) +
  geom_point(data = ws2_inf, aes(x = 1.96, y = y_alt), shape = 21, size = 1.05, fill = "#FFFFFF", colour = COL_BLK, stroke = 0.28) +
  geom_line(data = ws2_m, aes(x = x, y = y), colour = COL_BLK, linewidth = 0.80) +
  geom_point(data = ws2_m, aes(x = x, y = y, fill = fill_c), shape = 23, size = 1.90, colour = COL_BLK, stroke = 0.42) +
  annotate("text", x = 1.5, y = sqrt(17.5),
           label = sprintf("OR = %.2f (n = 36)\nP = %s", ws2_sum$cmh_or, fmt_p(ws2_sum$cmh_p)),
           hjust = 0.5, vjust = 0, lineheight = 0.95, size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = COL_BLK) +
  scale_colour_identity() + scale_fill_identity() +
  scale_x_continuous(breaks = c(1, 2), labels = c("Reference\nG allele", "Alternate\nA allele"), expand = c(0, 0)) +
  scale_y_continuous(breaks = sqrt(c(0, 1, 4, 9, 16)), labels = c("0", "1", "4", "9", "16")) +
  coord_cartesian(xlim = c(0.62, 2.38), ylim = c(-0.08, sqrt(24.5)), expand = FALSE, clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_f5(base_pt = 5.75) +
  theme(axis.text.x = element_text(size = 5.35, face = "bold", lineheight = 0.95, colour = COL_BLK),
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        plot.margin = margin(1.2, 0.8, 2.4, 0.4, "mm"))

draw_5f <- function() {
  pushViewport(viewport(x = 0.0, y = 0.05, width = 0.54, height = 0.95, just = c("left", "bottom")))
  print(p5f_gt, newpage = FALSE); popViewport()
  pushViewport(viewport(x = 0.54, y = 0.05, width = 0.46, height = 0.95, just = c("left", "bottom")))
  print(p5f_wasp, newpage = FALSE); popViewport()
  grid.text("Genotype and allelic dosage at chr6:37,166,897 G>A", x = 0.52, y = 0.006, just = c("center", "bottom"),
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.45, col = COL_BLK))
}

save_panel_pdf("Fig5f", 88.9, 36.1, function() {
  grid.newpage(); grid.rect(gp = gpar(fill = "#FFFFFF", col = NA)); draw_5f()
})
