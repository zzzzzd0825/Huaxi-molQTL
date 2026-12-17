#!/usr/bin/env Rscript
# Figure 6d: Empirical Huaxi tissue PSI and constitutive exon stability curves

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig6_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig6",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig6")
  )) {
    if (file.exists(file.path(cand, "Fig6_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig6 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig6_common.R"))

ws1_emp <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws1_sample_level_phenotypes.tsv"))

dt_emp <- copy(ws1_emp)
dt_emp[, `:=`(sk = as.numeric(j_skip_7_11), i1 = as.numeric(j_inc_7_8), i2 = as.numeric(j_inc_10_11))]
dt_emp[, den := sk + 0.5 * (i1 + i2)]
dt_emp[, psi_pct := ifelse(den > 0, 100.0 * sk / den, 0.0)]
dt_emp[, tis_f := factor(ifelse(tissue == "muscle", "Muscle", "Liver"),
                         levels = c("Liver", "Muscle"))]
dt_emp[, tis_col := ifelse(tissue == "muscle", COL_BLUE, COL_CRIM)]

set.seed(2026)
p6h1 <- ggplot(dt_emp, aes(x = tis_f, y = psi_pct)) +
  geom_jitter(aes(colour = tis_col), width = 0.15, height = 0, size = 0.40, alpha = 0.40) +
  geom_violin(aes(fill = tis_col), width = 0.54, alpha = 0.16, colour = NA, trim = TRUE) +
  geom_boxplot(aes(fill = tis_col), width = 0.24, alpha = 0.35, outlier.shape = NA, colour = "#000000", linewidth = 0.35) +
  annotate("text", x = 1.50, y = 15.6, label = "9.7\u00d7 mean \u00b7 62% and 36% detected",
           hjust = 1, vjust = 0.5, size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_colour_identity() + scale_fill_identity() +
  scale_y_continuous(trans = "sqrt", breaks = c(0, 1, 4, 9, 15), expand = expansion(mult = c(0.02, 0.03))) +
  coord_flip(xlim = c(0.50, 2.50), ylim = c(0, 16.0)) +
  labs(x = NULL, y = "Exon 8-10 skipping PSI (%, sqrt)") +
  theme_f6(base_pt = 5.75) +
  theme(axis.text.y = element_text(size = 5.35, face = "bold", lineheight = 0.88, colour = "#000000"),
        axis.text.x = element_text(size = 5.35, colour = "#000000"), axis.title.x = element_text(size = 5.45, colour = "#000000"),
        plot.margin = margin(0.4, 1.0, 0.6, 0.4, "mm"))

dt_dos <- dt_emp[tissue == "muscle" & is.finite(as.numeric(dos_chr6_37166897))]
dt_dos[, dos_g := factor(as.integer(round(as.numeric(dos_chr6_37166897))),
                         levels = c(0L, 1L, 2L), labels = c("GG", "GA", "AA"))]
dt_dos[, `:=`(sq_v = as.numeric(orig_pub_sQTL), st_v = as.numeric(orig_pub_stQTL), eq_v = as.numeric(orig_pub_eQTL))]

dt_dsum3 <- rbindlist(list(
  dt_dos[is.finite(sq_v), .(m = mean(sq_v), se = sd(sq_v) / sqrt(.N), phen = "Exon 8-10 skipping"), by = dos_g],
  dt_dos[is.finite(st_v), .(m = mean(st_v), se = sd(st_v) / sqrt(.N), phen = "RNA stability"),     by = dos_g],
  dt_dos[is.finite(eq_v), .(m = mean(eq_v), se = sd(eq_v) / sqrt(.N), phen = "mRNA level"),        by = dos_g]
))
dt_dsum3[, phen_f := factor(phen, levels = c("Exon 8-10 skipping", "RNA stability", "mRNA level"))]
dt_dsum3[, x_n := as.numeric(dos_g) + ifelse(phen == "Exon 8-10 skipping", -0.10, ifelse(phen == "RNA stability", 0.0, 0.10))]

p6h2 <- ggplot(dt_dsum3, aes(x = x_n, y = m, colour = phen_f, shape = phen_f, group = phen_f)) +
  geom_hline(yintercept = 0, colour = COL_BORDER, linewidth = 0.35) +
  geom_line(linewidth = 0.70) +
  geom_linerange(aes(ymin = m - se, ymax = m + se), linewidth = 0.55) +
  geom_point(size = 1.75) +
  scale_colour_manual(values = c("Exon 8-10 skipping" = "#CC625F", "RNA stability" = "#748EBB", "mRNA level" = "#5F9856"), name = NULL) +
  scale_shape_manual(values  = c("Exon 8-10 skipping" = 16,       "RNA stability" = 17,       "mRNA level" = 15),        name = NULL) +
  scale_x_continuous(breaks = 1:3, labels = c("GG", "GA", "AA")) +
  scale_y_continuous(breaks = c(-1.0, -0.5, 0.0, 0.5, 1.0), labels = c("\u22121.0", "\u22120.5", "0", "+0.5", "+1.0")) +
  coord_cartesian(xlim = c(0.60, 3.40), ylim = c(-1.32, 1.52), expand = FALSE) +
  labs(x = "chr6:37,166,897 genotype", y = "Normalized Z\n(mean \u00b1 s.e.m.)") +
  guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
  theme_f6(base_pt = 5.75) +
  theme(legend.position = "inside", legend.position.inside = c(0.03, 0.98), legend.justification = c(0, 1),
        legend.key.size = unit(1.4, "mm"), legend.key.height = unit(2.0, "mm"),
        legend.box.margin = margin(0, 0, 0, 0, "mm"),
        legend.text = element_text(size = 5.25, face = "bold", colour = "#000000"),
        axis.title.y = element_text(lineheight = 0.90, size = 5.45, colour = "#000000"),
        axis.text.y = element_text(size = 5.35, colour = "#000000"),
        axis.text.x = element_text(size = 5.35, face = "bold", colour = "#000000"),
        axis.title.x = element_text(size = 5.45, colour = "#000000"),
        plot.margin = margin(0.4, 1.0, 0.4, 0.4, "mm"))

save_panel_pdf("Fig6d", 89.0, 59.3, function() {
  print(p6h1 + p6h2 + plot_layout(widths = c(0.49, 0.51)), newpage = FALSE)
})
