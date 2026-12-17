#!/usr/bin/env Rscript
# Figure 3b: SLC39A11 genotype-stratified total and isoform abundance

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig3_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig3",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig3")
  )) {
    if (file.exists(file.path(cand, "Fig3_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig3 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig3_common.R"))

slc_ab <- read_tsv_fast(file.path(EV_SRC, "SLC39A11_genotype_abundance.tsv"))

dt_sab <- copy(slc_ab[qtl %in% c("eQTL", "isoQTL")])
dt_sab[, `:=`(d = as.integer(round(as.numeric(dosage_A1))), v = as.numeric(value))]
dt_sab <- dt_sab[d %in% 0:2 & is.finite(v)]
dt_sab[, gt_f := factor(d, levels = 0:2, labels = c("CC", "CT", "TT"))]
dt_sab[, qtl_f := factor(qtl, levels = c("eQTL", "isoQTL"), labels = c("eQTL", "isoQTL"))]
p_slc_abund <- ggplot(dt_sab, aes(x = gt_f, y = v, fill = qtl_f)) +
  geom_hline(yintercept = 0, linetype = "solid", colour = "#CBD5E1", linewidth = 0.30) +
  geom_boxplot(width = 0.60, position = position_dodge(0.70), outlier.size = 0.40, outlier.alpha = 0.40,
               colour = "#000000", linewidth = 0.30) +
  annotate("text", x = 3.45, y = -3.15, label = "n = 430", hjust = 1, vjust = 0,
           size = 5.20 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c("eQTL" = "#CC625F", "isoQTL" = "#D2AD50"), name = NULL) +
  scale_y_continuous(breaks = c(-2, 0, 2), labels = c("\u22122", "0", "2"), expand = c(0, 0)) +
  coord_cartesian(ylim = c(-3.45, 4.60), clip = "off") +
  labs(x = "SLC39A11 rs380628995", y = "Normalized expression (SD)") +
  guides(fill = guide_legend(nrow = 1)) +
  theme_f3() +
  theme(legend.position = "inside", legend.position.inside = c(0.50, 0.945),
        legend.key.size = unit(1.90, "mm"), legend.text = element_text(size = 5.40, family = "Arial", face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.40, colour = "#000000"),
        axis.text.y = element_text(size = 5.40, colour = "#000000"),
        axis.title.x = element_text(size = 5.65, colour = "#000000"), axis.title.y = element_text(size = 5.50, colour = "#000000"),
        plot.margin = margin(1.0, 0.8, 0.5, 0.5, "mm"))

save_panel_pdf("Fig3b", 42.1, 65.2, function() {
  print(p_slc_abund, newpage = FALSE)
})
