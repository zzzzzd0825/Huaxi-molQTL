#!/usr/bin/env Rscript
# Figure 3d: SLC39A11 transcript isoform composition by genotype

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

slc_tx <- read_tsv_fast(file.path(FIG4_DATA, "SLC39A11_transcript_quantification.tsv"))

dt_iso <- slc_tx[genotype %in% c("CC", "CT", "TT") & transcript_name %in% c("SLC39A11-202", "SLC39A11-201", "SLC39A11-203"),
                 .(pct = mean(as.numeric(within_gene_usage_percent), na.rm = TRUE)),
                 by = .(genotype, transcript_name)]
dt_iso[, gt_f := factor(genotype, levels = c("CC", "CT", "TT"), labels = c("CC", "CT", "TT"))]
dt_iso[, tx_f := factor(transcript_name, levels = c("SLC39A11-203", "SLC39A11-201", "SLC39A11-202"))]
p_slc_iso <- ggplot(dt_iso, aes(x = gt_f, y = pct, fill = tx_f)) +
  geom_col(width = 0.64, colour = "#000000", linewidth = 0.24) +
  geom_text(data = dt_iso[tx_f == "SLC39A11-202"], aes(y = pct * 0.50, label = sprintf("%.1f%%", pct)),
            size = 5.40 / .pt, fontface = "bold", family = "Arial", colour = "#000000", show.legend = FALSE) +
  geom_text(data = dt_iso[tx_f == "SLC39A11-201"], aes(y = 88.5, label = sprintf("%.1f%%", pct)),
            size = 5.40 / .pt, fontface = "bold", family = "Arial", colour = "#000000", show.legend = FALSE) +
  annotate("text", x = 2.0, y = 109.5, label = "Kruskal-Wallis P = 0.004 (n = 430)",
           hjust = 0.5, vjust = 0.5, size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(
    values = c("SLC39A11-202" = "#B2E08A", "SLC39A11-201" = "#CBB1D5", "SLC39A11-203" = "#FEDFB8"),
    breaks = c("SLC39A11-202", "SLC39A11-201", "SLC39A11-203"),
    labels = c("SLC39A11-202" = "202", "SLC39A11-201" = "201", "SLC39A11-203" = "203"),
    name = NULL
  ) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100), labels = c("0", "25", "50", "75", "100"), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 129), clip = "off") +
  labs(x = "SLC39A11 rs380628995", y = "Isoform share (% TPM)") +
  guides(y = guide_axis(cap = "upper"), fill = guide_legend(nrow = 1)) +
  theme_f3() +
  theme(legend.position = "inside", legend.position.inside = c(0.50, 0.945),
        legend.key.size = unit(1.75, "mm"), legend.text = element_text(size = 5.40, family = "Arial", face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.40, colour = "#000000"),
        axis.text.y = element_text(size = 5.40, colour = "#000000"),
        axis.title.x = element_text(size = 5.65, colour = "#000000"), axis.title.y = element_text(size = 5.65, colour = "#000000"),
        plot.margin = margin(1.0, 0.8, 0.5, 0.5, "mm"))

save_panel_pdf("Fig3d", 55.6, 50.4, function() {
  print(p_slc_iso, newpage = FALSE)
})
