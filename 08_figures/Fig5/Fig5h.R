#!/usr/bin/env Rscript
# Figure 5h: AlphaGenome 2 bovine native scATAC predictions at chr6:37,183,090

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

armb <- read_tsv_fast(file.path(AG2_RES, "armB_bovine_native_cell_deltas.tsv"))[contrast_id == "LAP3_37183090_G_A"]
cell_full_5h <- c(
  "Satellite cell (MuSC)" = "Muscle satellite cell",
  "Type I myofiber"       = "Type I myofiber",
  "Type II myofiber"      = "Type II myofiber",
  "Muscle endothelial"    = "Muscle endothelial cell",
  "Muscle FAP"            = "Fibro-adipogenic progenitor",
  "Liver hepatocyte"      = "Liver hepatocyte"
)
armb[, full_lbl := unname(cell_full_5h[short_label])]
armb[, val := as.numeric(sc_atac_lfc_501bp)]
setorder(armb, val)
armb[, `:=`(
  idx  = .N:1,
  bcol = ifelse(val < -0.05, COL_CRIM, "#94A3B8"),
  hj   = ifelse(val < 0, 1.0, 0.0),
  tx   = ifelse(val < 0, val - 0.036, val + 0.036),
  lbl  = ifelse(val < 0, paste0("\u2212", sprintf("%.3f", abs(val))), sprintf("+%.3f", val))
)]

p5h_atac <- ggplot(armb, aes(x = val, y = idx)) +
  geom_vline(xintercept = 0, colour = COL_BLK, linewidth = 0.42) +
  geom_segment(aes(x = 0, xend = val, yend = idx, colour = bcol), linewidth = 0.95) +
  geom_point(aes(fill = bcol), shape = 21, size = 2.15, colour = COL_BLK, stroke = 0.38) +
  geom_text(aes(x = tx, label = lbl, hjust = hj),
            colour = COL_BLK, size = 5.35 / .pt, fontface = "bold", family = "Arial") +
  annotate("text", x = -0.72, y = 1.4, label = "chr6:37,183,090 G>A",
           hjust = 0, vjust = 0.5, size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = COL_BLK) +
  scale_fill_identity() + scale_colour_identity() +
  scale_y_continuous(breaks = armb$idx, labels = armb$full_lbl, expand = c(0, 0)) +
  scale_x_continuous(breaks = c(-0.4, -0.2, 0.0, 0.2), expand = c(0, 0)) +
  coord_cartesian(xlim = c(-0.76, 0.34), ylim = c(0.35, 6.60), expand = FALSE, clip = "off") +
  labs(title = NULL, x = "AlphaGenome 2 single-cell ATAC log2 fold change", y = NULL) +
  theme_f5(base_pt = 5.75) +
  theme(axis.text.y = element_text(size = 5.35, face = "bold", colour = COL_BLK),
        axis.text.x = element_text(size = 5.35, colour = COL_BLK),
        axis.title.x = element_text(size = 5.45, colour = COL_BLK),
        plot.margin = margin(2.2, 1.0, 0.4, 0.4, "mm"))

save_panel_pdf("Fig5h", 72.5, 35.6, function() {
  print(p5h_atac, newpage = FALSE)
})
