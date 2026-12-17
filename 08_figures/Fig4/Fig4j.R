#!/usr/bin/env Rscript
# Figure 4j: AlphaGenome 2 total vs poly(A)+ SMDT1 donor splicing effects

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

ag2_sm <- read_tsv_fast(file.path(AG2_RES, "smdt1_chain_100kb_junctions.tsv"))
ag2_hg <- read_tsv_fast(file.path(AG2_RES, "smdt1_chain_hg38_ortholog_junctions.tsv"))
sm_ref <- copy(ag2_sm[seq_id == "H1_G_BOS_REF", .(short_label, cow = as.numeric(tot_vs_polya_psi71_ratio))])
hg_sub <- ag2_hg[req_tag == "hg38_42082017", .(short_label, hg = as.numeric(tot_vs_polya_psi49_ratio))]
dt_4i  <- merge(sm_ref, hg_sub, by = "short_label")

ord_tbl <- data.table(
  short_label = c("Muscle cell", "Myotube", "SkM myoblast", "SkM satellite (MuSC)",
                  "Primary hepatocyte", "Adipose MSC (FAP-like)", "Vein endothelial", "CD14+ monocyte",
                  "Skeletal muscle (bulk)", "Psoas muscle (bulk)", "Liver (bulk)"),
  idx = 11:1,
  lbl = c("Muscle cell", "Myotube", "Skeletal myoblast", "Muscle satellite cell",
          "Primary hepatocyte", "Adipose stromal cell", "Vein endothelial cell", "CD14+ monocyte",
          "Muscle (bulk)", "Psoas muscle (bulk)", "Liver (bulk)")
)
dt_4i <- merge(dt_4i, ord_tbl, by = "short_label")
setorder(dt_4i, -idx)
dt_4i[, `:=`(mn = pmin(cow, hg), mx = pmax(cow, hg))]

pi_smdt1 <- ggplot(dt_4i) +
  annotate("rect", xmin = 0.50, xmax = 1.50, ymin = 7.60, ymax = 11.40, fill = "#EFF6FF") +
  annotate("rect", xmin = 0.50, xmax = 1.50, ymin = 3.60, ymax = 7.40,  fill = "#F8FAFC") +
  annotate("rect", xmin = 0.50, xmax = 1.50, ymin = 0.60, ymax = 3.40,  fill = "#FFFBEB") +
  annotate("rect", xmin = 0.50, xmax = 1.00, ymin = 0.35, ymax = 11.65, fill = "#C4E3CC", alpha = 0.16) +
  annotate("segment", x = 1.0, xend = 1.0, y = 0.35, yend = 11.75, colour = "#64748B", linewidth = 0.38) +
  geom_segment(aes(x = mn, xend = mx, y = idx, yend = idx), colour = "#CBD5E1", linewidth = 0.55) +
  geom_point(aes(x = hg,  y = idx, colour = "Human \u221249 nt", shape = "Human \u221249 nt"), size = 1.35) +
  geom_point(aes(x = cow, y = idx, colour = "Cattle \u221271 nt", shape = "Cattle \u221271 nt"), size = 1.40) +
  annotate("text", x = 0.97, y = 12.10, label = "< 1.0\npolyA+ enriched", hjust = 1, vjust = 0.5,
           size = 5.20 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 0.88) +
  annotate("text", x = 1.03, y = 12.10, label = "> 1.0\nTotal enriched", hjust = 0, vjust = 0.5,
           size = 5.20 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 0.88) +
  scale_colour_manual(values = setNames(c("#5F9856", "#748EBB"), c("Cattle \u221271 nt", "Human \u221249 nt")), name = NULL) +
  scale_shape_manual(values  = setNames(c(16, 15), c("Cattle \u221271 nt", "Human \u221249 nt")), name = NULL) +
  scale_y_continuous(breaks = dt_4i$idx, labels = dt_4i$lbl, limits = c(0.35, 12.60), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0.50, 1.50), breaks = c(0.6, 1.0, 1.4), expand = c(0, 0)) +
  labs(x = "AlphaGenome 2 Total / polyA+ PSI", y = NULL) +
  guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
  theme_f4(5.9) +
  theme(legend.position = "inside", legend.position.inside = c(0.77, 0.74),
        legend.key.size = unit(1.5, "mm"), legend.key.height = unit(2.2, "mm"),
        legend.text = element_text(size = 5.30, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.35, face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.35, colour = "#000000"),
        axis.title.x = element_text(size = 5.55, colour = "#000000"),
        plot.margin = margin(0.8, 0.7, 0.4, 0.4, "mm"))

save_panel_pdf("Fig4j", 57.1, 47.9, function() {
  print(pi_smdt1, newpage = FALSE)
})
