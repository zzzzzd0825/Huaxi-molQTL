#!/usr/bin/env Rscript
# Figure 3i: Schematic of proximal and distal polyadenylation sites at MRPL47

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

apa_iv    <- read_tsv_fast(file.path(OUT_ROOT, "figure_data/supp_integrated", "Source_Data", "ACTL6A_MRPL47_APA_intervals.tsv"))

dt_apa <- copy(apa_iv)
base_bp <- 87535835
dt_apa[, `:=`(
  y_row = fifelse(tissue == "liver", 2.28, 0.84),
  lbl_y = fifelse(tissue == "liver", 2.58, 0.52),
  lbl_v = fifelse(tissue == "liver", 0, 1),
  px_s  = fifelse(gene_name == "MRPL47", as.numeric(production_start) - base_bp, as.numeric(proximal_break) - base_bp),
  px_e  = fifelse(gene_name == "MRPL47", as.numeric(proximal_break) - base_bp,   as.numeric(production_end) - base_bp),
  dx_s  = as.numeric(distal_start) - base_bp, dx_e = as.numeric(distal_end) - base_bp,
  d_len = as.integer(distal_length), p_brk = as.numeric(proximal_break) - base_bp,
  pcol  = fifelse(gene_name == "MRPL47", "#A6CEE3", "#CBB1D5"),
  dcol  = fifelse(gene_name == "MRPL47", "#1D78B5", "#6A3D9A")
)]
gap_s <- 87536139 - base_bp; gap_e <- 87536382 - base_bp
p_apa_schem <- ggplot(dt_apa) +
  annotate("rect", xmin = -25, xmax = 1045, ymin = 1.94, ymax = 2.74, fill = "#F8FAFC") +
  annotate("rect", xmin = -25, xmax = 1045, ymin = 0.34, ymax = 1.18, fill = "#F8FAFC") +
  annotate("segment", x = gap_s, xend = gap_e, y = 1.38, yend = 1.38,
           colour = "#64748B", linewidth = 0.42, arrow = arrow(ends = "both", length = unit(0.90, "mm"), type = "closed")) +
  annotate("text", x = 0.5 * (gap_s + gap_e), y = 1.54, label = "243 bp",
           hjust = 0.5, vjust = 0, size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  geom_rect(aes(xmin = px_s, xmax = px_e, ymin = y_row - 0.16, ymax = y_row + 0.16, fill = pcol), colour = "#000000", linewidth = 0.26) +
  geom_rect(aes(xmin = dx_s, xmax = dx_e, ymin = y_row - 0.22, ymax = y_row + 0.22, fill = dcol), colour = "#000000", linewidth = 0.28) +
  geom_segment(aes(x = p_brk, xend = p_brk, y = y_row - 0.25, yend = y_row + 0.25), colour = "#E31A1C", linewidth = 0.42) +
  geom_text(aes(x = 0.5 * (dx_s + dx_e) + fifelse(gene_name == "MRPL47", 24, 0), y = lbl_y, vjust = lbl_v, label = sprintf("+%d bp", d_len)),
            colour = "#000000", hjust = 0.5, size = 5.35 / .pt, fontface = "bold", family = "Arial") +
  annotate("text", x = 152, y = 3.04, label = "MRPL47 (+)", hjust = 0.5, vjust = 0,
           size = 5.45 / .pt, fontface = "bold.italic", family = "Arial", colour = "#000000") +
  annotate("segment", x = 20, xend = 285, y = 2.92, yend = 2.92, colour = "#1D78B5", linewidth = 0.42,
           arrow = arrow(length = unit(0.95, "mm"), type = "closed")) +
  annotate("text", x = 780, y = 3.04, label = "ACTL6A (\u2212)", hjust = 0.5, vjust = 0,
           size = 5.45 / .pt, fontface = "bold.italic", family = "Arial", colour = "#000000") +
  annotate("segment", x = 995, xend = 565, y = 2.92, yend = 2.92, colour = "#6A3D9A", linewidth = 0.42,
           arrow = arrow(length = unit(0.95, "mm"), type = "closed")) +
  annotate("rect", xmin = 25, xmax = 73, ymin = 3.42, ymax = 3.56, fill = "#CBD5E1", colour = "#000000", linewidth = 0.22) +
  annotate("text", x = 90, y = 3.49, label = "Proximal 3\u2032 UTR", hjust = 0, vjust = 0.5,
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("rect", xmin = 515, xmax = 563, ymin = 3.42, ymax = 3.56, fill = "#475569", colour = "#000000", linewidth = 0.22) +
  annotate("text", x = 580, y = 3.49, label = "Distal APA extension", hjust = 0, vjust = 0.5,
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_identity() + scale_colour_identity() +
  scale_y_continuous(breaks = c(0.84, 2.28), labels = c("Muscle", "Liver"), expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0, 250, 500, 750, 1000), labels = c("0", "250", "500", "750", "1,000"), expand = c(0, 0)) +
  coord_cartesian(xlim = c(-25, 1045), ylim = c(0.24, 3.74), clip = "off") +
  labs(x = "Chromosome 1 offset from 87.5358 Mb (bp)", y = NULL) +
  guides(y = guide_axis(cap = "upper")) +
  theme_f3() +
  theme(axis.text.y = element_text(size = 5.40, face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.35, colour = "#000000"),
        axis.title.x = element_text(size = 5.50, colour = "#000000"), plot.margin = margin(1.0, 0.8, 0.5, 0.4, "mm"))

save_panel_pdf("Fig3i", 60.8, 49.4, function() {
  print(p_apa_schem, newpage = FALSE)
})
