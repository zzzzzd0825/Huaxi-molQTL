#!/usr/bin/env Rscript
# Figure 1a: Cis-molGene discovery across seven molecular phenotypes

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig1_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig1",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig1")
  )) {
    if (file.exists(file.path(cand, "Fig1_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig1 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig1_common.R"))

dt_gc <- fread(GENE_COUNTS_PATH)
dt_gc[, tissue := factor(ifelse(tolower(tissue) == "liver", "Liver", "Muscle"), levels = c("Liver", "Muscle"))]
dt_gc[, qtl := class]
dt_gc[, qtl_f := factor(qtl, levels = qlev_full)]
dt_gc[, y_idx := 8L - as.integer(qtl_f)]
dt_gc[, sq_raw := sqrt(raw_genes)]
dt_gc[, sq_sig := sqrt(significant_genes)]
dt_gc[, sig_comma := formatC(significant_genes, format = "d", big.mark = ",")]

dt_gc_w <- dcast(dt_gc, qtl + qtl_f + y_idx ~ tissue,
                 value.var = c("raw_genes", "significant_genes", "significant_percent", "sq_raw", "sq_sig", "sig_comma"))
dt_gc_w[, x_end := pmax(sq_raw_Liver, sq_raw_Muscle) + 6.0]
dt_gc_w[, pair_lbl := sprintf("%s / %s", sig_comma_Liver, sig_comma_Muscle)]

sq_ticks <- c(0, 1000, 5000, 15000)
sq_lbls  <- c("0", "1,000", "5,000", "15,000")

p_a_bars <- ggplot(dt_gc_w, aes(y = y_idx)) +
  geom_vline(xintercept = sqrt(sq_ticks[-1]), colour = "#F3F5F8", linewidth = 0.28) +
  geom_rect(aes(xmin = 0, xmax = sq_raw_Liver, ymin = y_idx + 0.03, ymax = y_idx + 0.33),
            fill = "#FCE2DC", colour = "#F18072", linewidth = 0.25) +
  geom_rect(aes(xmin = 0, xmax = sq_sig_Liver, ymin = y_idx + 0.03, ymax = y_idx + 0.33),
            fill = TCOL["liver"], colour = TCOL_DARK["liver"], linewidth = 0.30) +
  geom_rect(aes(xmin = 0, xmax = sq_raw_Muscle, ymin = y_idx - 0.33, ymax = y_idx - 0.03),
            fill = "#DCEAF4", colour = "#80B1D2", linewidth = 0.25) +
  geom_rect(aes(xmin = 0, xmax = sq_sig_Muscle, ymin = y_idx - 0.33, ymax = y_idx - 0.03),
            fill = TCOL["muscle"], colour = TCOL_DARK["muscle"], linewidth = 0.30) +
  geom_text(aes(x = x_end, y = y_idx, label = pair_lbl), hjust = 0, vjust = 0.5,
            family = "Arial", fontface = "bold", size = 5.40 / .pt, colour = "#000000") +
  annotate("rect", xmin = 154, xmax = 165, ymin = 1.48, ymax = 1.82,
           fill = TCOL["liver"], colour = TCOL_DARK["liver"], linewidth = 0.30) +
  annotate("text", x = 169, y = 1.65, label = "Liver", hjust = 0, vjust = 0.5,
           family = "Arial", fontface = "bold", size = 5.45 / .pt, colour = "#000000") +
  annotate("rect", xmin = 208, xmax = 219, ymin = 1.65, ymax = 1.82,
           fill = "#FCE2DC", colour = "#F18072", linewidth = 0.25) +
  annotate("rect", xmin = 208, xmax = 219, ymin = 1.48, ymax = 1.65,
           fill = "#DCEAF4", colour = "#80B1D2", linewidth = 0.25) +
  annotate("text", x = 223, y = 1.65, label = "Tested", hjust = 0, vjust = 0.5,
           family = "Arial", fontface = "bold", size = 5.45 / .pt, colour = "#000000") +
  annotate("rect", xmin = 154, xmax = 165, ymin = 0.85, ymax = 1.19,
           fill = TCOL["muscle"], colour = TCOL_DARK["muscle"], linewidth = 0.30) +
  annotate("text", x = 169, y = 1.02, label = "Muscle", hjust = 0, vjust = 0.5,
           family = "Arial", fontface = "bold", size = 5.45 / .pt, colour = "#000000") +
  annotate("rect", xmin = 208, xmax = 219, ymin = 1.02, ymax = 1.19,
           fill = TCOL["liver"], colour = NA) +
  annotate("rect", xmin = 208, xmax = 219, ymin = 0.85, ymax = 1.02,
           fill = TCOL["muscle"], colour = NA) +
  annotate("rect", xmin = 208, xmax = 219, ymin = 0.85, ymax = 1.19,
           fill = NA, colour = "#000000", linewidth = 0.35) +
  annotate("text", x = 223, y = 1.02, label = "Significant", hjust = 0, vjust = 0.5,
           family = "Arial", fontface = "bold", size = 5.45 / .pt, colour = "#000000") +
  scale_x_continuous(limits = c(0, 286), breaks = sqrt(sq_ticks), labels = sq_lbls, expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:7, labels = rev(qlev_full), limits = c(0.4, 7.6), expand = c(0, 0)) +
  labs(x = "Genes (square-root scale)", y = NULL) +
  theme_nat_blk() +
  theme(
    axis.text.y  = element_text(family = "Arial", face = "bold", size = 5.80, colour = "#000000"),
    axis.text.x  = element_text(family = "Arial", face = "bold", size = 5.40, colour = "#000000",
                                angle = 0, hjust = 0.5, vjust = 1, margin = margin(t = 0.8, unit = "pt")),
    axis.title.x = element_text(family = "Arial", face = "bold", size = 5.95, colour = "#000000",
                                margin = margin(t = 1.4, unit = "pt")),
    plot.margin  = margin(t = 0.6, r = 1.0, b = 0.4, l = 0.8, unit = "mm")
  )

p_a_rate <- ggplot(dt_gc_w, aes(y = y_idx)) +
  geom_vline(xintercept = c(0, 15, 30), colour = "#F3F5F8", linewidth = 0.28) +
  geom_segment(aes(yend = y_idx, x = significant_percent_Liver, xend = significant_percent_Muscle),
               colour = "#94A3B8", linewidth = 0.62) +
  geom_point(aes(x = significant_percent_Liver), shape = 21, size = 1.90, stroke = 0.44,
             fill = TCOL["liver"], colour = TCOL_DARK["liver"]) +
  geom_point(aes(x = significant_percent_Muscle), shape = 21, size = 1.90, stroke = 0.44,
             fill = TCOL["muscle"], colour = TCOL_DARK["muscle"]) +
  geom_text(aes(x = significant_percent_Liver - 4.0, label = sprintf("%.1f", significant_percent_Liver)),
            hjust = 1, vjust = 0.5, family = "Arial", fontface = "bold", size = 5.40 / .pt, colour = "#000000") +
  geom_text(aes(x = significant_percent_Muscle + 4.0, label = sprintf("%.1f", significant_percent_Muscle)),
            hjust = 0, vjust = 0.5, family = "Arial", fontface = "bold", size = 5.40 / .pt, colour = "#000000") +
  scale_x_continuous(limits = c(-20, 52), breaks = c(0, 15, 30), labels = c("0", "15", "30"), expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:7, labels = NULL, limits = c(0.4, 7.6), expand = c(0, 0)) +
  labs(x = "Discovery rate (%)", y = NULL) +
  theme_nat_blk() +
  theme(
    axis.ticks.y = element_blank(),
    axis.text.x  = element_text(family = "Arial", face = "bold", size = 5.40, colour = "#000000",
                                margin = margin(t = 0.8, unit = "pt")),
    axis.title.x = element_text(family = "Arial", face = "bold", size = 5.95, colour = "#000000",
                                margin = margin(t = 1.4, unit = "pt")),
    plot.margin  = margin(t = 0.6, r = 0.8, b = 0.4, l = 1.0, unit = "mm")
  )

p_act1_a <- p_a_bars + p_a_rate + plot_layout(widths = c(0.65, 0.35))

save_panel_pdf("Fig1a", 117.0, 44.5, function() {
  print(p_act1_a, newpage = FALSE)
})
