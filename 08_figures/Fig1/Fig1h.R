#!/usr/bin/env Rscript
# Figure 1h: ABC enhancer-gene enrichment and variant support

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

h_ylims <- c(0.22, nrow(ABC_META) + 0.65)

p_h_left <- build_enr_panel(
  dt_in = dt_abc, meta_df = ABC_META, is_abc_flag = TRUE,
  x_lims = c(-0.92, 2.38), x_breaks = c(-0.5, 0, 0.5, 1.0, 1.5, 2.0),
  group_seps = c(2.5, 6.5, 9.5), y_text_size = 5.80,
  show_n17_note = TRUE, y_lims = h_ylims
) + theme(plot.margin = margin(t = 0.6, r = 1.4, b = 0.4, l = 0.8, unit = "mm"))

sa_abc_tot <- summarize_cross_tissue_ci(dt_abc, is_abc = TRUE)[, .(sum_leads = sum(sum_leads, na.rm = TRUE)), by = category]
abc_cats_rev <- rev(ABC_META$category)
n_abc <- length(abc_cats_rev)
sa_abc_tot[, y_idx := match(category, abc_cats_rev)]
sa_abc_tot[, log_n := log10(sum_leads)]
sa_abc_tot[, is_far := (category == "link_far_gt100kb")]
sa_abc_tot[, bar_fill := ifelse(is_far, TCOL_LIGHT["liver"], "#CBD5E1")]
sa_abc_tot[, bar_edge := ifelse(is_far, TCOL_DARK["liver"], "#64748B")]
sa_abc_tot[, lbl_n    := formatC(sum_leads, format = "d", big.mark = ",")]

p_h_right <- ggplot(sa_abc_tot, aes(y = y_idx)) +
  geom_rect(data = data.table(y_idx = seq(2L, n_abc, by = 2L)),
            aes(xmin = 0, xmax = 5.25, ymin = y_idx - 0.5, ymax = y_idx + 0.5),
            fill = "#F8FAFC", colour = NA) +
  geom_segment(data = data.table(x = c(1, 2, 3, 4)),
               aes(x = x, xend = x, y = h_ylims[1], yend = h_ylims[2]),
               colour = "#F3F5F8", linewidth = 0.28) +
  geom_segment(data = data.table(y = c(2.5, 6.5, 9.5)),
               aes(x = 0, xend = 5.25, y = y, yend = y),
               colour = "#CBD5E1", linewidth = 0.28) +
  geom_rect(aes(xmin = 0, xmax = log_n, ymin = y_idx - 0.30, ymax = y_idx + 0.30,
                fill = I(bar_fill), colour = I(bar_edge)), linewidth = 0.34) +
  geom_text(aes(x = log_n + 0.11, label = lbl_n),
            hjust = 0, vjust = 0.5, family = "Arial", fontface = "bold", size = 5.45 / .pt,
            colour = "#000000") +
  scale_x_continuous(limits = c(0, 5.25), breaks = c(0, 1, 2, 3, 4),
                     labels = c("1", "10", "100", "1,000", "10,000"), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_len(n_abc), labels = NULL,
                     limits = h_ylims, expand = c(0, 0)) +
  labs(x = "Fine-mapped variants (PIP \u2265 0.50)", y = NULL) +
  theme_nat_blk() +
  theme(
    axis.ticks.y = element_blank(),
    axis.text.x  = element_text(family = "Arial", face = "bold", size = 5.40, colour = "#000000",
                                angle = 0, hjust = 0.5, vjust = 1, margin = margin(t = 0.8, unit = "pt")),
    axis.title.x = element_text(family = "Arial", face = "bold", size = 5.95, colour = "#000000",
                                margin = margin(t = 1.4, unit = "pt")),
    plot.margin  = margin(t = 0.6, r = 0.8, b = 0.4, l = 1.2, unit = "mm")
  )

p_row3b <- p_h_left + p_h_right + plot_layout(widths = c(0.70, 0.30))

save_panel_pdf("Fig1h", 176.8, 48.2, function() {
  print(p_row3b, newpage = FALSE)
})
