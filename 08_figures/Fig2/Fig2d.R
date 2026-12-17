#!/usr/bin/env Rscript
# Figure 2d: Expression-adjusted retention and effect sizes across modalities

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig2_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig2",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig2")
  )) {
    if (file.exists(file.path(cand, "Fig2_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig2 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig2_common.R"))

ret_rows <- read_tsv_fast(file.path(PAL_DIR, "base_Fig2_j_1.tsv"))
eff_sum  <- read_tsv_fast(file.path(PAL_DIR, "effect_sizes", "effect_size_summary.tsv"))

make_panel_c <- function() {
  q_ne <- c("isoQTL", "exonQTL", "stQTL", "sQTL", "apaQTL", "edQTL")
  eff_r <- eff_sum[statistic == "median_absolute_beta_ratio_baseline_abs_z_ge_2", .(tissue, qtl, mr = as.numeric(value))]
  sub_r <- ret_rows[qtl %in% q_ne & category %in% c("P < 1e-5", "P >= 1e-5")]
  agg_r <- sub_r[, .(n_sig = sum(as.numeric(n[category == "P < 1e-5"])),
                     n_tot = sum(as.numeric(n))), by = .(tissue, qtl)]
  agg_r[, pct := 100.0 * n_sig / n_tot]
  dt_c <- merge(agg_r, eff_r, by = c("tissue", "qtl"), all.x = TRUE)
  dt_c[, lbl_txt := sprintf("%.1f%% (%.2f)", pct, mr)]
  dt_c[, tis_lbl := factor(ifelse(tolower(tissue) == "liver", "Liver", "Muscle"),
                           levels = c("Liver", "Muscle"))]
  dt_c[, y_idx := match(norm_qtl(qtl), norm_qtl(q_ne))]
  dt_c[, y_pos := y_idx + ifelse(tolower(tissue) == "liver", 0.19, -0.19)]
  dt_c[, in_bar := (pct >= 62)]

  ggplot(dt_c) +
    annotate("rect", xmin = 0, xmax = 100, ymin = 0.48, ymax = 2.46, fill = "#E9D6CA", alpha = 0.35) +
    annotate("rect", xmin = 0, xmax = 100, ymin = 2.54, ymax = 6.52, fill = "#C4E3CC", alpha = 0.32) +
    annotate("segment", x = 0, xend = 100, y = 2.50, yend = 2.50, linetype = "solid", colour = "#64748B", linewidth = 0.36) +
    geom_rect(aes(xmin = 0, xmax = pct, ymin = y_pos - 0.16, ymax = y_pos + 0.16, fill = tis_lbl),
              colour = NA) +
    geom_text(data = dt_c[in_bar == TRUE], aes(x = pct - 2.0, y = y_pos, label = lbl_txt), hjust = 1, vjust = 0.5,
              size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = "#000000", show.legend = FALSE) +
    geom_text(data = dt_c[in_bar == FALSE], aes(x = pct + 2.0, y = y_pos, label = lbl_txt), hjust = 0, vjust = 0.5,
              size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = "#000000", show.legend = FALSE) +
    scale_fill_manual(values = c("Liver" = "#F18072", "Muscle" = "#80B1D2"), name = NULL) +
    scale_x_continuous(limits = c(0, 108), breaks = c(0, 25, 50, 75, 100), labels = c("0%", "25%", "50%", "75%", "100%"), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(q_ne), labels = norm_qtl(q_ne), limits = c(0.42, 6.58), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = "Nominal P < 1e-5 after adjustment (% and |\u03b2| ratio)", y = NULL) +
    guides(fill = guide_legend(ncol = 1)) +
    theme_f2() +
    theme(legend.position        = "inside",
          legend.position.inside = c(0.87, 0.16),
          legend.key.size        = unit(2.1, "mm"),
          legend.key.height      = unit(2.8, "mm"),
          legend.text            = element_text(size = 5.35, family = "Arial", face = "bold", colour = "#000000"),
          axis.text.y            = element_text(size = 5.40, face = "bold", colour = "#000000"),
          axis.text.x            = element_text(size = 5.30, colour = "#000000"),
          axis.title.x           = element_text(size = 5.45, hjust = 0.5, colour = "#000000"),
          plot.margin            = margin(0.8, 2.4, 0.6, 0.5, "mm"))
}

save_panel_pdf("Fig2d", 52.2, 63.7, function() {
  print(make_panel_c(), newpage = FALSE)
})
