#!/usr/bin/env Rscript
# Figure 2a: Pairwise cis-molQTL sharing across 7 modalities and 2 tissues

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

h1 <- read_tsv_fast(file.path(PAL_DIR, "heatmap_root_layer1.tsv"))
h2 <- read_tsv_fast(file.path(PAL_DIR, "heatmap_root_layer2.tsv"))

make_panel_a <- function() {
  ctx_vec <- c(paste0("liver__", QLEV), paste0("muscle__", QLEV))
  ctx_qtl <- norm_qtl(sub("^(liver|muscle)__", "", ctx_vec))

  h_all <- rbind(h1, h2)
  h_all <- h_all[context1 %in% ctx_vec & context2 %in% ctx_vec]
  h_all[, j := match(context1, ctx_vec)]
  h_all[, i := match(context2, ctx_vec)]
  h_all[, val := as.numeric(value)]
  h_all[, is_h3 := grepl("H3", hypothesis)]
  h_all[, sgn_val := ifelse(is_h3, -val, val)]

  diag_df <- data.table(i = seq_along(ctx_vec), j = seq_along(ctx_vec))
  top_tis <- data.table(
    xmin = c(0.55, 7.55), xmax = c(7.45, 14.45), ymin = -1.55, ymax = -0.52,
    lbl = c("Liver", "Muscle")
  )
  top_mod <- data.table(x = 1:14, ymin = -0.40, ymax = -0.06, qcol = MOD_COL[ctx_qtl])

  left_tis <- data.table(
    ymin = c(0.55, 7.55), ymax = c(7.45, 14.45), xmin = -1.18, xmax = -0.10,
    lbl = c("Liver", "Muscle")
  )
  left_mod <- data.table(y = 1:14, xmin = 0.06, xmax = 0.40, qcol = MOD_COL[ctx_qtl])

  ggplot() +
    geom_tile(data = h_all, aes(x = j, y = i, fill = pmin(pmax(sgn_val, -85), 85)), colour = "white", linewidth = 0.20) +
    geom_tile(data = diag_df, aes(x = j, y = i), fill = "#F1F5F9", colour = "white", linewidth = 0.20) +
    geom_text(data = h_all[val >= 28], aes(x = j, y = i, label = sprintf("%.0f", val), colour = ifelse(val >= 66, "#FFFFFF", "#000000")),
              size = 5.20 / .pt, fontface = "bold", family = "Arial") +
    geom_hline(yintercept = 7.5, linetype = "solid", colour = "#000000", linewidth = 0.36) +
    geom_vline(xintercept = 7.5, linetype = "solid", colour = "#000000", linewidth = 0.36) +
    annotate("rect", xmin = 0.55, xmax = 7.45, ymin = -1.55, ymax = -0.52, fill = "#FCC3B4", colour = "white", linewidth = 0.25) +
    annotate("rect", xmin = 7.55, xmax = 14.45, ymin = -1.55, ymax = -0.52, fill = "#80B1D2", colour = "white", linewidth = 0.25) +
    geom_text(data = top_tis, aes(x = 0.5 * (xmin + xmax), y = 0.5 * (ymin + ymax), label = lbl),
              size = 5.40 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    geom_rect(data = top_mod, aes(xmin = x - 0.36, xmax = x + 0.36, ymin = ymin, ymax = ymax),
              fill = top_mod$qcol, colour = "#FFFFFF", linewidth = 0.20) +
    annotate("rect", xmin = -1.18, xmax = -0.10, ymin = 0.55, ymax = 7.45, fill = "#FCC3B4", colour = "white", linewidth = 0.25) +
    annotate("rect", xmin = -1.18, xmax = -0.10, ymin = 7.55, ymax = 14.45, fill = "#80B1D2", colour = "white", linewidth = 0.25) +
    geom_text(data = left_tis, aes(x = 0.5 * (xmin + xmax), y = 0.5 * (ymin + ymax), label = lbl),
              angle = 90, size = 5.40 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    geom_rect(data = left_mod, aes(xmin = xmin, xmax = xmax, ymin = y - 0.36, ymax = y + 0.36),
              fill = left_mod$qcol, colour = "#FFFFFF", linewidth = 0.20) +
    scale_fill_gradientn(colours = c("#748EBB", "#8EB4D0", "#FFFFFF", "#FCC3B4", "#CC625F"),
                         limits = c(-85, 85), breaks = c(-80, -40, 0, 40, 80),
                         labels = c("80", "40", "0", "40", "80"),
                         name = "PP.H3 (lower) / PP.H4 (upper) (%)") +
    scale_colour_identity() +
    scale_x_continuous(breaks = seq_along(ctx_vec), labels = ctx_qtl, limits = c(-1.26, 14.55), expand = c(0, 0)) +
    scale_y_reverse(breaks = seq_along(ctx_vec), labels = ctx_qtl, limits = c(14.55, -1.68), expand = c(0, 0)) +
    coord_fixed(ratio = 1.0, clip = "off") +
    guides(fill = guide_colourbar(display = "rectangles", nbin = 60, frame.colour = "#000000", frame.linewidth = 0.25,
                                  ticks.colour = "#000000", barwidth = unit(20, "mm"), barheight = unit(1.45, "mm"),
                                  title.position = "top", title.hjust = 0.5)) +
    labs(x = NULL, y = NULL) +
    theme_f2() +
    theme(
      axis.text.x        = element_text(angle = 45, hjust = 1, vjust = 1, size = 5.20, face = "bold", colour = "#000000",
                                        margin = margin(t = 0.2, unit = "mm")),
      axis.text.y        = element_text(size = 5.30, face = "bold", colour = "#000000"),
      axis.line          = element_blank(),
      axis.ticks         = element_blank(),
      legend.position    = "bottom",
      legend.title       = element_text(size = 5.20, face = "bold", colour = "#000000", margin = margin(b = 0.4, unit = "mm")),
      legend.text        = element_text(size = 5.20, colour = "#000000", margin = margin(t = 0.3, unit = "mm")),
      legend.margin      = margin(t = -0.2, b = 0, unit = "mm"),
      legend.box.spacing = unit(1.2, "mm"),
      plot.margin        = margin(0.2, 0.3, 0.2, 0.3, "mm")
    )
}

save_panel_pdf("Fig2a", 71.0, 63.7, function() {
  print(make_panel_a(), newpage = FALSE)
})
