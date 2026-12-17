#!/usr/bin/env Rscript
# Figure 2g: Fraction of expression-distinct vs shared colocalizations by modality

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

s10d <- load_fig2_s10d()

make_panel_e_bars <- function() {
  dt_b <- copy(s10d)
  dt_b[, regime := fifelse(m_notE >= 0.80, "indep",
                   fifelse(m_gae >= 0.80, "coupled", "inter"))]
  q_ord <- c("isoQTL", "exonQTL", "stQTL", "apaQTL", "sQTL", "edQTL")
  agg <- dt_b[, .(
    n_ind = sum(regime == "indep"),
    n_int = sum(regime == "inter"),
    n_cpl = sum(regime == "coupled"),
    tot   = .N
  ), by = qtl_c]
  agg <- agg[match(q_ord, qtl_c)]
  agg[, idx := seq_len(.N)]
  agg[, ylbl := sprintf("%s (%d)", qtl_c, tot)]
  agg[, `:=`(
    p_ind = 100.0 * n_ind / tot,
    p_int = 100.0 * n_int / tot,
    p_cpl = 100.0 * n_cpl / tot
  )]

  seg_dt <- rbindlist(list(
    agg[n_ind > 0, .(idx, xmin = 0,             xmax = p_ind,         n = n_ind, pct = p_ind, fill = "#B2E08A")],
    agg[n_int > 0, .(idx, xmin = p_ind,         xmax = p_ind + p_int, n = n_int, pct = p_int, fill = "#E2E8F0")],
    agg[n_cpl > 0, .(idx, xmin = p_ind + p_int, xmax = 100.0,         n = n_cpl, pct = p_cpl, fill = "#A6CEE3")]
  ))

  ggplot() +
    geom_rect(data = seg_dt, aes(xmin = xmin, xmax = xmax, ymin = idx - 0.35, ymax = idx + 0.35, fill = fill),
              colour = "#FFFFFF", linewidth = 0.26) +
    geom_text(data = seg_dt[n > 0 & pct >= 6.5], aes(x = 0.5 * (xmin + xmax), y = idx, label = n),
              size = 5.30 / .pt, family = "Arial", fontface = "bold", colour = "#000000") +
    annotate("rect", xmin = -2,  xmax = 4,  ymin = 6.72, ymax = 7.08, fill = "#B2E08A", colour = "#000000", linewidth = 0.25) +
    annotate("text", x = 6,      y = 6.90, label = "Distinct",     hjust = 0, vjust = 0.5, size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    annotate("rect", xmin = 38,  xmax = 44, ymin = 6.72, ymax = 7.08, fill = "#E2E8F0", colour = "#64748B", linewidth = 0.25) +
    annotate("text", x = 46,     y = 6.90, label = "Intermediate", hjust = 0, vjust = 0.5, size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    annotate("rect", xmin = 77,  xmax = 83, ymin = 6.72, ymax = 7.08, fill = "#A6CEE3", colour = "#000000", linewidth = 0.25) +
    annotate("text", x = 85,     y = 6.90, label = "Shared",       hjust = 0, vjust = 0.5, size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    scale_fill_identity() +
    scale_x_continuous(limits = c(-3, 108), breaks = c(0, 50, 100), labels = c("0%", "50%", "100%"), expand = c(0, 0)) +
    scale_y_continuous(breaks = agg$idx, labels = agg$ylbl, limits = c(0.42, nrow(agg) + 1.25), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = "moloc share by modality (%)", y = NULL) +
    theme_f2() +
    theme(axis.text.y  = element_text(size = 5.35, face = "bold", colour = "#000000"),
          axis.text.x  = element_text(size = 5.30, colour = "#000000"),
          axis.title.x = element_text(size = 5.40, colour = "#000000"),
          plot.margin  = margin(0.5, 3.0, 0.5, 0.5, "mm"))
}

save_panel_pdf("Fig2g", 58.2, 42.5, function() {
  print(make_panel_e_bars(), newpage = FALSE)
})
