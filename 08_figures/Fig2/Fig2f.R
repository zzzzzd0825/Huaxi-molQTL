#!/usr/bin/env Rscript
# Figure 2f: Multi-trait moloc posterior probability regime simplex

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

make_panel_e_ternary <- function() {
  dt_t <- copy(s10d)
  dt_t[, u_ind := m_notE]
  dt_t[, u_gae := fifelse(is.finite(m_gae), pmax(0, m_gae), 0)]
  dt_t[, u_oth := pmax(0, 1 - u_ind - u_gae)]
  dt_t[, u_sum := u_ind + u_gae + u_oth]
  dt_t[, `:=`(u_ind = u_ind / u_sum, u_gae = u_gae / u_sum, u_oth = u_oth / u_sum)]

  h <- sqrt(3) / 2
  dt_t[, `:=`(tx = u_gae + 0.5 * u_ind, ty = h * u_ind)]

  grid_segs <- rbindlist(lapply(c(0.2, 0.4, 0.6, 0.8), function(v) {
    rbind(
      data.table(x = v, y = 0, xend = v + 0.5 * (1 - v), yend = h * (1 - v)),
      data.table(x = 0.5 * v, y = h * v, xend = 1 - 0.5 * v, yend = h * v),
      data.table(x = v, y = 0, xend = 0.5 * v, yend = h * v)
    )
  }))
  poly_ind <- data.table(x = c(0.4, 0.6, 0.5), y = c(0.8 * h, 0.8 * h, h))
  poly_gae <- data.table(x = c(0.8, 1.0, 0.9), y = c(0, 0, 0.2 * h))
  tri_b    <- data.table(x = c(0, 1, 0.5), y = c(0, 0, h))

  rep_pick <- rbindlist(list(
    dt_t[gsym == "GHITM"  & qtl_c == "exonQTL"][1],
    dt_t[gsym == "MPRIP"  & qtl_c == "sQTL"][order(-m_notE)][1],
    dt_t[gsym == "MRPL47" & qtl_c == "apaQTL"][1],
    dt_t[gsym == "ACTL6A" & qtl_c == "apaQTL"][1],
    dt_t[gsym == "LAP3"   & trait == "knuckle" & qtl_c == "sQTL"][order(-m_notE)][1],
    dt_t[gsym == "SLC39A11"][1],
    dt_t[gsym == "SMDT1"  & qtl_c == "sQTL"][order(-h4)][1],
    { r_ns <- dt_t[gsym == "NSUN5" & qtl_c == "sQTL"]; if (nrow(r_ns) > 0L) r_ns[order(-h4)][1] else dt_t[gsym == "NSUN5"][1] },
    dt_t[gsym == "STYXL1" & trait == "average_daily_gain" & qtl_c == "isoQTL"][1]
  ), use.names = TRUE, fill = TRUE)
  rep_pick[, clbl := c("GHITM", "MPRIP", "MRPL47", "ACTL6A", "LAP3", "SLC39A11", "SMDT1", "NSUN5", "STYXL1")]
  rep_pick[, `:=`(
    lx = c(0.26, 0.72, 0.22, 0.14, 0.84, 0.42, 0.90, 0.98, 1.04),
    ly = c(0.81, 0.81, 0.60, 0.45, 0.46, 0.18, 0.30, 0.18, 0.06),
    hj = c(1.0,  0.0,  1.0,  1.0,  0.0,  1.0,  0.0,  0.0,  0.0)
  )]
  rep_pick[, seg_xend := lx + ifelse(hj == 1.0, 0.014, -0.014)]

  ggplot() +
    geom_segment(data = grid_segs, aes(x = x, y = y, xend = xend, yend = yend), colour = "#E2E8F0", linewidth = 0.24) +
    geom_polygon(data = poly_ind, aes(x, y), fill = "#C4E3CC", alpha = 0.45) +
    geom_polygon(data = poly_gae, aes(x, y), fill = "#CCE1DE", alpha = 0.45) +
    geom_polygon(data = tri_b, aes(x, y), fill = NA, colour = "#000000", linewidth = 0.44) +
    geom_point(data = dt_t[hypr_na == FALSE], aes(x = tx, y = ty, fill = MOD_COL[qtl_c], size = hypr),
               shape = 21, colour = "#334155", stroke = 0.26, alpha = 0.90) +
    geom_point(data = dt_t[hypr_na == TRUE], aes(x = tx, y = ty, fill = MOD_COL[qtl_c]),
               shape = 22, size = 1.25, colour = "#64748B", stroke = 0.30, alpha = 0.85) +
    geom_segment(data = rep_pick, aes(x = tx, y = ty, xend = seg_xend, yend = ly),
                 colour = "#475569", linewidth = 0.26) +
    geom_point(data = rep_pick[hypr_na == FALSE], aes(x = tx, y = ty, fill = MOD_COL[qtl_c], size = hypr),
               shape = 21, colour = "#000000", stroke = 0.50) +
    geom_point(data = rep_pick[hypr_na == TRUE], aes(x = tx, y = ty, fill = MOD_COL[qtl_c]),
               shape = 22, size = 1.45, colour = "#000000", stroke = 0.45) +
    annotate("point", x = 0.21, y = -0.175, shape = 22, size = 1.25, fill = "#E2E8F0", colour = "#64748B", stroke = 0.35) +
    annotate("text",  x = 0.25, y = -0.175, label = "HyPrColoc NA", hjust = 0, vjust = 0.5,
             family = "Arial", size = 5.20 / .pt, colour = "#000000") +
    geom_text(data = rep_pick, aes(x = lx, y = ly, label = clbl, hjust = hj),
              vjust = 0.5, family = "Arial", fontface = "bold.italic", size = 5.30 / .pt, colour = "#000000") +
    scale_fill_identity() +
    scale_size_area(max_size = 2.65, limits = c(0, 1), guide = "none") +
    annotate("text", x = 0.50, y = h + 0.055, label = "Distinct from expression\n(GA + GA.E \u2265 0.80)",
             family = "Arial", fontface = "bold", size = 5.35 / .pt, colour = "#000000", vjust = 0, lineheight = 1.08) +
    annotate("text", x = 1.24, y = -0.072, label = "Shared with expression\n(GAE \u2265 0.80)",
             family = "Arial", fontface = "bold", size = 5.35 / .pt, colour = "#000000", hjust = 1, vjust = 1, lineheight = 1.08) +
    annotate("text", x = -0.14, y = -0.072, label = "Intermediate /\nother",
             family = "Arial", fontface = "bold", size = 5.35 / .pt, colour = "#000000", hjust = 0, vjust = 1, lineheight = 1.08) +
    coord_equal(xlim = c(-0.18, 1.25), ylim = c(-0.22, h + 0.22), clip = "off") +
    theme_void(base_family = "Arial") +
    theme(panel.background = element_blank(), plot.background = element_blank(),
          plot.margin = margin(0.4, 0.6, 0.3, 0.5, "mm"))
}

save_panel_pdf("Fig2f", 59.3, 66.2, function() {
  print(make_panel_e_ternary(), newpage = FALSE)
})
