#!/usr/bin/env Rscript
# Figure 6g: Catalytic motif PS00631 WebLogo and clade identity heatmap

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig6_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig6",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig6")
  )) {
    if (file.exists(file.path(cand, "Fig6_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig6 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig6_common.R"))

df_logo  <- read_tsv_fast(file.path(PHY_SD, "lap3_catalytic_logo_matrix.tsv"))
df_glyph <- read_tsv_fast(file.path(PHY_SD, "aa_glyph_polygons.tsv"))
df_clade <- read_tsv_fast(file.path(AUX_F6, "compara_active_clade.tsv"))
aa_col_fn <- function(aa) {
  if (aa %in% c("D", "E")) return("#CC625F")
  if (aa %in% c("K", "R", "H")) return("#748EBB")
  if (aa %in% c("S", "T", "N", "Q", "Y")) return("#5F9856")
  if (aa == "C") return("#D2AD50")
  if (aa == "G") return("#8D5FA3")
  "#475569"
}

draw_6b_weblogo <- function() {
  aa_cols <- LETTERS[c(1, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 16, 17, 18, 19, 20, 22, 23, 25)]
  df_lz <- df_logo[as.numeric(aa_pos) >= 356 & as.numeric(aa_pos) <= 372]
  xs_p <- as.numeric(df_lz$aa_pos)
  pushViewport(viewport(x = 0.108, y = 0.18, width = 0.882, height = 0.71, just = c("left", "bottom"),
                        xscale = c(min(xs_p) - 0.65, max(xs_p) + 0.65), yscale = c(0, 4.90)))
  grid.rect(x = c(364, 366), y = c(2.08, 2.08), width = c(1.12, 1.12), height = c(4.22, 4.22),
            default.units = "native", gp = gpar(fill = "#FEE2E2", col = COL_CRIM, lwd = 0.42))
  for (r_i in seq_len(nrow(df_lz))) {
    ap <- xs_p[r_i]
    heights <- vapply(aa_cols, function(a) as.numeric(df_lz[[a]][r_i]), numeric(1))
    y_acc <- 0.0
    for (idx in order(heights)) {
      h <- heights[idx]
      if (!is.finite(h) || h < 0.05) next
      if (aa_cols[idx] == "I") {
        ix_poly <- c(0.10, 0.90, 0.90, 0.63, 0.63, 0.90, 0.90, 0.10, 0.10, 0.37, 0.37, 0.10)
        iy_poly <- c(0.00, 0.00, 0.14, 0.14, 0.86, 0.86, 1.00, 1.00, 0.86, 0.86, 0.14, 0.14)
        grid.polygon(x = (ap - 0.39) + ix_poly * 0.78, y = y_acc + iy_poly * h,
                     default.units = "native",
                     gp = gpar(fill = aa_col_fn("I"), col = NA))
      } else {
        gl <- df_glyph[letter == aa_cols[idx]]
        if (!nrow(gl)) next
        grid.path(x = (ap - 0.39) + as.numeric(gl$x) * 0.78, y = y_acc + as.numeric(gl$y) * h,
                  id = gl$subpath_id, rule = "evenodd", default.units = "native",
                  gp = gpar(fill = aa_col_fn(aa_cols[idx]), col = NA))
      }
      y_acc <- y_acc + h
    }
  }
  x_min_ax <- min(xs_p) - 0.65
  x_max_ax <- max(xs_p) + 0.65
  grid.lines(x = c(x_min_ax, x_max_ax), y = c(0, 0), default.units = "native", gp = gpar(col = COL_DARK, lwd = 0.48))
  grid.lines(x = c(x_min_ax, x_min_ax), y = c(0, 4.16), default.units = "native", gp = gpar(col = COL_DARK, lwd = 0.48))
  for (tk in c(0, 2, 4)) {
    grid.lines(x = c(x_min_ax - 0.25, x_min_ax), y = c(tk, tk), default.units = "native", gp = gpar(col = COL_DARK, lwd = 0.36))
    grid.text(as.character(tk), x = x_min_ax - 0.40, y = tk, just = "right", default.units = "native",
              gp = gpar(fontfamily = "Arial", fontsize = 5.35, col = COL_DARK))
  }
  grid.text("Bits", x = x_min_ax - 1.65, y = 2.05, rot = 90, default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.45, col = COL_INK))
  xtks <- list(c(356, "356", 0), c(360, "360", 0),
               c(364, "D364", -0.10), c(366, "E366", 0.10), c(369, "369", 0), c(372, "372", 0))
  for (xt in xtks) {
    ap_t <- as.numeric(xt[1]); off <- as.numeric(xt[3])
    is_l <- ap_t %in% c(364, 366)
    grid.lines(x = c(ap_t, ap_t), y = c(0, -0.18), default.units = "native",
               gp = gpar(col = if (is_l) COL_CRIM else COL_DARK, lwd = 0.38))
    grid.text(xt[2], x = ap_t + off, y = -0.26, just = if (off < 0) c("right", "top") else if (off > 0) c("left", "top") else "top",
              default.units = "native",
              gp = gpar(fontfamily = "Arial", fontface = if (is_l) "bold" else "plain", fontsize = 5.35,
                        col = "#000000"))
  }
  grid.text("Catalytic motif PS00631 (vertebrates)", x = 364.0, y = 4.46, just = "bottom", default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.35, col = "#000000"))
  popViewport()
}

dt_b2 <- copy(df_clade)
dt_b2[, col_f := factor(label, levels = c("K282", "D287", "K294", "D305", "D364", "E366", "R368"))]
dt_b2[, clade_s := factor(ifelse(grepl("^Mammals", clade), "Mammals", "Non-mammals"),
                          levels = c("Non-mammals", "Mammals"))]
dt_b2[, pct_num := as.numeric(pct_id)]
dt_b2[, pct_lbl := sprintf("%.0f", pct_num)]
dt_b2[, txt_col := "#000000"]

p6b2 <- ggplot(dt_b2, aes(x = col_f, y = clade_s, fill = pct_num)) +
  geom_tile(colour = "#FFFFFF", linewidth = 0.65) +
  geom_vline(xintercept = 2.5, colour = COL_INK, linewidth = 0.65) +
  geom_text(aes(label = pct_lbl, colour = txt_col), fontface = "bold", size = 5.35 / .pt, family = "Arial") +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#CCE1DE", "#E2EEF4", "#E9D6CA", "#F9B063", "#CC625F"), limits = c(92, 99.5), oob = scales::squish) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Active-site identity (%, Exon 7 | Exons 8-10)", y = NULL) +
  theme_f6(base_pt = 5.75) +
  theme(legend.position = "none",
        axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 5.35, face = "bold", colour = COL_INK),
        axis.text.y = element_text(size = 5.35, face = "bold", hjust = 1, lineheight = 0.86, colour = COL_DARK),
        axis.title.x = element_text(size = 5.45),
        plot.margin = margin(0.0, 0.8, 0.4, 0.2, "mm"))

save_panel_pdf("Fig6g", 88.6, 54.8, function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))
  pushViewport(viewport(x = 0.0, y = 0.456, width = 1.0, height = 0.544, just = c("left", "bottom")))
  draw_6b_weblogo(); popViewport()
  pushViewport(viewport(x = 0.0, y = 0.000, width = 1.0, height = 0.456, just = c("left", "bottom")))
  print(p6b2, newpage = FALSE); popViewport()
})
