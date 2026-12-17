#!/usr/bin/env Rscript
# Figure 6f: Vertebrate conservation and domain truncation in LAP3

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

nsp3 <- data.table::fread(file.path(PRED_DIR, "netsurfp3_all.csv"), data.table = TRUE, showProgress = FALSE)
setnames(nsp3, trimws(names(nsp3)))
nsp3[, id_clean := gsub("^>", "", trimws(id))]
df_cons <- read_tsv_fast(file.path(AUX_F6, "compara_252vert_per_res.tsv"))
df_dom  <- read_tsv_fast(file.path(PHY_SD, "lap3_exon_domain_map.tsv"))
draw_6a <- function() {
  pushViewport(viewport(x = 0.180, y = 0.03, width = 0.810, height = 0.95,
                        just = c("left", "bottom"), xscale = c(0, 524), yscale = c(0, 15.8)))

  grid.rect(x = 341.0, y = 8.60, width = 106.0, height = 12.00, default.units = "native",
            gp = gpar(fill = "#FEE2E2", alpha = 0.42, col = NA))

  c_y0 <- 9.55; c_h <- 5.05
  cx <- as.numeric(df_cons$resi)
  cy <- c_y0 + c_h * as.numeric(df_cons$pct_id_w7) / 100.0
  grid.polygon(x = c(cx, rev(cx)), y = c(cy, rep(c_y0, length(cx))), default.units = "native",
               gp = gpar(fill = COL_SKY, alpha = 0.48, col = NA))
  grid.lines(x = cx, y = cy, default.units = "native", gp = gpar(col = COL_BLUE, lwd = 0.65))
  c_exc <- df_cons[resi >= 288 & resi <= 394]
  grid.lines(x = as.numeric(c_exc$resi), y = c_y0 + c_h * as.numeric(c_exc$pct_id_w7) / 100.0,
             default.units = "native", gp = gpar(col = COL_CRIM, lwd = 0.85))
  grid.lines(x = c(1, 519), y = c(c_y0, c_y0), default.units = "native", gp = gpar(col = COL_DARK, lwd = 0.42))
  grid.lines(x = c(1, 1), y = c(c_y0, c_y0 + c_h), default.units = "native", gp = gpar(col = COL_DARK, lwd = 0.42))
  for (tk in c(0, 50, 100)) {
    ty <- c_y0 + c_h * tk / 100.0
    grid.lines(x = c(-7, 1), y = c(ty, ty), default.units = "native", gp = gpar(col = COL_DARK, lwd = 0.36))
    grid.text(as.character(tk), x = -11, y = ty, just = "right", default.units = "native",
              gp = gpar(fontfamily = "Arial", fontsize = 5.35, col = COL_DARK))
  }
  grid.text("Identity (%)", x = -64, y = c_y0 + 0.50 * c_h, rot = 90, just = "center", default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.45, col = COL_INK))
  grid.text("Exons 1-7: 77.7%", x = 144, y = c_y0 + 0.72, just = "center", default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = "#000000"))
  grid.text("Exons 8-10: 94.8%", x = 341, y = c_y0 + 0.72, just = "center", default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = "#000000"))

  q3_leg <- list(c(184, COL_CRIM, "\u03b1-helix"), c(298, COL_BLUE, "\u03b2-strand"), c(420, COL_BORDER, "Coil"))
  for (ql in q3_leg) {
    qx <- as.numeric(ql[1])
    grid.rect(x = qx, y = 15.18, width = 14, height = 0.44, default.units = "native",
              gp = gpar(fill = ql[2], col = "#000000", lwd = 0.25))
    grid.text(ql[3], x = qx + 12, y = 15.18, just = c("left", "center"), default.units = "native",
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = "#000000"))
  }

  grid.text("Wild-type\n(519 aa)", x = -10, y = 7.20, just = c("right", "center"), default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, lineheight = 0.88, col = "#000000"))
  grid.rect(x = 260, y = 7.20, width = 519, height = 1.28, default.units = "native",
            gp = gpar(fill = "#FFFFFF", col = "#000000", lwd = 0.48))
  grid.rect(x = 107.5, y = 7.20, width = 145, height = 1.28, default.units = "native",
            gp = gpar(fill = "#BFDBFE", col = COL_BLUE, lwd = 0.42))
  grid.rect(x = 350.0, y = 7.20, width = 338, height = 1.28, default.units = "native",
            gp = gpar(fill = COL_PEACH, col = COL_AMBER, lwd = 0.42))
  grid.rect(x = 341.0, y = 7.20, width = 106, height = 1.42, default.units = "native",
            gp = gpar(fill = adjustcolor(COL_CRIM, alpha.f = 0.26), col = COL_CRIM, lwd = 0.72))

  grid.text("M17 N-terminal", x = 107.5, y = 7.20, just = "center", default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))
  grid.text("Exons 8-10", x = 341.0, y = 7.20, just = "center", default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))
  grid.text("M17 C-terminal", x = 456.5, y = 7.20, just = "center", default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))

  for (ex_p in as.numeric(df_dom$aa_end)[as.numeric(df_dom$aa_end) < 519]) {
    grid.lines(x = c(ex_p, ex_p), y = c(6.34, 6.56), default.units = "native", gp = gpar(col = "#64748B", lwd = 0.35))
  }
  zn_lig <- data.table(aa  = c(282,   287,   305,   364,   366),
                       xd  = c(270.0, 287.0, 308.0, 354.0, 376.0),
                       yd  = c(8.75,  8.12,  8.75,  8.15,  8.75),
                       col = c(COL_BLUE, COL_BLUE, COL_CRIM, COL_CRIM, COL_CRIM))
  for (zi in seq_len(nrow(zn_lig))) {
    grid.lines(x = c(zn_lig$aa[zi], zn_lig$xd[zi]), y = c(7.84, zn_lig$yd[zi]),
               default.units = "native", gp = gpar(col = zn_lig$col[zi], lwd = 0.45))
  }
  grid.points(x = zn_lig$xd, y = zn_lig$yd, pch = 23, size = unit(0.92, "mm"), default.units = "native",
              gp = gpar(fill = zn_lig$col, col = "#000000", lwd = 0.35))
  grid.text("3/5 Zn(II) ligands", x = 262, y = 8.48, just = c("right", "center"), default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))

  wt_q3 <- nsp3[id_clean == "LAP3_WT_519aa"]
  wt_q3[, `:=`(n = as.numeric(n), qc = ifelse(trimws(q3) == "H", COL_CRIM, ifelse(trimws(q3) == "E", COL_BLUE, COL_BORDER)))]
  grid.text("Wild-type\nstructure", x = -10, y = 5.45, just = "right", default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, lineheight = 1.05, col = "#000000"))
  grid.rect(x = wt_q3$n, y = rep(5.45, nrow(wt_q3)), width = 1.05, height = 0.72, default.units = "native",
            gp = gpar(fill = wt_q3$qc, col = NA))

  grid.text("\u0394Exons 8-10\n(NMD target)", x = -10, y = 3.25, just = "right", default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, lineheight = 0.88, col = "#000000"))
  grid.rect(x = 416.5, y = 3.25, width = 205, height = 1.24, default.units = "native",
            gp = gpar(fill = "#E8EDF3", col = COL_BORDER, lwd = 0.40))
  grid.rect(x = 144.0, y = 3.25, width = 287, height = 1.24, default.units = "native",
            gp = gpar(fill = "#BFDBFE", col = COL_BLUE, lwd = 0.42))
  grid.rect(x = 300.5, y = 3.25, width = 26, height = 1.24, default.units = "native",
            gp = gpar(fill = COL_VIOLET, col = "#000000", lwd = 0.48))
  grid.text("Exons 1-7 (287 aa)", x = 144, y = 3.25, just = "center", default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))
  grid.text("26 aa FS \u2192 TGA*\n(PTC codon 314)", x = 322, y = 3.25, just = c("left", "center"), default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, lineheight = 0.90, col = "#000000"))

  grid.lines(x = c(1, 519), y = c(1.65, 1.65), default.units = "native", gp = gpar(col = COL_DARK, lwd = 0.42))
  for (tk in c(1, 100, 200, 300, 400, 500)) {
    grid.lines(x = c(tk, tk), y = c(1.65, 1.38), default.units = "native", gp = gpar(col = COL_DARK, lwd = 0.38))
    grid.text(if (tk == 500) "500 aa" else as.character(tk), x = tk, y = 1.20, just = "top", default.units = "native",
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = COL_DARK))
  }
  popViewport()
}

save_panel_pdf("Fig6f", 88.6, 54.8, function() {
  grid.newpage(); grid.rect(gp = gpar(fill = "#FFFFFF", col = NA)); draw_6a()
})
