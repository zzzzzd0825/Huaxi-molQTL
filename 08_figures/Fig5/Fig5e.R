#!/usr/bin/env Rscript
# Figure 5e: LAP3-NCAPG haplotype architecture

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig5_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig5",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig5")
  )) {
    if (file.exists(file.path(cand, "Fig5_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig5 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig5_common.R"))

draw_5e_hap <- function() {
  draw_wedge <- function(xt0, xt1, yt, xb0, xb1, yb, hex, a0, a1) {
    rgbv <- as.numeric(col2rgb(hex)) / 255
    for (s in 0:24) {
      t0 <- s / 25; t1 <- (s + 1) / 25
      al <- a0 + (a1 - a0) * 0.5 * (t0 + t1)
      col_s <- rgb(rgbv[1], rgbv[2], rgbv[3], alpha = al)
      grid.polygon(
        x = c(xt0 + (xb0 - xt0) * t0, xt1 + (xb1 - xt1) * t0, xt1 + (xb1 - xt1) * t1, xt0 + (xb0 - xt0) * t1),
        y = c(yt + (yb - yt) * t0, yt + (yb - yt) * t0, yt + (yb - yt) * t1, yt + (yb - yt) * t1),
        gp = gpar(fill = col_s, col = NA)
      )
    }
  }
  yrs <- c(0.75, 0.44, 0.13); eh <- 0.080
  pills <- list(c("H1 (A)", "#E2E8F0"), c("H2 (G)", "#FDE2E2"), c("H3 (G)", "#DCFCE7"))
  lap3_wt <- list(c("1-5", 0.088, 0.136), c("6-7", 0.156, 0.194), c("8", 0.214, 0.240),
                  c("9", 0.252, 0.278), c("10", 0.290, 0.316), c("11", 0.342, 0.368), c("12-13", 0.388, 0.440))
  lap3_sk <- lap3_wt[c(1, 2, 6, 7)]
  ncapg_b <- list(c("1", 0.592, 0.604), c("2", 0.612, 0.623), c("3", 0.631, 0.642), c("4", 0.650, 0.661),
                  c("8", 0.708, 0.724), c("9", 0.764, 0.802), c("14", 0.848, 0.868), c("21", 0.905, 0.942))

  draw_wedge(0.208, 0.322, 0.68, 0.198, 0.332, 0.51, COL_CRIM, 0.16, 0.50)
  draw_wedge(0.778, 0.788, 0.37, 0.765, 0.801, 0.20, COL_GREEN, 0.50, 0.16)

  for (ri in 1:3) {
    yc <- yrs[ri]; yt <- yc + 0.5 * eh; yb <- yc - 0.5 * eh
    grid.roundrect(x = 0.041, y = yc, width = 0.072, height = 0.120, r = unit(0.9, "mm"),
                   gp = gpar(fill = pills[[ri]][2], col = NA))
    grid.text(pills[[ri]][1], x = 0.041, y = yc, just = "center",
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = COL_BLK))

    lb <- if (ri == 1) lap3_wt else lap3_sk
    grid.lines(x = c(0.084, 0.452), y = c(yc, yc), gp = gpar(col = COL_SLATE, lwd = 0.55))
    for (ei in seq_len(length(lb) - 1L)) {
      xa <- as.numeric(lb[[ei]][3]); xb <- as.numeric(lb[[ei + 1L]][2]); xm <- 0.5 * (xa + xb)
      is_skip_gap <- (ri > 1L && ei == 2L)
      if (!is_skip_gap) {
        grid.lines(x = c(xa, xm, xb), y = c(yc, yc + 0.025, yc), gp = gpar(col = COL_SLATE, lwd = 0.55))
      }
    }
    for (ex in lb) {
      x0 <- as.numeric(ex[2]); x1 <- as.numeric(ex[3])
      is_c <- ex[1] %in% c("8", "9", "10")
      grid.rect(x = 0.5 * (x0 + x1), y = yc, width = x1 - x0, height = eh,
                gp = gpar(fill = if (is_c) "#FAD4D4" else "#FFFFFF",
                          col  = if (is_c) COL_CRIM else COL_BLK, lwd = 0.55))
      if (ri == 1) {
        grid.text(ex[1], x = 0.5 * (x0 + x1), y = yt + 0.024, just = "bottom",
                  gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = COL_BLK))
      }
    }

    if (ri == 1) {
      grid.text("chr6:37,166,897", x = 0.005, y = yt + 0.100, just = c("left", "bottom"),
                gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.10, col = COL_BLK))
      draw_gene_mixed("LAP3", " full-length (519 aa; low skip)", x = 0.340, y = yt + 0.100, vjust = 0, col = COL_BLK, fontsize = 5.25)
      grid.text("Exon 8-10 cassette", x = 0.265, y = yb - 0.018, just = "top",
                gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = COL_BLK))
    } else {
      grid.bezier(x = c(0.194, 0.232, 0.306, 0.342), y = c(yt, yt + 0.062, yt + 0.062, yt),
                  gp = gpar(col = COL_CRIM, lwd = 1.25))
      grid.lines(x = c(0.354, 0.354), y = c(yb + 0.004, yt - 0.004), gp = gpar(col = COL_CRIM, lwd = 1.5))
      draw_gene_mixed("LAP3", " \u2191 E7-E11 skip (313 aa)", x = 0.265, y = yt + 0.074, vjust = 0, col = COL_BLK, fontsize = 5.25)
      grid.text("Exon 11 premature stop", x = 0.220, y = yb - 0.018, just = "top",
                gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = COL_BLK))
    }

    grid.lines(x = c(0.456, 0.582), y = c(yc, yc), gp = gpar(col = COL_MUTE, lty = 1, lwd = 0.55))
    grid.text("//", x = 0.518, y = yc + 0.025, just = "bottom", gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = COL_BLK))
    grid.text(if (ri == 3) "chr6:37,151,618 to rs109570900,\n191.8 kb (r\u00b2 = 0.49)" else "191.8 kb",
              x = 0.528, y = yb - 0.014, just = "top",
              gp = gpar(fontfamily = "Arial", fontface = if (ri == 3) "bold" else "plain",
                        fontsize = if (ri == 3) 5.15 else 5.25, lineheight = 0.90, col = COL_BLK))

    grid.lines(x = c(0.588, 0.956), y = c(yc, yc), gp = gpar(col = COL_SLATE, lwd = 0.55))
    for (ex in ncapg_b) {
      x0 <- as.numeric(ex[2]); x1 <- as.numeric(ex[3])
      grid.rect(x = 0.5 * (x0 + x1), y = yc, width = x1 - x0, height = eh,
                gp = gpar(fill = "#FFFFFF", col = COL_BLK, lwd = 0.55))
      if (ri == 1 && ex[1] %in% c("1", "9", "21")) {
        grid.text(ex[1], x = 0.5 * (x0 + x1), y = yt + 0.024, just = "bottom",
                  gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = COL_BLK))
      }
    }
    grid.lines(x = c(0.783, 0.783), y = c(yb + 0.004, yt - 0.004),
               gp = gpar(col = if (ri <= 2) COL_TERRA else COL_GREEN, lwd = 1.5))
    if (ri <= 2) {
      draw_gene_mixed("NCAPG", "-Ile442", x = 0.755, y = yt + 0.085, vjust = 0, col = COL_BLK, fontsize = 5.35)
      grid.text("c.1326T (p.Ile442)", x = 0.795, y = yb - 0.018, just = "top",
                gp = gpar(fontfamily = "Arial", fontsize = 5.30, col = COL_BLK))
    } else {
      draw_gene_mixed("NCAPG", "-Met442", x = 0.755, y = yt + 0.072, vjust = 0, col = COL_BLK, fontsize = 5.35)
      grid.text("c.1326G (p.Met442)", x = 0.795, y = yb - 0.018, just = "top",
                gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = COL_BLK))
    }
  }
}

save_panel_pdf("Fig5e", 87.5, 36.1, function() {
  grid.newpage(); grid.rect(gp = gpar(fill = "#FFFFFF", col = NA)); draw_5e_hap()
})
