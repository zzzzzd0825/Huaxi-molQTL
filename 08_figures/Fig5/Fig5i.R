#!/usr/bin/env Rscript
# Figure 5i: BTA6 LAP3-NCAPG ABC links and multi-omics chromatin banner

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

ex_lap3 <- load_lap3_exons()

parse_bedpe_arcs <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(lines) & !grepl("^#", lines)]
  if (!length(lines)) return(data.table())
  dt <- fread(text = paste(lines, collapse = "\n"), sep = "\t", header = FALSE, data.table = TRUE)
  dt[, .(m1 = 0.5 * (as.numeric(V2) + as.numeric(V3)),
         m2 = 0.5 * (as.numeric(V5) + as.numeric(V6)),
         lbl = as.character(V7), score = as.numeric(V8))]
}
dt_abc_lap  <- parse_bedpe_arcs(file.path(TRK_DIR, "BTA6_LAP3_focal_0.0262.bedpe"))
dt_abc_ncap <- parse_bedpe_arcs(file.path(TRK_DIR, "BTA6_NCAPG_shared_0.0277.bedpe"))
dt_abc_oth  <- parse_bedpe_arcs(file.path(TRK_DIR, "BTA6_Other_ABC.bedpe"))

ex_ncapg <- read_tsv_fast(file.path(SD_DIR, "ncapg_canonical_exons.tsv"))
cn_s <- intersect(c("start", "exon_start", "bp_start", "start_bp"), names(ex_ncapg))[1]
cn_e <- intersect(c("end", "exon_end", "bp_end", "end_bp"), names(ex_ncapg))[1]
if (!is.na(cn_s) && !is.na(cn_e)) {
  ex_ncapg[, `:=`(es = as.numeric(get(cn_s)), ee = as.numeric(get(cn_e)))]
} else {
  ex_ncapg <- data.table(es = numeric(0), ee = numeric(0))
}

bg_specs <- list(
  list("ATAC-seq (0\u20134.0)",     file.path(SIG_DIR, "ATAC.bedgraph"),     4.00, "[0-4.0]",  COL_BLUE),
  list("H3K27ac (0\u20130.6)",      file.path(SIG_DIR, "H3K27ac.bedgraph"),  0.60, "[0-0.6]",  "#E67E22"),
  list("H3K4me3 (0\u20130.4)",      file.path(SIG_DIR, "H3K4me3.bedgraph"),  0.40, "[0-0.4]",  COL_GREEN),
  list("CTCF (0\u20131.0)",         file.path(SIG_DIR, "CTCF.bedgraph"),     1.00, "[0-1.0]",  COL_VIOLET),
  list("H3K27me3 (0\u20130.25)",    file.path(SIG_DIR, "H3K27me3.bedgraph"), 0.25, "[0-0.25]", "#B91C1C")
)
bg_data  <- lapply(bg_specs, function(sp) read_bed_plain(sp[[2]]))
dt_peaks <- read_bed_plain(file.path(TRK_DIR, "BTA6_Called_peaks.bed"))
dt_wgbs  <- read_bed_plain(file.path(TRK_DIR, "BTA6_WGBS_CpG_100bp.bedgraph"))
dt_cpgs  <- read_bed_plain(file.path(TRK_DIR, "BTA6_Assayed_CpGs.bed"))

draw_5i_chrom <- function() {
  xL0 <- 0.148; xL1 <- 0.550
  xR0 <- 0.584; xR1 <- 0.986
  xT0 <- 0.148; xT1 <- 0.986
  bp197_0 <- 37138000; bp197_1 <- 37335000
  map197 <- function(bp) xT0 + (xT1 - xT0) * (bp - bp197_0) / (bp197_1 - bp197_0)

  wP0 <- 37138752; wP1 <- 37142751
  wD0 <- 37329625; wD1 <- 37333624
  map4k <- function(bp, bx0, bx1, w0, w1) bx0 + (bx1 - bx0) * (bp - w0) / (w1 - w0)

  y_top_tick <- 0.946; y_arc_base <- 0.754; y_gene_c <- 0.702; y_rail_bot <- 0.622
  grid.rect(x = 0.5 * (map197(37140287) + map197(37194956)),
            y = 0.5 * (y_arc_base + y_top_tick),
            width = map197(37194956) - map197(37140287),
            height = y_top_tick - y_arc_base,
            gp = gpar(fill = "#E9DDF2", col = NA, alpha = 0.55))
  grid.lines(x = rep(map197(37183090), 2), y = c(y_gene_c - 0.014, y_arc_base + 0.070),
             gp = gpar(col = COL_CRIM, lty = 1, lwd = 0.55, alpha = 0.85))
  grid.text("chr6:37,183,090", x = map197(37183090) + 0.008, y = y_arc_base + 0.048, just = c("left", "center"),
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = COL_BLK))

  grid.lines(x = c(xT0, xT1), y = c(y_top_tick, y_top_tick), gp = gpar(col = COL_BLK, lwd = 0.45))
  tk197 <- c(37140000, 37190000, 37240000, 37290000, 37335000)
  for (tk in tk197) {
    tx <- map197(tk)
    grid.lines(x = c(tx, tx), y = c(y_top_tick, y_top_tick - 0.012), gp = gpar(col = COL_BLK, lwd = 0.40))
    grid.text(paste0(trimws(format(tk / 1000, big.mark = ",")), " kb"), x = tx, y = y_top_tick + 0.010,
              just = if (tk == 37335000) c("right", "bottom") else c("center", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 5.30, col = COL_BLK))
  }
  grid.text("Activity-by-contact\n(ABC) links", x = xT0 - 0.008, y = 0.848, just = c("right", "center"),
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, lineheight = 0.92, col = COL_BLK))
  grid.text("Ensembl 104", x = xT0 - 0.008, y = y_gene_c, just = c("right", "center"),
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = COL_BLK))

  grid.lines(x = c(xT0, xT1), y = c(y_arc_base, y_arc_base), gp = gpar(col = COL_RULE, lwd = 0.45))
  draw_abc_arc <- function(x1, x2, h, col, lwd, lty = 1, alpha = 1.0) {
    grid.bezier(x = c(x1, x1 + 0.15 * (x2 - x1), x2 - 0.15 * (x2 - x1), x2),
                y = c(y_arc_base, y_arc_base + h, y_arc_base + h, y_arc_base),
                gp = gpar(col = col, lwd = lwd, lty = lty, alpha = alpha))
  }
  for (i in seq_len(nrow(dt_abc_oth))) {
    a1 <- pmin(pmax(map197(dt_abc_oth$m1[i]), xT0), xT1)
    a2 <- pmin(pmax(map197(dt_abc_oth$m2[i]), xT0), xT1)
    draw_abc_arc(a1, a2, 0.030 + 0.005 * i, "#CBD5E1", lwd = 0.60, lty = 1, alpha = 0.82)
  }
  if (nrow(dt_abc_ncap)) {
    a1 <- map197(dt_abc_ncap$m1[1]); a2 <- map197(dt_abc_ncap$m2[1])
    draw_abc_arc(a1, a2, 0.072, COL_GREEN, lwd = 1.45)
  }
  if (nrow(dt_abc_lap)) {
    a1 <- map197(dt_abc_lap$m1[1]); a2 <- map197(dt_abc_lap$m2[1])
    draw_abc_arc(a1, a2, 0.145, COL_VIOLET, lwd = 1.55)
    draw_gene_mixed("LAP3", " ABC = 0.0262 (190.9 kb)", x = 0.5 * (a1 + a2), y = y_arc_base + 0.118, vjust = 0, col = COL_BLK, fontsize = 5.25)
  }
  if (nrow(dt_abc_ncap)) {
    a1_n <- map197(dt_abc_ncap$m1[1]); a2_n <- map197(dt_abc_ncap$m2[1])
    nx_lbl <- min(a1_n, a2_n) - 0.015
    draw_gene_mixed("NCAPG", " ABC = 0.0277 (54.3 kb)", x = nx_lbl, y = y_arc_base + 0.056, just_h = "right", vjust = 0.5, col = COL_BLK, fontsize = 5.30)
  }

  draw_gene_ex <- function(dt_ex, col_ex, g_start = NULL) {
    dt_v <- dt_ex[ee >= bp197_0 & es <= bp197_1]
    if (!nrow(dt_v)) return()
    bp_s <- if (!is.null(g_start)) max(g_start, bp197_0) else max(min(dt_v$es), bp197_0)
    bp_e <- min(max(dt_v$ee), bp197_1)
    x0 <- map197(bp_s); x1 <- map197(bp_e)
    grid.lines(x = c(x0, x1), y = c(y_gene_c, y_gene_c), gp = gpar(col = col_ex, lwd = 0.85))
    if (!is.null(g_start)) {
      grid.rect(x = x0, y = y_gene_c, width = 0.0020, height = 0.022, gp = gpar(fill = col_ex, col = NA))
    }
    for (k in seq_len(nrow(dt_v))) {
      xe0 <- map197(pmax(dt_v$es[k], bp197_0)); xe1 <- map197(pmin(dt_v$ee[k], bp197_1))
      w <- max(0.0018, xe1 - xe0)
      grid.rect(x = 0.5 * (xe0 + xe1), y = y_gene_c, width = w, height = 0.026, gp = gpar(fill = col_ex, col = NA))
    }
  }
  draw_gene_ex(ex_lap3, COL_VIOLET)
  draw_gene_ex(ex_ncapg, COL_GREEN, g_start = 37277323)
  for (gb in list(c(37169216, 37175026), c(37181075, 37301540))) {
    gx0 <- map197(gb[1]); gx1 <- map197(gb[2])
    grid.rect(x = 0.5 * (gx0 + gx1), y = y_gene_c, width = gx1 - gx0, height = 0.012,
              gp = gpar(fill = "#94A3B8", col = NA))
  }
  grid.text("LAP3\u2192", x = map197(37143600), y = y_gene_c - 0.020, just = c("left", "top"),
            gp = gpar(fontfamily = "Arial", fontface = "bold.italic", fontsize = 5.30, col = COL_BLK))
  grid.text("MED28\u2192", x = map197(37170500), y = y_gene_c - 0.044, just = c("left", "top"),
            gp = gpar(fontfamily = "Arial", fontface = "italic", fontsize = 5.30, col = COL_BLK))
  grid.lines(x = rep(map197(37172100), 2), y = c(y_gene_c - 0.006, y_gene_c - 0.042),
             gp = gpar(col = COL_MUTE, lwd = 0.35))
  grid.text("\u2190FAM184B", x = map197(37241000), y = y_gene_c - 0.020, just = "top",
            gp = gpar(fontfamily = "Arial", fontface = "italic", fontsize = 5.30, col = COL_BLK))
  grid.text("NCAPG\u2192", x = map197(37310000), y = y_gene_c - 0.020, just = "top",
            gp = gpar(fontfamily = "Arial", fontface = "bold.italic", fontsize = 5.30, col = COL_BLK))

  zL0 <- map197(wP0); zL1 <- map197(wP1)
  zR0 <- map197(wD0); zR1 <- map197(wD1)
  grid.rect(x = 0.5 * (zL0 + zL1), y = 0.5 * (y_rail_bot + y_arc_base),
            width = max(0.010, zL1 - zL0), height = y_arc_base - y_rail_bot,
            gp = gpar(fill = COL_VIOLET, alpha = 0.14, col = NA))
  grid.rect(x = 0.5 * (zL0 + zL1), y = 0.5 * (y_rail_bot + y_arc_base),
            width = max(0.010, zL1 - zL0), height = y_arc_base - y_rail_bot,
            gp = gpar(fill = NA, col = COL_VIOLET, lty = 1, lwd = 0.48, alpha = 0.78))
  grid.rect(x = 0.5 * (zR0 + zR1), y = 0.5 * (y_rail_bot + y_arc_base),
            width = max(0.010, zR1 - zR0), height = y_arc_base - y_rail_bot,
            gp = gpar(fill = COL_GREEN, alpha = 0.14, col = NA))
  grid.rect(x = 0.5 * (zR0 + zR1), y = 0.5 * (y_rail_bot + y_arc_base),
            width = max(0.010, zR1 - zR0), height = y_arc_base - y_rail_bot,
            gp = gpar(fill = NA, col = COL_GREEN, lty = 1, lwd = 0.48, alpha = 0.78))

  y_cards_top <- 0.562
  grid.polygon(x = c(zL0, zL1, xL1, xL0), y = c(y_rail_bot, y_rail_bot, y_cards_top, y_cards_top),
               gp = gpar(fill = COL_VIOLET, alpha = 0.13, col = NA))
  grid.polygon(x = c(zR0, zR1, xR1, xR0), y = c(y_rail_bot, y_rail_bot, y_cards_top, y_cards_top),
               gp = gpar(fill = COL_GREEN, alpha = 0.13, col = NA))

  grid.rect(x = 0.5 * (xL0 + xL1), y = 0.542, width = xL1 - xL0, height = 0.036, gp = gpar(fill = "#E9DDF2", col = NA))
  draw_gene_mixed("LAP3", " promoter (4 kb)", x = 0.5 * (xL0 + xL1), y = 0.542, col = COL_BLK, fontsize = 5.30)
  grid.rect(x = 0.5 * (xR0 + xR1), y = 0.542, width = xR1 - xR0, height = 0.036, gp = gpar(fill = "#DCF2DC", col = NA))
  grid.text("Distal ABC element (4 kb)", x = 0.5 * (xR0 + xR1), y = 0.542,
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = COL_BLK))

  y_trk_top <- 0.518; y_trk_bot <- 0.094
  grid.rect(x = 0.5 * (xL0 + xL1), y = 0.5 * (y_trk_top + y_trk_bot), width = xL1 - xL0,
            height = y_trk_top - y_trk_bot, gp = gpar(fill = "#FBF9FD", col = NA))
  grid.rect(x = 0.5 * (xR0 + xR1), y = 0.5 * (y_trk_top + y_trk_bot), width = xR1 - xR0,
            height = y_trk_top - y_trk_bot, gp = gpar(fill = "#F8FCF8", col = NA))

  p_hl0 <- map4k(37140620, xL0, xL1, wP0, wP1); p_hl1 <- map4k(37140880, xL0, xL1, wP0, wP1)
  grid.rect(x = 0.5 * (p_hl0 + p_hl1), y = 0.5 * (y_trk_top + y_trk_bot), width = p_hl1 - p_hl0,
            height = y_trk_top - y_trk_bot, gp = gpar(fill = COL_VIOLET, alpha = 0.12, col = NA))
  d_hl0 <- map4k(37330653, xR0, xR1, wD0, wD1); d_hl1 <- map4k(37332595, xR0, xR1, wD0, wD1)
  grid.rect(x = 0.5 * (d_hl0 + d_hl1), y = 0.5 * (y_trk_top + y_trk_bot), width = d_hl1 - d_hl0,
            height = y_trk_top - y_trk_bot, gp = gpar(fill = COL_GREEN, alpha = 0.11, col = NA))

  rel_w <- c(1.08, 1.08, 1.08, 1.08, 1.08, 0.72, 1.48)
  tot_w <- sum(rel_w); gap_t <- 0.008; avail_h <- (y_trk_top - y_trk_bot) - 6 * gap_t
  hs <- avail_h * rel_w / tot_w
  y_hi <- numeric(7); y_lo <- numeric(7); cur_y <- y_trk_top
  for (ti in 1:7) {
    y_hi[ti] <- cur_y; y_lo[ti] <- cur_y - hs[ti]; cur_y <- y_lo[ti] - gap_t
  }

  draw_sig_win <- function(dt, w0, w1, bx0, bx1, yl, yh, ymax, col) {
    sub <- dt[end >= w0 & start <= w1]
    grid.lines(x = c(bx0, bx1), y = c(yl, yl), gp = gpar(col = COL_RULE, lwd = 0.35))
    if (!nrow(sub)) return()
    s_c <- pmax(sub$start, w0); e_c <- pmin(sub$end, w1)
    x0 <- map4k(s_c, bx0, bx1, w0, w1); x1 <- map4k(e_c, bx0, bx1, w0, w1)
    val <- pmin(pmax(as.numeric(sub$score), 0), ymax)
    hh  <- (yh - yl) * 0.92 * (val / ymax)
    keep <- (hh > 0.0005) & (x1 > x0)
    if (any(keep)) {
      grid.rect(x = 0.5 * (x0[keep] + x1[keep]), y = yl + 0.5 * hh[keep],
                width = (x1[keep] - x0[keep]), height = hh[keep],
                gp = gpar(fill = col, col = col, lwd = 0.10))
    }
  }

  for (ti in 1:5) {
    sp <- bg_specs[[ti]]
    grid.text(sp[[1]], x = xL0 - 0.008, y = 0.5 * (y_lo[ti] + y_hi[ti]), just = c("right", "center"),
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.20, lineheight = 0.88, col = COL_BLK))
    draw_sig_win(bg_data[[ti]], wP0, wP1, xL0, xL1, y_lo[ti], y_hi[ti], sp[[3]], sp[[5]])
    draw_sig_win(bg_data[[ti]], wD0, wD1, xR0, xR1, y_lo[ti], y_hi[ti], sp[[3]], sp[[5]])
  }

  grid.text("Called peaks", x = xL0 - 0.008, y = 0.5 * (y_lo[6] + y_hi[6]), just = c("right", "center"),
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = COL_BLK))
  for (win_i in list(list(wP0, wP1, xL0, xL1), list(wD0, wD1, xR0, xR1))) {
    sub_pk <- dt_peaks[end >= win_i[[1]] & start <= win_i[[2]]]
    grid.lines(x = c(win_i[[3]], win_i[[4]]), y = rep(0.5 * (y_lo[6] + y_hi[6]), 2), gp = gpar(col = COL_RULE, lwd = 0.35))
    if (nrow(sub_pk)) {
      px0 <- map4k(pmax(sub_pk$start, win_i[[1]]), win_i[[3]], win_i[[4]], win_i[[1]], win_i[[2]])
      px1 <- map4k(pmin(sub_pk$end, win_i[[2]]),   win_i[[3]], win_i[[4]], win_i[[1]], win_i[[2]])
      grid.rect(x = 0.5 * (px0 + px1), y = 0.5 * (y_lo[6] + y_hi[6]), width = pmax(0.002, px1 - px0),
                height = (y_hi[6] - y_lo[6]) * 0.65, gp = gpar(fill = "#334155", col = NA))
    }
  }

  yl7 <- y_lo[7]; yh7 <- y_hi[7]; y_rug <- yl7 + 0.009
  grid.text("DNA methylation\n(WGBS, 0\u2013100%)", x = xL0 - 0.008, y = 0.5 * (yl7 + yh7), just = c("right", "center"),
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.20, lineheight = 0.88, col = COL_BLK))
  draw_sig_win(dt_wgbs, wP0, wP1, xL0, xL1, y_rug, yh7, 100.0, "#0D9488")
  draw_sig_win(dt_wgbs, wD0, wD1, xR0, xR1, y_rug, yh7, 100.0, "#0D9488")
  for (win_i in list(list(wP0, wP1, xL0, xL1), list(wD0, wD1, xR0, xR1))) {
    sub_cg <- dt_cpgs[end >= win_i[[1]] & start <= win_i[[2]]]
    if (nrow(sub_cg)) {
      xm <- map4k(0.5 * (sub_cg$start + sub_cg$end), win_i[[3]], win_i[[4]], win_i[[1]], win_i[[2]])
      grid.segments(x0 = xm, x1 = xm, y0 = yl7 + 0.001, y1 = y_rug - 0.002, gp = gpar(col = COL_BLK, lwd = 0.30))
    }
  }

  grid.lines(x = c(xL0, xL1), y = c(y_trk_bot, y_trk_bot), gp = gpar(col = COL_BLK, lwd = 0.45))
  grid.lines(x = c(xR0, xR1), y = c(y_trk_bot, y_trk_bot), gp = gpar(col = COL_BLK, lwd = 0.45))
  for (tk in c(37139000, 37140000, 37141000, 37142000)) {
    tx <- map4k(tk, xL0, xL1, wP0, wP1)
    grid.lines(x = c(tx, tx), y = c(y_trk_bot, y_trk_bot - 0.010), gp = gpar(col = COL_BLK, lwd = 0.40))
    grid.text(sprintf("%.3f", tk / 1e6), x = tx, y = y_trk_bot - 0.015, just = c("center", "top"),
              gp = gpar(fontfamily = "Arial", fontsize = 5.30, col = COL_BLK))
  }
  for (tk in c(37330000, 37331000, 37332000, 37333000)) {
    tx <- map4k(tk, xR0, xR1, wD0, wD1)
    grid.lines(x = c(tx, tx), y = c(y_trk_bot, y_trk_bot - 0.010), gp = gpar(col = COL_BLK, lwd = 0.40))
    grid.text(sprintf("%.3f", tk / 1e6), x = tx, y = y_trk_bot - 0.015, just = c("center", "top"),
              gp = gpar(fontfamily = "Arial", fontsize = 5.30, col = COL_BLK))
  }
  grid.text("Chromosome 6 position (Mb, ARS-UCD1.2)", x = 0.5 * (xL0 + xR1), y = 0.002, just = c("center", "bottom"),
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.55, col = COL_BLK))
}

save_panel_pdf("Fig5i", 178.6, 55.6, function() {
  grid.newpage(); grid.rect(gp = gpar(fill = "#FFFFFF", col = NA)); draw_5i_chrom()
})
