#!/usr/bin/env Rscript
# Figure 4a: BTA5 SMDT1 4-track GWAS and cis-molQTL LD stack

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig4_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig4",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig4")
  )) {
    if (file.exists(file.path(cand, "Fig4_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig4 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig4_common.R"))

reg_rows <- read_tsv_fast(file.path(PAL_DIR, "SMDT1_regional_display.tsv"))
wge_rows <- read_tsv_fast(file.path(SM_WASP, "window_genes_exons.tsv"))
lo_bp <- 113012000; hi_bp <- 113100000
lo_m  <- lo_bp / 1e6; hi_m <- hi_bp / 1e6; span_m <- hi_m - lo_m
lo_pad <- lo_m - 0.015 * span_m; hi_pad <- hi_m + 0.015 * span_m
lead_sqtl_x <- 113.043067

trk_meta <- list(
  list(src = "Hind leg circumference GWAS (n = 1,143)", ylab = "Hind leg\nGWAS", y0 = 91.5, h = 21.5, scale = 8.4,  tks = c(0, 3, 6),
       lpos = 113.032731, rsid = "rs211481347", ldx = -0.025, ly = 7.2, hj = 1, h4_txt = NULL),
  list(src = "Muscle sQTL: donor chr5:113,041,132",   ylab = "Muscle\nsQTL",   y0 = 64.5, h = 22.8, scale = 27.5, tks = c(0, 10, 20),
       lpos = 113.043067, rsid = "rs41257417",  ldx = 0.055,  ly = 25.0, hj = 0, h4_txt = "PP.H4 = 0.916"),
  list(src = "Muscle eQTL (n = 430)",                  ylab = "Muscle\neQTL",   y0 = 39.8, h = 20.5, scale = 13.5, tks = c(0, 5, 10),
       lpos = 113.093984, rsid = "rs381628440", ldx = -0.145, ly = 12.6, hj = 1, h4_txt = "PP.H4 = 0.906"),
  list(src = "Liver eQTL (n = 302)",                   ylab = "Liver\neQTL",    y0 = 16.8, h = 19.0, scale = 8.4,  tks = c(0, 3, 6),
       lpos = 113.019511, rsid = "rs110126252", ldx = 0.305,  ly = 7.5, hj = 0, h4_txt = "PP.H4 = 0.903")
)

assoc_l <- list(); ax_l <- list(); ytk_l <- list(); rs_l <- list(); h4_l <- list(); ptr_l <- list()
for (i in seq_along(trk_meta)) {
  tm <- trk_meta[[i]]
  sub <- copy(reg_rows[label == tm$src & as.numeric(pos) >= lo_bp & as.numeric(pos) <= hi_bp])
  sub[, `:=`(x = as.numeric(pos) / 1e6, yv = -log10(pmax(as.numeric(P), 1e-300)), rv = suppressWarnings(as.numeric(r2)))]
  sub[is.na(rv), rv := 0]
  sub[, `:=`(col = ld_r2_col(rv), is_lead = abs(x - tm$lpos) == min(abs(x - tm$lpos)))]
  sub[, yy := tm$y0 + pmin(1.0, yv / tm$scale) * tm$h]
  setorder(sub, rv, is_lead)
  assoc_l[[i]] <- sub[, .(x, y = yv, yy, col, is_lead, rv)]
  ax_l[[i]] <- data.table(y0 = tm$y0, y1 = tm$y0 + tm$h, lbl = tm$ylab)
  ytk_l[[i]] <- data.table(y = tm$y0 + (tm$tks / tm$scale) * tm$h, lbl = sprintf("%d", tm$tks))
  if (!is.null(tm$h4_txt)) {
    h4_l[[length(h4_l) + 1L]] <- data.table(x = lo_m + 0.010 * span_m, y = tm$y0 + tm$h + 0.2, lbl = tm$h4_txt, hj = 0)
  }
  ld_r <- sub[is_lead == TRUE][1L]
  xl <- ld_r$x + tm$ldx * span_m
  yl <- tm$y0 + (tm$ly / tm$scale) * tm$h
  rs_l[[i]] <- data.table(x = xl, y = yl, hj = tm$hj, lbl = tm$rsid)
  if (abs(xl - ld_r$x) > 0.004 * span_m || abs(yl - ld_r$yy) > 1.2) {
    ptr_l[[length(ptr_l) + 1L]] <- data.table(
      x0 = xl + (if (tm$hj == 0) -0.004 else 0.004) * span_m,
      y0 = yl - 0.45,
      x1 = ld_r$x + (if (tm$hj == 0) 0.006 else -0.006) * span_m,
      y1 = ld_r$yy + 0.65
    )
  }
}

gwas_sq <- assoc_l[[1]][which.min(abs(x - lead_sqtl_x))]
rs_extra <- data.table(
  x = lead_sqtl_x + 0.050 * span_m,
  y = trk_meta[[1]]$y0 + (7.0 / trk_meta[[1]]$scale) * trk_meta[[1]]$h,
  hj = 0,
  lbl = "rs41257417"
)
ptr_extra <- data.table(
  x0 = rs_extra$x - 0.004 * span_m, y0 = rs_extra$y - 0.45,
  x1 = gwas_sq$x + 0.006 * span_m,  y1 = gwas_sq$yy + 0.55
)

pts_4a <- rbindlist(assoc_l)
ax_4a  <- rbindlist(ax_l)
ytk_4a <- rbindlist(ytk_l)
rs_4a  <- rbind(rbindlist(rs_l), rs_extra)
ptr_4a <- rbind(rbindlist(ptr_l), ptr_extra)
h4_4a  <- rbindlist(h4_l)
sub_g <- prep_smdt1_genes(wge_rows, lo_m, hi_m)
sub_ex <- merge(
  wge_rows[feature == "exon" & as.numeric(end) / 1e6 >= lo_m & as.numeric(start) / 1e6 <= hi_m,
           .(gene_id, ex0 = pmax(as.numeric(start) / 1e6, lo_m), ex1 = pmin(as.numeric(end) / 1e6, hi_m))],
  sub_g[, .(gene_id, yg, is_focal)], by = "gene_id"
)
min_ew <- 0.0010 * span_m
sub_ex[ex1 - ex0 < min_ew, `:=`(ex0 = 0.5 * (ex0 + ex1) - 0.5 * min_ew, ex1 = 0.5 * (ex0 + ex1) + 0.5 * min_ew)]

niu_4a <- data.table(
  y     = seq(118.2, 102.6, length.out = 5L),
  fill  = rev(BIN_COLS),
  label = c("0.8 < r\u00b2 \u2264 1.0", "0.6 < r\u00b2 \u2264 0.8", "0.4 < r\u00b2 \u2264 0.6",
            "0.2 < r\u00b2 \u2264 0.4", "0.0 \u2264 r\u00b2 \u2264 0.2")
)
leg4_x0 <- hi_m - 0.220 * span_m; leg4_w <- 0.017 * span_m; leg4_h <- 2.15

y_brk_4a <- c(6.2, 0.5 * (ax_4a$y0 + ax_4a$y1))
y_lbl_4a <- c("Genes", ax_4a$lbl)
bx_4a    <- c(113.02, 113.04, 113.06, 113.08, 113.10)

pa <- ggplot() +
  annotate("rect", xmin = 113.020, xmax = 113.062, ymin = 0.8, ymax = 119.5, fill = "#EFF6FF", alpha = 0.78) +
  annotate("rect", xmin = 113.040978, xmax = 113.044677, ymin = 0.8, ymax = 114.5, fill = "#CBB1D5", alpha = 0.28) +
  annotate("segment", x = lead_sqtl_x, xend = lead_sqtl_x, y = 0.8, yend = 114.5,
           colour = "#6A3D9A", linewidth = 0.32, alpha = 0.70) +
  geom_segment(data = ax_4a, aes(x = lo_pad, xend = hi_pad, y = y0, yend = y0), colour = "#475569", linewidth = 0.28) +
  geom_segment(data = ax_4a, aes(x = lo_pad, xend = lo_pad, y = y0, yend = y1), colour = "#000000", linewidth = 0.38) +
  geom_segment(data = ytk_4a, aes(x = lo_pad - 0.008 * span_m, xend = lo_pad, y = y, yend = y), colour = "#000000", linewidth = 0.32) +
  geom_text(data = ytk_4a, aes(x = lo_pad - 0.012 * span_m, y = y, label = lbl),
            hjust = 1, vjust = 0.5, size = 5.45 / .pt, family = "Arial", colour = "#000000") +
  geom_segment(data = sub_g, aes(x = x0, xend = x1, y = yg, yend = yg,
                                 colour = ifelse(is_focal, "#E31A1C", "#64748B"),
                                 linewidth = ifelse(is_focal, 0.65, 0.34))) +
  geom_rect(data = sub_ex, aes(xmin = ex0, xmax = ex1, ymin = yg - 0.65, ymax = yg + 0.65,
                               fill = ifelse(is_focal, "#E31A1C", "#64748B")), colour = NA) +
  geom_text(data = sub_g, aes(x = lx_ov, y = yg + 1.80, label = gene, hjust = hj_g,
                              fontface = ifelse(is_focal, "bold.italic", "italic")),
            colour = "#000000", vjust = 0, size = 5.40 / .pt, family = "Arial") +
  geom_point(data = pts_4a[!is_lead & rv <= 0.20], aes(x = x, y = yy, fill = col),
             shape = 21, colour = "#000000", stroke = 0.14, size = 0.90, alpha = 0.85) +
  geom_point(data = pts_4a[!is_lead & rv > 0.20], aes(x = x, y = yy, fill = col),
             shape = 21, colour = "#000000", stroke = 0.18, size = 1.18, alpha = 0.92) +
  geom_segment(data = ptr_4a, aes(x = x0, xend = x1, y = y0, yend = y1), colour = "#475569", linewidth = 0.28) +
  geom_point(data = pts_4a[is_lead == TRUE], aes(x = x, y = yy), shape = 23, size = 2.25,
             fill = "#6A3D9A", colour = "white", stroke = 0.55) +
  geom_text(data = rs_4a, aes(x = x, y = y, label = lbl, hjust = hj),
            vjust = 0.5, size = 5.45 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 0.90) +
  geom_text(data = h4_4a, aes(x = x, y = y, label = lbl, hjust = hj), vjust = 1,
            size = 5.45 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("text", x = leg4_x0, y = 121.8, label = "r\u00b2",
           hjust = 0, vjust = 0.5, size = 5.60 / .pt, fontface = "bold.italic", family = "Arial", colour = "#000000") +
  geom_rect(data = niu_4a,
            aes(xmin = leg4_x0, xmax = leg4_x0 + leg4_w, ymin = y - 0.5 * leg4_h, ymax = y + 0.5 * leg4_h, fill = fill),
            colour = "#000000", linewidth = 0.22) +
  geom_text(data = niu_4a, aes(x = leg4_x0 + leg4_w + 0.012 * span_m, y = y, label = label),
            hjust = 0, vjust = 0.5, size = 5.35 / .pt, family = "Arial", colour = "#000000") +
  scale_fill_identity() + scale_colour_identity() + scale_linewidth_identity() +
  scale_x_continuous(breaks = bx_4a, labels = sprintf("%.2f", bx_4a), expand = c(0, 0)) +
  scale_y_continuous(breaks = y_brk_4a, labels = y_lbl_4a, expand = c(0, 0)) +
  coord_cartesian(xlim = c(lo_pad, hi_pad), ylim = c(0.5, 124.2), clip = "off") +
  labs(x = "Chromosome 5 position (Mb, ARS-UCD1.2)", y = "\u2212log10(P)") +
  theme_f4(5.9) +
  theme(axis.line.y  = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y  = element_text(size = 5.55, face = "bold", colour = "#000000", margin = margin(r = 4.2, unit = "mm"), lineheight = 0.90),
        axis.title.y = element_text(size = 5.85, face = "bold", colour = "#000000", margin = margin(r = 0.6, unit = "mm")),
        axis.text.x  = element_text(size = 5.50, colour = "#000000"),
        axis.title.x = element_text(size = 5.80, face = "bold", colour = "#000000", hjust = 0.99, margin = margin(t = 0.3, unit = "mm")),
        plot.margin  = margin(0.5, 0.8, 0.3, 0.4, "mm"))

save_panel_pdf("Fig4a", 92.2, 78.3, function() {
  print(pa, newpage = FALSE)
})
