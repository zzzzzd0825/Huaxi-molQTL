#!/usr/bin/env Rscript
# Figure 5a: Genome-wide GWAS summary and 500-kb BTA6 zoom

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

wg_ax <- read_tsv_fast(file.path(WG_DIR, "COJO_100kb", "chromosomes.tsv"))[chr >= 1 & chr <= 29]
setorder(wg_ax, chr)
wg_ax[, c_off := c(0, cumsum(as.numeric(length) + 5e6)[-.N])]
wg_ax[, `:=`(c_end = c_off + as.numeric(length), c_mid = c_off + 0.5 * as.numeric(length))]
wg_tot <- max(wg_ax$c_end)

tl_col   <- read_tsv_fast(file.path(WG_DIR, "COJO_Bonferroni_legend8", "trait_labels_colours.tsv"))
wg_pal   <- setNames(tl_col$colour, tl_col$trait)
wg_leads <- read_tsv_fast(file.path(WG_DIR, "COJO_Bonferroni_legend8", "sentinel_gene_trait_labels.tsv"))

dt_wg <- read_tsv_fast(file.path(WG_DIR, "COJO_100kb", "plot_points.tsv.gz"))[chr >= 1 & chr <= 29]
dt_wg <- merge(dt_wg, wg_ax[, .(chr, c_off)], by = "chr")
dt_wg[, `:=`(
  gx = c_off + as.numeric(bp),
  gy = pmin(18.2, -log10(pmax(as.numeric(p), 1e-300))),
  col = ifelse(trait %in% names(wg_pal), unname(wg_pal[trait]), "#94A3B8")
)]
dt_wg_hi <- dt_wg[gy >= 4.4][order(gy)]
dt_wg_bg <- dt_wg[gy < 4.4]
dt_wg_bg[, bkey := paste(chr, floor(as.numeric(bp) / 2.5e6), floor(gy / 0.35), sep = "_")]
dt_wg_bg <- dt_wg_bg[!duplicated(bkey)]

c6_lap_x <- wg_ax[chr == 6]$c_off + 37.27e6
c6_fam_x <- wg_ax[chr == 6]$c_off + 35.98e6
c14_pl_x <- wg_ax[chr == 14]$c_off + 23.34e6
c14_rb_x <- wg_ax[chr == 14]$c_off + 26.21e6
box_w <- 0.032 * wg_tot
box_x0 <- c6_lap_x - 0.5 * box_w
box_x1 <- c6_lap_x + 0.5 * box_w
box_u0 <- box_x0 / wg_tot
box_u1 <- box_x1 / wg_tot

wg_leads[, gx_ld := as.numeric(x)]
wg_leads[, gy_ld := pmin(18.2, as.numeric(y))]
wg_leads[, lfill := ifelse(trait %in% names(wg_pal), unname(wg_pal[trait]), COL_CRIM)]

p5a1 <- ggplot() +
  geom_rect(data = wg_ax[chr %% 2 == 0], aes(xmin = c_off, xmax = c_end, ymin = 0, ymax = 18.8), fill = "#F1F5F9") +
  geom_hline(yintercept = 8.3685, linetype = "solid", colour = "#94A3B8", linewidth = 0.30) +
  geom_point(data = dt_wg_bg, aes(x = gx, y = gy, colour = col), size = 0.28, alpha = 0.28) +
  geom_point(data = dt_wg_hi, aes(x = gx, y = gy, colour = col), size = 0.62, alpha = 0.85) +
  geom_point(data = wg_leads, aes(x = gx_ld, y = gy_ld, fill = lfill),
             shape = 23, size = 1.45, colour = COL_BLK, stroke = 0.35) +
  annotate("rect", xmin = box_x0, xmax = box_x1, ymin = 0.15, ymax = 18.6,
           fill = "#FEE2E2", alpha = 0.20, colour = COL_CRIM, linetype = "solid", linewidth = 0.45) +
  annotate("text", x = box_x1 + 0.015 * wg_tot, y = 21.0, label = "LAP3-NCAPG-LCORL",
           hjust = 0, vjust = 0.5, size = 5.35 / .pt, fontface = "bold.italic", family = "Arial", colour = COL_BLK) +
  annotate("segment", x = c6_fam_x, xend = box_x0 - 0.025 * wg_tot, y = 12.1, yend = 15.8,
           colour = COL_SLATE, linewidth = 0.30) +
  annotate("text", x = box_x0 - 0.028 * wg_tot, y = 16.5, label = "FAM13A",
           hjust = 1, vjust = 0.5, size = 5.35 / .pt, fontface = "italic", family = "Arial", colour = COL_BLK) +
  annotate("segment", x = c14_pl_x, xend = c14_pl_x + 0.018 * wg_tot, y = 14.5, yend = 19.6,
           colour = COL_SLATE, linewidth = 0.30) +
  annotate("text", x = c14_pl_x + 0.020 * wg_tot, y = 20.5, label = "PLAG1",
           hjust = 0, vjust = 0.5, size = 5.35 / .pt, fontface = "italic", family = "Arial", colour = COL_BLK) +
  annotate("segment", x = c14_rb_x, xend = c14_rb_x + 0.025 * wg_tot, y = 11.2, yend = 14.5,
           colour = COL_SLATE, linewidth = 0.30) +
  annotate("text", x = c14_rb_x + 0.028 * wg_tot, y = 15.2, label = "RAB2A",
           hjust = 0, vjust = 0.5, size = 5.35 / .pt, fontface = "italic", family = "Arial", colour = COL_BLK) +
  scale_colour_identity() + scale_fill_identity() +
  scale_x_continuous(breaks = wg_ax[chr %in% c(1, 3, 6, 9, 14, 19, 24, 29)]$c_mid,
                     labels = c("1", "3", "Chromosome 6", "9", "14", "19", "24", "29"), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0, 6, 12, 18), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, wg_tot), ylim = c(0, 22.8), expand = FALSE, clip = "off") +
  labs(x = NULL, y = "\u2212log10(P)") +
  theme_f5(base_pt = 5.75) +
  theme(axis.text.x = element_text(size = 5.35, colour = COL_BLK, margin = margin(t = 0.4, unit = "mm")),
        axis.text.y = element_text(size = 5.45, colour = COL_BLK),
        axis.title.y = element_text(size = 5.65, colour = COL_BLK),
        plot.margin = margin(0.6, 1.5, 0.2, 1.0, "mm"))

gwas14 <- read_tsv_fast(file.path(DATA_REG, "gwas_14traits_unified.tsv"))
tr10_spec <- data.table(
  trait = c("spleenweight", "hind_leg_length", "knuckle", "boneweight", "hind_shin",
            "heartweight", "liverweight", "Biceps.brachii", "average_daily_gain", "headweight"),
  short = c("Spleen weight", "Hind leg length", "Knuckle", "Bone weight", "Hind shin",
            "Heart weight", "Liver weight", "Biceps brachii", "Average daily gain", "Head weight"),
  col   = c("#D62728", "#1D78B5", "#2CA02C", "#FB7E00", "#84CC16",
            "#6A3D9A", "#E8799B", "#38BDF8", "#D97706", "#475569")
)
tr10_col_map <- setNames(tr10_spec$col, tr10_spec$trait)

dt_reg <- merge(gwas14[as.numeric(pos) >= 37020000 & as.numeric(pos) <= 37520000], tr10_spec, by = "trait")
dt_reg[, `:=`(x = as.numeric(pos) / 1e6, y = pmin(18.2, -log10(pmax(as.numeric(p), 1e-300))))]
dt_reg[, short_f := factor(short, levels = tr10_spec$short)]
dt_reg_lo <- dt_reg[y < 6.5]
dt_reg_hi <- dt_reg[y >= 6.5][order(y)]
dt_reg_leads <- dt_reg[, .SD[which.max(y)], by = short_f][y >= 5.5]
dt_reg_leads[, x_ld := x + ifelse(short == "Hind shin", 0.0055, ifelse(short == "Knuckle", -0.0035, 0.0))]

p5a2 <- ggplot() +
  annotate("rect", xmin = 37.140287, xmax = 37.194956, ymin = 0, ymax = 20.6, fill = "#CBB1D5", alpha = 0.25) +
  geom_vline(xintercept = 37.1535, linetype = "solid", colour = COL_VIOLET, alpha = 0.35, linewidth = 0.32) +
  geom_vline(xintercept = 37.3277, linetype = "solid", colour = COL_GREEN, alpha = 0.35, linewidth = 0.32) +
  geom_hline(yintercept = 8.3685, linetype = "solid", colour = "#F87171", alpha = 0.65, linewidth = 0.32) +
  geom_point(data = dt_reg_lo, aes(x = x, y = y, colour = col), size = 0.36, alpha = 0.25) +
  geom_point(data = dt_reg_hi, aes(x = x, y = y, colour = col), size = 0.80, alpha = 0.90) +
  geom_point(data = dt_reg_leads, aes(x = x_ld, y = y, fill = col),
             shape = 23, size = 1.55, colour = COL_BLK, stroke = 0.36) +
  annotate("text", x = 37.142, y = 19.8, label = "LAP3", hjust = 1, vjust = 0.5,
           size = 5.40 / .pt, fontface = "bold.italic", family = "Arial", colour = COL_BLK) +
  annotate("text", x = 37.322, y = 19.8, label = "NCAPG", hjust = 1, vjust = 0.5,
           size = 5.40 / .pt, fontface = "bold.italic", family = "Arial", colour = COL_BLK) +
  scale_colour_identity() + scale_fill_identity() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0, 6, 12, 18), expand = c(0, 0)) +
  coord_cartesian(xlim = c(37.02, 37.52), ylim = c(0, 21.2), expand = FALSE, clip = "off") +
  labs(x = NULL, y = "\u2212log10(P)") +
  theme_f5(base_pt = 5.75) +
  theme(axis.line.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 5.45, colour = COL_BLK),
        axis.title.y = element_text(size = 5.65, colour = COL_BLK),
        plot.margin = margin(0.2, 1.5, 0.2, 1.0, "mm"))

genes6 <- data.table(
  nm = c("LAP3", "MED28", "FAM184B", "DCAF16", "NCAPG", "LCORL"),
  gs = c(37140752, 37169216, 37181075, 37315442, 37277323, 37380296),
  ge = c(37166191, 37175026, 37301540, 37320955, 37378124, 37557106),
  st = c("+", "+", "-", "-", "+", "-"),
  ym = c(3.20, 0.42, 1.85, 3.20, 1.05, 1.85),
  gc = c(COL_VIOLET, "#64748B", "#64748B", "#64748B", COL_GREEN, "#475569"),
  hj = c(1.0, 0.0, 0.5, 0.0, 0.0, 0.5)
)
genes6[, `:=`(
  s0 = pmax(gs, 37020000) / 1e6,
  e0 = pmin(ge, 37520000) / 1e6,
  lbl = ifelse(st == "+", paste0(nm, "\u2192"), paste0("\u2190", nm)),
  lx  = c(37.136, 37.182, 37.242, 37.334, 37.384, 37.450),
  ly  = c(3.20,   0.42,   2.18,   3.20,   1.05,   2.18),
  vj  = c(0.5,    0.5,    0.0,    0.5,    0.5,    0.0),
  lw  = ifelse(nm %in% c("LAP3", "NCAPG"), 1.55, 0.85),
  ff  = ifelse(nm %in% c("LAP3", "NCAPG"), "bold.italic", "italic")
)]

p5a3 <- ggplot(genes6) +
  annotate("segment", x = 37.1535, xend = 37.1535, y = -0.15, yend = 3.85, linetype = "solid", colour = COL_VIOLET, alpha = 0.35, linewidth = 0.30) +
  annotate("segment", x = 37.3277, xend = 37.3277, y = -0.15, yend = 3.85, linetype = "solid", colour = COL_GREEN, alpha = 0.35, linewidth = 0.30) +
  geom_segment(aes(x = s0, xend = e0, y = ym, yend = ym, colour = gc, linewidth = lw), lineend = "butt") +
  geom_text(aes(x = lx, y = ly, label = lbl, hjust = hj, vjust = vj, fontface = ff),
            colour = COL_BLK, size = 5.30 / .pt, family = "Arial") +
  scale_colour_identity() + scale_linewidth_identity() +
  scale_x_continuous(breaks = c(37.05, 37.20, 37.35, 37.50),
                     labels = c("37.05", "37.20", "37.35", "37.50 Mb"), expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(37.02, 37.52), ylim = c(-0.42, 3.90), expand = FALSE, clip = "off") +
  labs(x = "Chromosome 6 position (Mb, ARS-UCD1.2)", y = NULL) +
  theme_f5(base_pt = 5.75) +
  theme(panel.background = element_blank(), axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(),
        axis.text.x = element_text(size = 5.40, colour = COL_BLK),
        axis.title.x = element_text(size = 5.60, colour = COL_BLK),
        plot.margin = margin(0.2, 1.5, 0.3, 1.0, "mm"))

draw_5a_legend <- function() {
  xs1 <- c(0.010, 0.200, 0.430, 0.630, 0.820)
  xs2 <- c(0.010, 0.190, 0.370, 0.565, 0.815)
  ys  <- c(0.74, 0.28)
  for (i in seq_len(nrow(tr10_spec))) {
    ri <- if (i <= 5) 1L else 2L
    ci <- if (i <= 5) i else i - 5L
    xx <- if (ri == 1L) xs1[ci] else xs2[ci]
    yy <- ys[ri]
    grid.polygon(x = xx + c(0, 0.011, 0.022, 0.011) * 0.72,
                 y = yy + c(0, 0.17, 0, -0.17),
                 gp = gpar(fill = tr10_spec$col[i], col = COL_BLK, lwd = 0.42))
    grid.text(tr10_spec$short[i], x = xx + 0.022, y = yy, just = c("left", "center"),
              gp = gpar(fontfamily = "Arial", fontsize = 5.30, col = COL_BLK))
  }
}

save_panel_pdf("Fig5a", 85.6, 67.2, function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))
  g1 <- ggplotGrob(p5a1); g2 <- ggplotGrob(p5a2); g3 <- ggplotGrob(p5a3)
  max_lw <- grid::unit.pmax(g1$widths[1:5], g2$widths[1:5], g3$widths[1:5])
  g1$widths[1:5] <- max_lw; g2$widths[1:5] <- max_lw; g3$widths[1:5] <- max_lw
  z_grob <- gTree(children = gList(
    polygonGrob(x = c(box_u0, box_u1, 1, 0), y = c(1, 1, 0, 0),
                gp = gpar(fill = "#64748B", alpha = 0.11, col = NA)),
    linesGrob(x = c(box_u0, 0), y = c(1, 0), gp = gpar(col = COL_CRIM, lty = 1, lwd = 0.40, alpha = 0.58)),
    linesGrob(x = c(box_u1, 1), y = c(1, 0), gp = gpar(col = COL_CRIM, lty = 1, lwd = 0.40, alpha = 0.58))
  ))
  gz <- gtable(widths = g2$widths, heights = unit(1, "null"))
  p_col <- g2$layout[g2$layout$name == "panel", ]
  gz <- gtable_add_grob(gz, z_grob, t = 1, l = p_col$l, r = p_col$r, clip = "off")
  pushViewport(viewport(x = 0.0, y = 0.676, width = 1.0, height = 0.324, just = c("left", "bottom")))
  grid.draw(g1); popViewport()
  pushViewport(viewport(x = 0.0, y = 0.640, width = 1.0, height = 0.036, just = c("left", "bottom")))
  grid.draw(gz); popViewport()
  pushViewport(viewport(x = 0.0, y = 0.268, width = 1.0, height = 0.372, just = c("left", "bottom")))
  grid.draw(g2); popViewport()
  pushViewport(viewport(x = 0.0, y = 0.066, width = 1.0, height = 0.202, just = c("left", "bottom")))
  grid.draw(g3); popViewport()
  pushViewport(viewport(x = 0.0, y = 0.000, width = 1.0, height = 0.066, just = c("left", "bottom")))
  draw_5a_legend(); popViewport()
})
