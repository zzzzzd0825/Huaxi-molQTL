#!/usr/bin/env Rscript
# Figure 5b: 840-kb LAP3 QTL spire and LD structure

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

ols_m <- read_tsv_fast(file.path(DATA_REG, "ols_sumstats_muscle.tsv.gz"))[grepl("^muscle_LAP3_", trait_id) & !grepl("Intron_iQTL|UnsplConstit8_iQTL", trait_id)]
ols_m[, pos := as.numeric(sub(".*:", "", snp_id))]
ols_m <- ols_m[pos >= 36740000 & pos <= 37580000]
ols_m[, mlp := pmin(17.2, -log10(pmax(as.numeric(pval), 1e-300)))]
ols_m[, cat := ifelse(grepl("isoQTL", trait_id), "isoQTL (LAP3-201)",
               ifelse(grepl("Orig_eQTL|Constit10_eQTL", trait_id), "eQTL",
               ifelse(grepl("stQTL", trait_id), "stQTL",
               ifelse(grepl("sQTL|317skip", trait_id), "sQTL (E7-E11 skip)",
               ifelse(grepl("exonQTL", trait_id), "exonQTL", "apaQTL")))))]
cat_pal_b <- c("isoQTL (LAP3-201)" = "#D2AD50", "eQTL" = "#CC625F", "stQTL" = "#5F9856",
               "sQTL (E7-E11 skip)" = "#748EBB", "exonQTL" = "#F9B063", "apaQTL" = "#8D5FA3")
ols_m[, col := cat_pal_b[cat]]
ols_m_hi <- ols_m[mlp >= 4.0]
ols_m_bg <- ols_m[mlp < 4.0]
ols_m_bg[, bkey := paste(cat, floor(pos / 5000), floor(mlp / 0.35), sep = "_")]
ols_m_bg <- ols_m_bg[!duplicated(bkey)]

lead8 <- data.table(
  idx = 1:8,
  var = c("chr6:36830103", "chr6:37034096", "chr6:37035661", "chr6:37151618",
          "chr6:37159778", "chr6:37159844", "chr6:37166897", "chr6:37183090"),
  pos = c(36830103, 37034096, 37035661, 37151618, 37159778, 37159844, 37166897, 37183090),
  tid = c("muscle_LAP3_exonQTL_E10_skipped", "muscle_LAP3_exonQTL_E2_constit", "muscle_LAP3_exonQTL_E13_constit",
          "muscle_LAP3_isoQTL", "muscle_LAP3_isoQTL", "muscle_LAP3_exonQTL_E6_constit",
          "muscle_LAP3_sQTL_37151070_37163239", "muscle_LAP3_Constit10_All12_stQTL_ge10"),
  sh  = c("Exon 10", "Exon 2", "Exon 13", "eQTL", "Lead", "Exon 6", "sQTL", "stQTL"),
  lbl_sp = c("1 Exon 10", "2 Exon 2", "3 Exon 13", "4 eQTL/isoQTL",
             "5 Credible set lead", "6 Exon 6", "7 sQTL", "8 stQTL"),
  cat = c("exonQTL", "exonQTL", "exonQTL", "isoQTL (LAP3-201)", "isoQTL (LAP3-201)", "exonQTL", "sQTL (E7-E11 skip)", "stQTL"),
  incos = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE),
  tx = c(36.752, 36.752, 36.752, 36.752, 37.338, 37.338, 37.338, 37.338),
  hj = c(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
  ty = c(13.0, 19.6, 16.3, 22.8, 22.8, 20.1, 17.2, 14.2)
)
ld8_pts <- merge(lead8, ols_m[, .(pos, trait_id, mlp)], by.x = c("pos", "tid"), by.y = c("pos", "trait_id"), all.x = TRUE, sort = FALSE)
ld8_pts[is.na(mlp), mlp := 12.0]
ld8_pts[, col := cat_pal_b[cat]]
ld8_pts[, shp := ifelse(pos == 37159778, 23L, 21L)]
ld8_pts[, px := pos / 1e6]

ldr_rows <- list()
add_ldr <- function(i, xs, ys) {
  ldr_rows[[length(ldr_rows) + 1L]] <<- data.table(id = i, x = xs, y = ys, seq = seq_along(xs))
}
p_y <- setNames(ld8_pts$mlp, ld8_pts$idx); p_x <- setNames(ld8_pts$px, ld8_pts$idx)
add_ldr(4, c(p_x[["4"]], 37.040, 36.915), c(p_y[["4"]], 22.8, 22.8))
add_ldr(2, c(p_x[["2"]], 36.955, 36.858), c(p_y[["2"]], 19.6, 19.6))
add_ldr(3, c(p_x[["3"]], 36.960, 36.868), c(p_y[["3"]], 16.3, 16.3))
add_ldr(1, c(p_x[["1"]], 36.868, 36.858), c(p_y[["1"]], 13.0, 13.0))
add_ldr(5, c(p_x[["5"]], 37.215, 37.330), c(p_y[["5"]], 22.8, 22.8))
add_ldr(6, c(p_x[["6"]], 37.170, 37.220, 37.330), c(p_y[["6"]], 14.8, 20.1, 20.1))
add_ldr(7, c(p_x[["7"]], 37.176, 37.225, 37.330), c(p_y[["7"]], 13.9, 17.2, 17.2))
add_ldr(8, c(p_x[["8"]], 37.220, 37.330), c(p_y[["8"]], 14.2, 14.2))
dt_ldr <- rbindlist(ldr_rows)
dt_ldr <- merge(dt_ldr, ld8_pts[, .(id = idx, lcol = col)], by = "id", sort = FALSE)
setorder(dt_ldr, id, seq)

p5b_sp <- ggplot() +
  annotate("rect", xmin = 37.140287, xmax = 37.194956, ymin = 0, ymax = 23.0, fill = "#CBB1D5", alpha = 0.25) +
  geom_vline(xintercept = 37.159778, linetype = "solid", colour = COL_VIOLET, alpha = 0.38, linewidth = 0.34) +
  geom_hline(yintercept = 5.0, linetype = "solid", colour = "#CBD5E1", linewidth = 0.32) +
  geom_point(data = ols_m_bg, aes(x = pos / 1e6, y = mlp, colour = col), size = 0.34, alpha = 0.32) +
  geom_point(data = ols_m_hi, aes(x = pos / 1e6, y = mlp, colour = col), size = 0.70, alpha = 0.86) +
  geom_path(data = dt_ldr, aes(x = x, y = y, group = id, colour = lcol), linewidth = 0.45, alpha = 0.88) +
  geom_point(data = ld8_pts, aes(x = px, y = mlp, fill = col, shape = shp),
             size = 1.68, colour = COL_BLK, stroke = 0.38) +
  geom_text(data = ld8_pts, aes(x = tx, y = ty, label = lbl_sp, hjust = hj),
            colour = COL_BLK, vjust = 0.5, size = 5.30 / .pt, fontface = "bold", family = "Arial") +
  scale_colour_identity() + scale_fill_identity() + scale_shape_identity() +
  scale_x_continuous(breaks = c(36.8, 37.0, 37.2, 37.4),
                     labels = c("36.80", "37.00", "37.20", "37.40 Mb"), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0, 5, 10, 15, 20), expand = c(0, 0)) +
  coord_cartesian(xlim = c(36.74, 37.58), ylim = c(0, 25.0), expand = FALSE, clip = "off") +
  labs(x = NULL, y = "\u2212log10(P)") +
  theme_f5(base_pt = 5.75) +
  theme(axis.text.x = element_text(size = 5.35, colour = COL_BLK, margin = margin(t = 0.3, unit = "mm")),
        axis.text.y = element_text(size = 5.45, colour = COL_BLK),
        axis.title.y = element_text(size = 5.65, colour = COL_BLK),
        plot.margin = margin(0.2, 1.5, 0.2, 1.0, "mm"))

draw_5b_legend <- function() {
  pos_df <- data.table(
    nm = c("isoQTL (LAP3-201)", "eQTL", "stQTL", "sQTL (E7-E11 skip)", "exonQTL", "apaQTL"),
    x  = c(0.02, 0.44, 0.70, 0.02, 0.44, 0.70),
    y  = c(0.74, 0.74, 0.74, 0.24, 0.24, 0.24)
  )
  for (i in seq_len(nrow(pos_df))) {
    nm <- pos_df$nm[i]
    grid.circle(x = unit(pos_df$x[i] + 0.012, "npc"), y = unit(pos_df$y[i], "npc"), r = unit(0.75, "mm"),
                gp = gpar(fill = cat_pal_b[[nm]], col = COL_BLK, lwd = 0.38))
    grid.text(nm, x = pos_df$x[i] + 0.030, y = pos_df$y[i], just = c("left", "center"),
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = COL_BLK))
  }
}

ex_lap3 <- read_tsv_fast(file.path(SD_DIR, "lap3_exon_domain_map.tsv"))
c_ls <- intersect(c("start", "exon_start", "bp_start", "start_bp"), names(ex_lap3))[1]
c_le <- intersect(c("end", "exon_end", "bp_end", "end_bp"), names(ex_lap3))[1]
c_sk <- intersect(c("in_skipped_cassette", "skipped", "is_skipped"), names(ex_lap3))[1]
ex_lap3[, `:=`(es = as.numeric(get(c_ls)), ee = as.numeric(get(c_le)),
               issk = if (!is.na(c_sk)) as.integer(get(c_sk)) == 1L else FALSE)]
l_bp0 <- min(ex_lap3$es); l_bp1 <- max(ex_lap3$ee)
ex_lap3[, `:=`(
  u0 = 2.25 + 4.10 * (es - l_bp0) / (l_bp1 - l_bp0),
  u1 = 2.25 + 4.10 * (ee - l_bp0) / (l_bp1 - l_bp0)
)]
ex_lap3[, `:=`(u0v = 0.5 * (u0 + u1) - pmax(0.055, 0.5 * (u1 - u0)),
               u1v = 0.5 * (u0 + u1) + pmax(0.055, 0.5 * (u1 - u0)))]

ld_raw <- read_tsv_fast(file.path(SKIP_DIR, "LAP3_lead_LD.tsv"))[tissue == "muscle"]
ld_lookup <- function(v1, v2) {
  h <- ld_raw[(variant1 == v1 & variant2 == v2) | (variant1 == v2 & variant2 == v1)]
  if (nrow(h)) as.numeric(h$r2[1]) else 0.0
}
u_map <- function(pos_mb) 8.0 * (pos_mb - 36.74) / (37.58 - 36.74)
poly_list <- list(); txt_list <- list(); link_list <- list()
for (i in 1:8) {
  pm <- lead8$pos[i] / 1e6
  link_list[[i]] <- data.table(idx = i, u0 = u_map(pm), u1 = i - 0.5,
                               sh = paste0(i, ":", lead8$sh[i]), incos = lead8$incos[i])
  for (j in i:8) {
    if (i == j) next
    r2v <- ld_lookup(lead8$var[i], lead8$var[j])
    uc <- (i + j - 1) / 2.0; vc <- -(j - i) / 2.0
    poly_list[[length(poly_list) + 1L]] <- data.table(
      id = paste(i, j, sep = "_"),
      u = c((i + j - 2) / 2, (i + j - 1) / 2, (i + j) / 2, (i + j - 1) / 2),
      v = c(-(j - i) / 2, -(j - i - 1) / 2, -(j - i) / 2, -(j - i + 1) / 2),
      r2 = r2v
    )
    txt_list[[length(txt_list) + 1L]] <- data.table(
      u = uc, v = vc, lbl = sprintf("%.2f", r2v), r2 = r2v,
      inc_b = lead8$incos[i] && lead8$incos[j]
    )
  }
}
dt_tri <- rbindlist(poly_list)
dt_tri_lbl <- rbindlist(txt_list)
dt_links <- rbindlist(link_list)
cos_u0 <- u_map(37.140287); cos_u1 <- u_map(37.194956)
lap_u0 <- u_map(l_bp0 / 1e6); lap_u1 <- u_map(l_bp1 / 1e6)

ld_pal_grad <- c("#FFFDF8", "#FCECCA", "#F9B063", "#F07874", "#CC625F")
pal_ld_101 <- colorRampPalette(ld_pal_grad)(101)
dt_tri[, fill_hex := pal_ld_101[pmin(101L, pmax(1L, as.integer(round(1 + 100 * r2))))]]
dt_tri_lbl[, tcol := ifelse(r2 >= 0.78, "#FFFFFF", COL_BLK)]
dt_tri_lbl[, tface := ifelse(inc_b, "bold", "plain")]
dt_links[, lcol := ifelse(incos, COL_VIOLET, COL_SLATE)]

cb_df <- data.table(
  xmin = seq(5.85, 7.65, length.out = 26)[1:25],
  xmax = seq(5.85, 7.65, length.out = 26)[2:26],
  fill_hex = colorRampPalette(ld_pal_grad)(25)
)

g_ex_lbl <- textGrob(" (13 exons)", x = unit(0.96, "npc"), y = unit(0.5, "npc"), just = c(1, 0.5),
                     gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = COL_BLK))
g_lap3_hdr <- gTree(children = gList(
  textGrob("LAP3", x = unit(0.96, "npc") - grobWidth(g_ex_lbl), y = unit(0.5, "npc"), just = c(1, 0.5),
           gp = gpar(fontfamily = "Arial", fontface = "bold.italic", fontsize = 5.30, col = COL_BLK)),
  g_ex_lbl
))

p5b_ld <- ggplot() +
  annotate("polygon", x = c(2.25, 6.35, lap_u1, lap_u0), y = c(3.16, 3.16, 2.72, 2.72),
           fill = "#CBB1D5", alpha = 0.28, colour = NA) +
  annotate("segment", x = 2.25, xend = 6.35, y = 3.32, yend = 3.32, colour = COL_BLK, linewidth = 0.45) +
  geom_rect(data = ex_lap3, aes(xmin = u0v, xmax = u1v, ymin = 3.19, ymax = 3.45,
                                fill = ifelse(issk, "#FAD4D4", COL_BLUE),
                                colour = ifelse(issk, COL_CRIM, COL_BLK)),
            linewidth = 0.30) +
  annotation_custom(grob = g_lap3_hdr, xmin = -0.35, xmax = 2.08, ymin = 3.11, ymax = 3.53) +
  annotate("text", x = 6.46, y = 3.32, label = "E7-E11 (\u0394exons 8-10)", hjust = 0, vjust = 0.5,
           size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = COL_BLK) +
  annotate("rect", xmin = 0, xmax = 8, ymin = 2.46, ymax = 2.72, fill = "#E2E8F0", colour = "#64748B", linewidth = 0.25) +
  annotate("rect", xmin = cos_u0, xmax = cos_u1, ymin = 2.46, ymax = 2.72, fill = "#CBB1D5", colour = COL_VIOLET, linewidth = 0.35) +
  geom_segment(data = dt_links, aes(x = u0, xend = u0, y = 2.46, yend = 2.72), colour = COL_CRIM, linewidth = 0.55) +
  geom_segment(data = dt_links, aes(x = u0, xend = u1, y = 2.45, yend = 2.12, colour = lcol), linewidth = 0.42) +
  geom_segment(data = dt_links, aes(x = u1, xend = u1, y = 2.12, yend = 1.85, colour = lcol), linewidth = 0.40) +
  geom_text(data = dt_links, aes(x = u1, y = 0.22, label = sh), colour = COL_BLK,
            angle = 45, hjust = 0, vjust = 0, size = 5.25 / .pt, fontface = "bold", family = "Arial") +
  geom_segment(data = dt_links, aes(x = u1, xend = u1, y = 0.00, yend = 0.14, colour = lcol), linewidth = 0.40) +
  geom_polygon(data = dt_tri, aes(x = u, y = v, group = id, fill = fill_hex), colour = "#FFFFFF", linewidth = 0.35) +
  geom_text(data = dt_tri_lbl, aes(x = u, y = v, label = lbl, fontface = tface, colour = tcol),
            size = 5.20 / .pt, family = "Arial") +
  geom_rect(data = cb_df, aes(xmin = xmin, xmax = xmax, ymin = -3.72, ymax = -3.40, fill = fill_hex), colour = NA) +
  annotate("rect", xmin = 5.85, xmax = 7.65, ymin = -3.72, ymax = -3.40, fill = NA, colour = COL_BLK, linewidth = 0.30) +
  annotate("text", x = 6.75, y = -3.22, label = "Pairwise LD (r\u00b2)", vjust = 0,
           size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = COL_BLK) +
  annotate("text", x = 5.75, y = -3.56, label = "0", hjust = 1, size = 5.30 / .pt, family = "Arial", colour = COL_BLK) +
  annotate("text", x = 7.75, y = -3.56, label = "1", hjust = 0, size = 5.30 / .pt, family = "Arial", colour = COL_BLK) +
  annotate("path", x = c(0, 4, 8, 0), y = c(0, -4, 0, 0), colour = COL_SLATE, linewidth = 0.36) +
  annotate("path", x = c(3, 5.5, 8, 3), y = c(0, -2.5, 0, 0), colour = COL_VIOLET, linewidth = 0.55) +
  annotate("text", x = -0.05, y = -2.45, label = "Core block\nr\u00b2 = 0.84-0.98",
           hjust = 0, vjust = 1, lineheight = 0.92, size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = COL_BLK) +
  scale_fill_identity() + scale_colour_identity() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_fixed(ratio = 0.80, xlim = c(-0.25, 8.65), ylim = c(-4.08, 3.64), expand = FALSE, clip = "off") +
  theme_void(base_family = "Arial") +
  theme(plot.margin = margin(0.2, 0.8, 0.2, 0.8, "mm"))

save_panel_pdf("Fig5b", 88.9, 68.7, function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))
  pushViewport(viewport(x = 0.0, y = 0.914, width = 1.0, height = 0.086, just = c("left", "bottom")))
  draw_5b_legend(); popViewport()
  pushViewport(viewport(x = 0.0, y = 0.511, width = 1.0, height = 0.403, just = c("left", "bottom")))
  print(p5b_sp, newpage = FALSE); popViewport()
  pushViewport(viewport(x = 0.0, y = 0.000, width = 1.0, height = 0.511, just = c("left", "bottom")))
  print(p5b_ld, newpage = FALSE); popViewport()
})
