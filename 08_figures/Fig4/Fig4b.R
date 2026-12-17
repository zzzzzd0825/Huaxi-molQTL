#!/usr/bin/env Rscript
# Figure 4b: SMDT1 SuSiE 95% credible set and discordant haplotype analysis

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

rfm_rows  <- read_tsv_fast(file.path(SM_WASP, "region_sqtl_finemap.tsv"))
wge_rows  <- read_tsv_fast(file.path(SM_WASP, "window_genes_exons.tsv"))
lead_sqtl_x <- 113.043067
disc_json <- jsonlite::fromJSON(file.path(SM_WASP, "ALLELIC_DISCORDANCE_TEST.json"), simplifyVector = FALSE)
cand_pos  <- c(113043067L, 113037479L, 113075723L, 113049104L, 113074946L, 113080802L, 113043819L)
disc_sum  <- rbindlist(lapply(disc_json$muscle$candidates, function(r) {
  data.table(
    pos       = as.integer(r$pos),
    n_disc    = as.integer(r$n_discordant_with_lead),
    p_wilc    = if (is.null(r$wilcoxon_discordant_P)) NA_real_ else as.numeric(r$wilcoxon_discordant_P),
    neg_dll   = -as.numeric(r$delta_loglik_vs_best),
    mean_disc = if (is.null(r$mean_y_discordant)) NA_real_ else as.numeric(r$mean_y_discordant)
  )
}))[pos %in% cand_pos]
disc_sum <- merge(
  data.table(pos = cand_pos, xidx = seq_along(cand_pos), yidx = rev(seq_along(cand_pos))),
  disc_sum, by = "pos", sort = FALSE
)
disc_sum <- merge(
  disc_sum,
  rfm_rows[tissue == "muscle" & bp %in% cand_pos, .(pos = as.integer(bp), pip = as.numeric(pip), cg_p = suppressWarnings(as.numeric(cg_p)))],
  by = "pos", sort = FALSE
)
setorder(disc_sum, xidx)

fm_lo <- 113.020; fm_hi <- 113.062
s10b_cs <- load_xlsx_subtable("Table S10", "Table S10b")
s10b_alt <- s10b_cs[grepl("113041132_113042975", Splice_junction)]
pip_4125 <- as.numeric(s10b_alt[grepl("113043067", Variant_ID)]$SuSiE_signal_posterior[1])
pip_3819 <- as.numeric(s10b_alt[grepl("113037479", Variant_ID)]$SuSiE_signal_posterior[1])
dt_pip <- copy(rfm_rows[tissue == "muscle" & is.finite(suppressWarnings(as.numeric(pip))) &
                          as.numeric(bp) >= fm_lo * 1e6 & as.numeric(bp) <= fm_hi * 1e6])
dt_pip[, `:=`(x = as.numeric(bp) / 1e6, pv = 0.0, rv = suppressWarnings(as.numeric(r2_lead)))]
dt_pip[bp == 113043067, pv := pip_4125]
dt_pip[bp == 113037479, pv := pip_3819]
dt_pip[is.na(rv), rv := 0]
dt_pip[, col := ld_r2_col(rv)]
setorder(dt_pip, rv, pv)

pip_g <- copy(prep_smdt1_genes(wge_rows, 113.012, 113.100)[x1 >= fm_lo & x0 <= fm_hi])
pip_g[, `:=`(gx0 = pmax(x0, fm_lo), gx1 = pmin(x1, fm_hi), yg = -0.14)]
pip_ex <- merge(
  wge_rows[feature == "exon" & as.numeric(end) / 1e6 >= fm_lo & as.numeric(start) / 1e6 <= fm_hi,
           .(gene_id, ex0 = pmax(as.numeric(start) / 1e6, fm_lo), ex1 = pmin(as.numeric(end) / 1e6, fm_hi))],
  pip_g[, .(gene_id, yg, is_focal)], by = "gene_id"
)
pip_ex[ex1 - ex0 < 0.0005, `:=`(ex0 = 0.5 * (ex0 + ex1) - 0.00025, ex1 = 0.5 * (ex0 + ex1) + 0.00025)]

pip_g_lbl <- copy(pip_g[gene %in% c("NAGA", "PHETA2", "SMDT1", "NDUFA6")])
pip_g_lbl[, lx := c(113.0287, 113.0381, 113.0432, 113.0522)[match(gene, c("NAGA", "PHETA2", "SMDT1", "NDUFA6"))]]

pb_pip_compact <- ggplot() +
  annotate("rect", xmin = 113.040978, xmax = 113.044677, ymin = -0.02, ymax = 0.99, fill = "#CBB1D5", alpha = 0.28) +
  annotate("segment", x = lead_sqtl_x, xend = lead_sqtl_x, y = -0.02, yend = 0.99,
           colour = "#6A3D9A", linewidth = 0.32, alpha = 0.72) +
  annotate("segment", x = fm_lo - 0.002, xend = fm_hi + 0.001, y = 0, yend = 0, colour = "#CBD5E1", linewidth = 0.28) +
  geom_segment(data = dt_pip, aes(x = x, xend = x, y = 0, yend = pv, colour = col), linewidth = 0.45, show.legend = FALSE) +
  geom_point(data = dt_pip[bp != 113043067], aes(x = x, y = pv, fill = col),
             shape = 21, size = 1.35, colour = "#000000", stroke = 0.22) +
  geom_point(data = dt_pip[bp == 113043067], aes(x = x, y = pv),
             shape = 23, size = 2.15, fill = "#6A3D9A", colour = "white", stroke = 0.50) +
  annotate("text", x = 113.0175, y = 0.985, hjust = 0, vjust = 1,
           label = "SuSiE 95%\ncredible set",
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 1.02) +
  annotate("segment", x = 113.0365, xend = 113.0374, y = 0.44, yend = pip_3819 + 0.018, colour = "#475569", linewidth = 0.26) +
  annotate("text", x = 113.0385, y = 0.52, hjust = 1, vjust = 0.5,
           label = sprintf("rs381931283\n%.2f", pip_3819),
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 0.95) +
  annotate("segment", x = 113.0466, xend = 113.0436, y = 0.78, yend = pip_4125 - 0.005, colour = "#475569", linewidth = 0.26) +
  annotate("text", x = 113.0470, y = 0.78, hjust = 0, vjust = 0.5,
           label = sprintf("rs41257417\n%.2f", pip_4125),
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 0.95) +
  geom_segment(data = pip_g, aes(x = gx0, xend = gx1, y = yg, yend = yg,
                                 colour = ifelse(is_focal, "#E31A1C", "#64748B"),
                                 linewidth = ifelse(is_focal, 0.60, 0.32))) +
  geom_rect(data = pip_ex, aes(xmin = ex0, xmax = ex1, ymin = yg - 0.030, ymax = yg + 0.030,
                               fill = ifelse(is_focal, "#E31A1C", "#64748B")), colour = NA) +
  geom_text(data = pip_g_lbl, aes(x = lx, y = -0.275, label = gene,
                                  fontface = ifelse(is_focal, "bold.italic", "italic")),
            colour = "#000000", vjust = 0.5, hjust = 0.5, size = 5.35 / .pt, family = "Arial") +
  scale_fill_identity() + scale_colour_identity() + scale_linewidth_identity() +
  scale_x_continuous(breaks = c(113.02, 113.04, 113.06), labels = c("113.02", "113.04", "113.06"),
                     limits = c(fm_lo - 0.003, fm_hi + 0.001), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0, 0.4, 0.8), limits = c(-0.36, 1.02), expand = c(0, 0)) +
  labs(x = "Chromosome 5 (Mb)", y = "SuSiE PIP") +
  theme_f4(5.9) +
  theme(axis.title.x = element_text(size = 5.65, colour = "#000000", margin = margin(t = 0.3, unit = "mm")),
        axis.title.y = element_text(size = 5.75, colour = "#000000"),
        axis.text.x  = element_text(size = 5.40, colour = "#000000"),
        axis.text.y  = element_text(size = 5.40, colour = "#000000"),
        plot.margin  = margin(0.6, 0.6, 0.3, 0.5, "mm"))

disc_bar_dt <- copy(disc_sum)
disc_bar_dt[, `:=`(
  ylbl    = c("rs41257417", "rs381931283", "chr5:113,075,723", "chr5:113,049,104", "chr5:113,074,946", "chr5:113,080,802", "chr5:113,043,819"),
  bar_col = c("#8D5FA3", "#8D5FA3", "#CC625F", "#FCC3B4", "#FCC3B4", "#FCC3B4", "#CC625F"),
  txt     = c("0/201 (95% CS)",
              "0/201 (CattleGTEx P = 1.8e-17)",
              "n = 7, P = 0.016",
              "n = 11, P = 0.002",
              "n = 10, P = 0.002",
              "n = 12, P = 0.027",
              "n = 33, P = 2.3e-6"),
  txt_ff  = c("bold", "bold", "bold", "plain", "plain", "plain", "bold"),
  tx      = c(4.8, 4.8, neg_dll[3:7] + 1.8)
)]

pb_disc_bar <- ggplot() +
  annotate("rect", xmin = -1.5, xmax = 67, ymin = 5.5, ymax = 7.45, fill = "#D4C1DC", alpha = 0.28) +
  annotate("segment", x = -1.5, xend = 67, y = 5.5, yend = 5.5, colour = "#CBD5E1", linewidth = 0.32) +
  annotate("segment", x = 0, xend = 0, y = 0.45, yend = 7.45, colour = "#CBD5E1", linewidth = 0.30) +
  geom_rect(data = disc_bar_dt[neg_dll > 0],
            aes(xmin = 0, xmax = neg_dll, ymin = yidx - 0.29, ymax = yidx + 0.29, fill = bar_col),
            colour = NA) +
  geom_point(data = disc_bar_dt[yidx == 7], aes(x = 0, y = yidx),
             shape = 23, size = 2.05, fill = "#8D5FA3", colour = "white", stroke = 0.45) +
  geom_point(data = disc_bar_dt[yidx == 6], aes(x = 0, y = yidx),
             shape = 21, size = 1.65, fill = "#8D5FA3", colour = "#000000", stroke = 0.25) +
  geom_text(data = disc_bar_dt, aes(x = tx, y = yidx, label = txt, fontface = txt_ff),
            colour = "#000000", hjust = 0, vjust = 0.5, size = 5.35 / .pt, family = "Arial") +
  scale_fill_identity() +
  scale_y_continuous(breaks = disc_bar_dt$yidx, labels = disc_bar_dt$ylbl, expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0, 15, 30), expand = c(0, 0)) +
  coord_cartesian(xlim = c(-1.5, 68), ylim = c(0.45, 7.60), clip = "off") +
  labs(x = "Log-likelihood difference", y = NULL) +
  theme_f4(5.9) +
  theme(axis.text.y  = element_text(size = 5.35, face = "bold", colour = "#000000"),
        axis.text.x  = element_text(size = 5.35, colour = "#000000"),
        axis.title.x = element_text(size = 5.55, colour = "#000000", margin = margin(t = 0.3, unit = "mm")),
        plot.margin  = margin(0.6, 1.0, 0.3, 0.3, "mm"))

save_panel_pdf("Fig4b", 84.5, 76.8, function() {
  print(pb_pip_compact / pb_disc_bar + plot_layout(heights = c(0.50, 0.50)), newpage = FALSE)
})
