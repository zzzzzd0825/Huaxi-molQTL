#!/usr/bin/env Rscript
# Shared data loaders, theme, and helpers for Main Figure 1 subpanel scripts (Fig1a-Fig1i)

resolve_common_dir <- function() {
  if (exists("COMMON_DIR", inherits = TRUE) && dir.exists(get("COMMON_DIR", inherits = TRUE))) {
    return(get("COMMON_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    for (cand in c(file.path(script_dir, "..", "common"), script_dir)) {
      if (file.exists(file.path(cand, "style_common.R"))) {
        return(normalizePath(cand, winslash = "/", mustWork = FALSE))
      }
    }
  }
  for (cand in c(
    "08_figures/common",
    "../common",
    "common",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "common")
  )) {
    if (file.exists(file.path(cand, "style_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/common directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
COMMON_DIR <- resolve_common_dir()
source(file.path(COMMON_DIR, "style_common.R"))
source(file.path(COMMON_DIR, "palette_swatch.R"))

suppressPackageStartupMessages({
  library(grid)
  library(patchwork)
  library(scales)
  library(data.table)
})

GENE_COUNTS_PATH <- file.path(OUT_ROOT, "figure_data/gene_signals", "gene_counts.tsv")
qlev_full <- QLEV

SD1_DIR <- file.path(OUT_ROOT, "figure_data/fig1_architecture", "source_data")
FG_DIR  <- file.path(OUT_ROOT, "figure_data/fig1_genemodel", "data")
CHR_DIR <- file.path(OUT_ROOT, "figure_data/fig1_chromatin")
ABC_DIR <- file.path(OUT_ROOT, "figure_data/fig1_abc", "tables")
TBL_S1A <- file.path(OUT_ROOT, "figure_data/fig1_enrichment", "tables", "Supplementary_Table_S1a.tsv")

cls_map <- c(
  "Expression"        = "eQTL",
  "Exon abundance"    = "exonQTL",
  "Isoform abundance" = "isoQTL",
  "Splicing"          = "sQTL",
  "RNA stability"     = "stQTL",
  "APA"               = "apaQTL",
  "RNA editing"       = "edQTL"
)

dt_s1a <- read_tsv_fast(TBL_S1A)
setnames(dt_s1a, 1L, "Tissue_raw")
dt_s1a[, tis := tolower(trimws(Tissue_raw))]
dt_s1a[, qtl := cls_map[trimws(Class)]]
dt_s1a[, pct_multi := {
  m <- regmatches(`Multiple signals`, regexec("^([0-9]+)/([0-9]+)", `Multiple signals`))
  vapply(m, function(x) if (length(x) >= 3L) 100.0 * as.numeric(x[2]) / as.numeric(x[3]) else NA_real_, numeric(1))
}]
dt_1a <- dcast(dt_s1a[qtl %in% QLEV], qtl ~ tis, value.var = "pct_multi")
dt_1a[, qtl_f := factor(qtl, levels = QLEV, labels = QDISP[QLEV])]

dt_1b <- read_tsv_fast(file.path(SD1_DIR, "base_Fig1_d_1.tsv"))[qtl %in% QLEV & is.finite(n_variants) & n_variants > 0]
dt_1b[, qtl_f := factor(qtl, levels = QLEV, labels = QDISP[QLEV])]
dt_1b_stat <- dt_1b[, .(
  q05 = as.numeric(quantile(n_variants, 0.05)),
  q25 = as.numeric(quantile(n_variants, 0.25)),
  q50 = as.numeric(quantile(n_variants, 0.50)),
  q75 = as.numeric(quantile(n_variants, 0.75)),
  q95 = as.numeric(quantile(n_variants, 0.95))
), by = .(qtl, qtl_f)]

dt_1c <- read_tsv_fast(file.path(SD1_DIR, "base_Fig1_e_1.tsv"))[qtl %in% QLEV & toupper(valid) == "TRUE"]
dt_1c[, h2 := as.numeric(h2)]
dt_1c <- dt_1c[is.finite(h2) & h2 >= 0 & h2 <= 1]
dt_1c[, sqrt_h2 := sqrt(h2)]
set.seed(42L)
dt_1c_sub <- dt_1c[, .SD[sample(.N, min(.N, 3500L))], by = qtl]
dt_1c_sub[, qtl_f := factor(qtl, levels = QLEV, labels = QDISP[QLEV])]
dt_1c_box <- dt_1c[, .(
  q05 = sqrt(as.numeric(quantile(h2, 0.05))),
  q25 = sqrt(as.numeric(quantile(h2, 0.25))),
  q50 = sqrt(as.numeric(quantile(h2, 0.50))),
  q75 = sqrt(as.numeric(quantile(h2, 0.75))),
  q95 = sqrt(as.numeric(quantile(h2, 0.95)))
), by = .(qtl)]
dt_1c_box[, qtl_f := factor(qtl, levels = QLEV, labels = QDISP[QLEV])]

dt_1d <- read_tsv_fast(file.path(SD1_DIR, "base_Fig1_a_1.tsv"))[qtl %in% QLEV & is.finite(plot_x) & plot_x >= -1.0 & plot_x <= 2.0]
dt_1d[, qtl_f := factor(qtl, levels = QLEV, labels = QDISP[QLEV])]

dt_f   <- read_tsv_fast(file.path(FG_DIR, "base_Fig1_f_1.tsv"))[annotation == "functional" & qtl %in% QLEV]
dt_g   <- read_tsv_fast(file.path(FG_DIR, "base_Fig1_g_1.tsv"))[annotation == "chromatin" & qtl %in% QLEV]
st_map <- read_tsv_fast(file.path(CHR_DIR, "state_map.tsv"))
setorder(st_map, paper_order)

dt_abc <- read_tsv_fast(file.path(ABC_DIR, "Fig_ABC_7molQTL_plotted_values.tsv"))[qtl %in% QLEV]
dt_sk  <- read_tsv_fast(file.path(ABC_DIR, "abc_7molqtl_sankey_flows.tsv"))

FUNC_META <- data.frame(
  category = c("UTR start gain", "5-prime UTR", "Splice site", "3-prime UTR",
               "synonymous", "missense", "upstream", "downstream",
               "Noncoding exon", "intron", "intragenic", "intergenic"),
  label_1l = c("UTR start gain", "5\u2032UTR", "Splice site", "3\u2032UTR",
               "Synonymous", "Missense", "Upstream", "Downstream",
               "Noncoding exon", "Intron", "Intragenic", "Intergenic"),
  label_2l = c("UTR start\ngain", "5\u2032UTR", "Splice\nsite", "3\u2032UTR",
               "Synonymous", "Missense", "Upstream", "Downstream",
               "Noncoding\nexon", "Intron", "Intragenic", "Intergenic"),
  stringsAsFactors = FALSE
)

CHROM_GRP_COL <- c(
  "TSS / promoter" = "#FCC3B4",
  "Enhancer"       = "#E9D6CA",
  "Insulator"      = "#CCE1DE",
  "Repressed / low"= "#E5E7EB"
)
st_map[, macro_grp := fifelse(
  paper_order <= 7L, "TSS / promoter",
  fifelse(paper_order <= 11L, "Enhancer",
  fifelse(paper_order == 12L, "Insulator", "Repressed / low"))
)]
st_map[, macro_col := unname(CHROM_GRP_COL[macro_grp])]
st_map[, label_compact := c(
  "CTCF/Active TSS", "Active TSS", "CTCF/Promoter", "Active Promoter",
  "Flanking TSS", "Promoter", "Poised Promoter", "Active Enhancer",
  "CTCF/Enhancer", "Primed Enhancer", "Active Element", "Insulator",
  "Polycomb Repressed", "Low Signal"
)]

ABC_META <- data.frame(
  category = c("own_prom", "other_prom",
               "link_all_enh", "link_genic", "link_intergenic",
               "link_prox_10kb", "link_mid_10_100kb", "link_far_gt100kb", "link_skip_tss",
               "unlinked_enh", "outside_abc"),
  label_1l = c("Target promoter", "Other promoter",
               "All linked enhancers", "Genic enhancer", "Intergenic enhancer",
               "Proximal (<10 kb)", "Mid-range (10\u2013100 kb)", "Long-range (>100 kb)", "Gene skipping",
               "Unlinked enhancer", "Outside ABC"),
  label_2l = c("Target\npromoter", "Other\npromoter",
               "All linked\nenhancers", "Genic\nenhancer", "Intergenic\nenhancer",
               "Proximal\n(<10 kb)", "Mid-range\n(10\u2013100 kb)", "Long-range\n(>100 kb)", "Gene\nskipping",
               "Unlinked\nenhancer", "Outside\nABC"),
  grp      = c(rep("ABC promoter", 2),
               rep("Target-linked enhancer", 3),
               rep("Spatial & skipping", 4),
               rep("Unlinked / non-ABC", 2)),
  grp_col  = c(rep("#FCC3B4", 2),
               rep("#E9D6CA", 3),
               rep("#CCE1DE", 4),
               rep("#E5E7EB", 2)),
  stringsAsFactors = FALSE
)

prep_long_enr <- function(dt_in, is_abc = FALSE) {
  dt <- copy(dt_in)
  if ("exQTL" %in% dt$qtl) dt[qtl == "exQTL", qtl := "exonQTL"]
  dt[, tis_l := tolower(trimws(as.character(tissue)))]
  dt[, fdr := as.numeric(descriptive_fisher_BH)]
  dt[, pnom := as.numeric(nominal_fisher_p)]
  dt[, cnt := as.numeric(lead_in)]
  if (is_abc) {
    dt[, lor_raw := as.numeric(display_log2_or_pip050)]
    dt[, mk := as.character(marker_pip050)]
    dt[, valid := (mk != "zero") & is.finite(lor_raw) & is.finite(cnt) & cnt > 0]
    dt[, is_solid := valid & (mk %in% c(">=5", "solid"))]
    dt[, is_open  := valid & (mk %in% c("1-4", "open"))]
    dt[, state_f  := fifelse(!valid, "zero",
                     fifelse(is_open, "sparse",
                     fifelse(is.finite(fdr) & fdr < 0.05, "sig",
                     fifelse(is.finite(pnom) & pnom < 0.05, "nom", "ns"))))]
  } else {
    dt[, lor_raw := as.numeric(log2_odds_ratio)]
    dt[, valid := is.finite(lor_raw) & is.finite(cnt) & cnt > 0]
    dt[, is_solid := valid]
    dt[, is_open  := FALSE]
    dt[, state_f  := fifelse(!valid, "zero",
                     fifelse(is.finite(fdr) & fdr < 0.05, "sig",
                     fifelse(is.finite(pnom) & pnom < 0.05, "nom", "ns")))]
  }
  dt
}

summarize_cross_tissue_ci <- function(dt_in, is_abc = FALSE) {
  dt <- prep_long_enr(dt_in, is_abc = is_abc)
  if (is_abc) {
    dt[, ci_lo := log2(pmax(as.numeric(exact_ci_low), 0.05))]
    dt[, ci_hi := log2(pmin(pmax(as.numeric(exact_ci_high), 0.05), 512.0))]
  } else {
    dt[, ci_lo := suppressWarnings(as.numeric(log2_ci_low))]
    dt[, ci_hi := suppressWarnings(as.numeric(log2_ci_high))]
  }
  dt[valid == TRUE & !is.finite(ci_lo), ci_lo := lor_raw]
  dt[valid == TRUE & !is.finite(ci_hi), ci_hi := lor_raw]
  dt[, lead_out_n := suppressWarnings(as.numeric(lead_out))]
  dt[, prop_pct := fifelse(valid & is.finite(lead_out_n) & (cnt + lead_out_n) > 0,
                           100.0 * cnt / (cnt + lead_out_n), NA_real_)]

  agg <- dt[, .(
    n_valid    = sum(valid),
    lor_mean   = if (any(valid)) mean(lor_raw[valid]) else NA_real_,
    ci_lo_mean = if (any(valid)) mean(ci_lo[valid]) else NA_real_,
    ci_hi_mean = if (any(valid)) mean(ci_hi[valid]) else NA_real_,
    prop_mean  = if (any(is.finite(prop_pct))) mean(prop_pct[is.finite(prop_pct)]) else NA_real_,
    sum_leads  = sum(cnt[valid], na.rm = TRUE),
    sig_any    = any(valid & is.finite(fdr) & fdr < 0.05),
    nom_any    = any(valid & is.finite(pnom) & pnom < 0.05),
    is_solid   = any(is_solid),
    is_open    = !any(is_solid) & any(is_open),
    max_lead   = if (any(valid)) max(cnt[valid]) else 0
  ), by = .(category, qtl)]
  agg[, log10_mean := lor_mean * log10(2)]
  agg[, state_f := fifelse(n_valid == 0L, "zero",
                   fifelse(is_open, "sparse",
                   fifelse(sig_any, "sig",
                   fifelse(nom_any, "nom", "ns"))))]
  agg[, qtl_disp := QDISP[qtl]]
  agg[, col := QCOL_STROKE[qtl]]
  agg[, fill_col := QCOL[qtl]]
  agg
}

theme_nat_blk <- function(base_size = 5.8) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      plot.background   = element_rect(fill = "transparent", colour = NA),
      panel.background  = element_rect(fill = "white", colour = NA),
      panel.border      = element_blank(),
      axis.line.x       = element_line(colour = "#000000", linewidth = 0.40),
      axis.line.y       = element_line(colour = "#000000", linewidth = 0.40),
      axis.ticks        = element_line(colour = "#000000", linewidth = 0.35),
      axis.ticks.length = unit(0.80, "mm"),
      axis.title        = element_text(family = "Arial", face = "bold", size = 5.95, colour = "#000000"),
      axis.text         = element_text(family = "Arial", size = 5.45, colour = "#000000"),
      plot.title        = element_blank(),
      legend.position   = "none",
      plot.margin       = margin(t = 0.6, r = 1.2, b = 0.5, l = 0.8, unit = "mm")
    )
}

build_enr_panel <- function(dt_in, meta_df, is_abc_flag = FALSE, x_lims, x_breaks,
                            group_seps = numeric(0), y_text_size = 5.8,
                            bar_alpha = 0.72, show_n17_note = FALSE,
                            y_lims = NULL) {
  sa <- summarize_cross_tissue_ci(dt_in, is_abc = is_abc_flag)
  cats <- rev(meta_df$category)
  lbls <- rev(meta_df$label_1l)
  n_cat <- length(cats)
  if (is.null(y_lims)) y_lims <- c(0.45, n_cat + 0.55)
  sa[, y_idx := match(category, cats)]
  sa <- sa[!is.na(y_idx)]
  dt_bar <- sa[!is.na(log10_mean), .(mean_log10 = mean(log10_mean, na.rm = TRUE)), by = .(category, y_idx)]
  dt_zebra <- data.table(y_idx = seq(2L, n_cat, by = 2L))
  dt_pts <- sa[!is.na(log10_mean) & (is_solid | is_open)]
  off_map <- setNames(seq(-0.18, 0.18, length.out = length(qlev_full)), qlev_full)
  dt_pts[, y_plot := y_idx + off_map[as.character(qtl)]]
  dt_pts[, pt_fill := ifelse(is_solid, col, "white")]
  dt_pts[, pt_edge := col]
  dt_pts[, pt_lwd  := ifelse(is_solid, 0.30, 0.56)]

  p <- ggplot() +
    geom_rect(data = dt_zebra, aes(xmin = x_lims[1], xmax = x_lims[2], ymin = y_idx - 0.5, ymax = y_idx + 0.5),
              fill = "#F8FAFC", colour = NA) +
    geom_segment(data = data.table(x = x_breaks[x_breaks != 0]),
                 aes(x = x, xend = x, y = y_lims[1], yend = y_lims[2]),
                 colour = "#F3F5F8", linewidth = 0.28) +
    geom_segment(aes(x = 0, xend = 0, y = y_lims[1], yend = y_lims[2]),
                 linetype = "solid", colour = "#64748B", linewidth = 0.40) +
    geom_segment(data = dt_bar, aes(x = 0, xend = mean_log10, y = y_idx, yend = y_idx),
                 colour = adjustcolor("#CBD5E1", alpha.f = bar_alpha), linewidth = 2.8) +
    geom_segment(data = dt_bar, aes(x = mean_log10, xend = mean_log10, y = y_idx - 0.28, yend = y_idx + 0.28),
                 colour = "#000000", linewidth = 0.52) +
    geom_point(data = dt_pts[is_open == TRUE],
               aes(x = log10_mean, y = y_plot, fill = I(pt_fill), colour = I(pt_edge), stroke = I(pt_lwd)),
               shape = 21, size = 1.54) +
    geom_point(data = dt_pts[is_solid == TRUE],
               aes(x = log10_mean, y = y_plot, fill = I(pt_fill), colour = I(pt_edge), stroke = I(pt_lwd)),
               shape = 21, size = 1.60)

  if (length(group_seps) > 0L) {
    p <- p + geom_segment(data = data.table(y = group_seps),
                          aes(x = x_lims[1], xend = x_lims[2], y = y, yend = y),
                          colour = "#CBD5E1", linewidth = 0.28)
  }

  if (show_n17_note) {
    y_far <- match("link_far_gt100kb", cats)
    p <- p +
      annotate("text", x = 1.63, y = y_far, label = "n = 17 (<5/modality)",
               family = "Arial", fontface = "bold", size = 5.40 / .pt, colour = "#000000") +
      annotate("point", x = 0.86, y = 1.85, shape = 21, size = 1.58, fill = "#475569", colour = "#000000", stroke = 0.35) +
      annotate("text",  x = 0.96, y = 1.85, label = "\u22655 fine-mapped variants", hjust = 0, vjust = 0.5,
               family = "Arial", fontface = "bold", size = 5.35 / .pt, colour = "#000000") +
      annotate("point", x = 0.86, y = 1.05, shape = 21, size = 1.54, fill = "#FFFFFF", colour = "#000000", stroke = 0.55) +
      annotate("text",  x = 0.96, y = 1.05, label = "1\u20134 fine-mapped variants", hjust = 0, vjust = 0.5,
               family = "Arial", fontface = "bold", size = 5.35 / .pt, colour = "#000000")
  }

  p +
    scale_x_continuous(limits = x_lims, breaks = x_breaks, expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_len(n_cat), labels = lbls,
                       limits = y_lims, expand = c(0, 0)) +
    labs(x = "Enrichment, log10(odds ratio)", y = NULL) +
    theme_nat_blk() +
    theme(
      axis.text.y  = element_text(family = "Arial", face = "bold", size = y_text_size, colour = "#000000"),
      axis.text.x  = element_text(family = "Arial", size = 5.45, colour = "#000000", margin = margin(t = 0.8, unit = "pt")),
      axis.title.x = element_text(family = "Arial", face = "bold", size = 5.95, colour = "#000000", margin = margin(t = 1.4, unit = "pt")),
      plot.margin  = margin(t = 0.6, r = 1.8, b = 0.4, l = 0.8, unit = "mm")
    )
}

draw_sankey_v12 <- function(dt_sub, tissue_lbl, tissue_fill, tissue_edge) {
  tot_n <- sum(dt_sub$count)
  grid.points(x = unit(0.41, "npc"), y = unit(0.955, "npc"), pch = 21, size = unit(2.05, "mm"),
              gp = gpar(fill = tissue_fill, col = tissue_edge, lwd = 0.65))
  grid.text(sprintf("%s (%d)", tissue_lbl, tot_n), x = 0.44, y = 0.955, just = "left",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 6.30, col = "#000000"))

  c1_lev <- c("ABC promoter", "Genic enhancer", "Intergenic enhancer")
  c2_lev <- c("Target promoter", "Neighbor promoter", "Proximal linked (<10 kb)",
              "Distal linked (\u226510 kb)", "Gene-skipping enhancer", "Unlinked enhancer")
  c3_lev <- qlev_full

  mk_blocks <- function(dt_cnt, keys, gap = 0.032, y_top = 0.89, y_bot = 0.05) {
    v <- setNames(rep(0, length(keys)), keys)
    for (i in seq_len(nrow(dt_cnt))) {
      k <- dt_cnt[[1]][i]
      if (k %in% keys) v[k] <- dt_cnt$n[i]
    }
    v <- v[v > 0]
    ks <- names(v)
    if (length(ks) == 0L) return(list())
    avail <- (y_top - y_bot) - gap * max(0L, length(ks) - 1L)
    tot <- sum(v)
    cur <- y_top
    out <- list()
    for (k in ks) {
      h <- avail * (v[[k]] / tot)
      out[[k]] <- c(y0 = cur - h, y1 = cur, n = v[[k]])
      cur <- cur - h - gap
    }
    out
  }

  b1 <- mk_blocks(dt_sub[, .(n = sum(count)), by = elem_class], c1_lev, gap = 0.042, y_top = 0.89, y_bot = 0.05)
  b2 <- mk_blocks(dt_sub[, .(n = sum(count)), by = mechanism],  c2_lev, gap = 0.030, y_top = 0.89, y_bot = 0.05)
  b3 <- mk_blocks(dt_sub[, .(n = sum(count)), by = qtl],        c3_lev, gap = 0.022, y_top = 0.89, y_bot = 0.05)

  x1 <- 0.268; x2 <- 0.515; x3 <- 0.742; bw <- 0.022
  draw_ribbon <- function(xa, ya0, ya1, xb, yb0, yb1, fill_col) {
    t <- seq(0, 1, length.out = 28)
    s <- t^2 * (3 - 2 * t)
    xx <- xa + (xb - xa) * t
    top_y <- ya1 + (yb1 - ya1) * s
    bot_y <- ya0 + (yb0 - ya0) * s
    grid.polygon(x = c(xx, rev(xx)), y = c(top_y, rev(bot_y)),
                 gp = gpar(fill = adjustcolor(fill_col, alpha.f = 0.38), col = NA))
  }

  col_c1 <- c("ABC promoter" = "#475569", "Genic enhancer" = "#78716C", "Intergenic enhancer" = "#94A3B8")
  d12 <- dt_sub[, .(n = sum(count)), by = .(elem_class, mechanism)]
  c1_cur <- vapply(b1, function(z) z[["y1"]], numeric(1))
  c2_in  <- vapply(b2, function(z) z[["y1"]], numeric(1))
  for (i in seq_len(nrow(d12))) {
    k1 <- d12$elem_class[i]; k2 <- d12$mechanism[i]; nv <- d12$n[i]
    if (nv <= 0 || is.null(b1[[k1]]) || is.null(b2[[k2]])) next
    h1 <- (b1[[k1]][["y1"]] - b1[[k1]][["y0"]]) * (nv / b1[[k1]][["n"]])
    h2 <- (b2[[k2]][["y1"]] - b2[[k2]][["y0"]]) * (nv / b2[[k2]][["n"]])
    draw_ribbon(x1 + bw, c1_cur[k1] - h1, c1_cur[k1], x2, c2_in[k2] - h2, c2_in[k2], col_c1[k1])
    c1_cur[k1] <- c1_cur[k1] - h1
    c2_in[k2]  <- c2_in[k2]  - h2
  }

  d23 <- dt_sub[, .(n = sum(count)), by = .(mechanism, qtl)]
  c2_out <- vapply(b2, function(z) z[["y1"]], numeric(1))
  c3_cur <- vapply(b3, function(z) z[["y1"]], numeric(1))
  for (i in seq_len(nrow(d23))) {
    k2 <- d23$mechanism[i]; k3 <- d23$qtl[i]; nv <- d23$n[i]
    if (nv <= 0 || is.null(b2[[k2]]) || is.null(b3[[k3]])) next
    h2 <- (b2[[k2]][["y1"]] - b2[[k2]][["y0"]]) * (nv / b2[[k2]][["n"]])
    h3 <- (b3[[k3]][["y1"]] - b3[[k3]][["y0"]]) * (nv / b3[[k3]][["n"]])
    draw_ribbon(x2 + bw, c2_out[k2] - h2, c2_out[k2], x3, c3_cur[k3] - h3, c3_cur[k3], QCOL[k3])
    c2_out[k2] <- c2_out[k2] - h2
    c3_cur[k3] <- c3_cur[k3] - h3
  }

  for (k in names(b1)) {
    y0 <- b1[[k]][["y0"]]; y1 <- b1[[k]][["y1"]]
    grid.rect(x = x1 + bw / 2, y = 0.5 * (y0 + y1), width = bw, height = y1 - y0,
              gp = gpar(fill = col_c1[k], col = "#000000", lwd = 0.40))
    grid.text(sprintf("%s (%d)", k, b1[[k]][["n"]]), x = x1 - 0.015, y = 0.5 * (y0 + y1), just = "right",
              gp = gpar(fontfamily = "Arial", fontsize = 5.45, fontface = "bold", col = "#000000"))
  }

  keys2 <- names(b2)
  y2_arr <- vapply(keys2, function(k) 0.5 * (b2[[k]][["y0"]] + b2[[k]][["y1"]]), numeric(1))
  n2 <- length(y2_arr)
  if (n2 >= 2L) {
    for (i in 2:n2) y2_arr[i] <- min(y2_arr[i], y2_arr[i - 1L] - 0.132)
    y2_arr[n2] <- max(0.075, y2_arr[n2])
    for (i in (n2 - 1L):1L) y2_arr[i] <- max(y2_arr[i], y2_arr[i + 1L] + 0.132)
  }
  for (idx in seq_along(keys2)) {
    k <- keys2[idx]
    y0 <- b2[[k]][["y0"]]; y1 <- b2[[k]][["y1"]]
    grid.rect(x = x2 + bw / 2, y = 0.5 * (y0 + y1), width = bw, height = y1 - y0,
              gp = gpar(fill = "#CBD5E1", col = "#000000", lwd = 0.40))
    lbl2 <- sub("^Gene-skipping$", "Gene skipping", sub(" enhancer", "", sub(" linked", "", k)))
    txt2 <- sprintf("%s (%d)", lbl2, b2[[k]][["n"]])
    tg <- grid::textGrob(txt2, gp = gpar(fontfamily = "Arial", fontsize = 5.45, fontface = "bold"))
    grid.roundrect(x = x2 + bw / 2, y = y2_arr[idx],
                   width = grid::grobWidth(tg) + unit(1.9, "mm"), height = unit(3.15, "mm"),
                   r = unit(0.6, "mm"),
                   gp = gpar(fill = adjustcolor("white", alpha.f = 0.96), col = "#CBD5E1", lwd = 0.30))
    grid.text(txt2, x = unit(x2 + bw / 2, "npc"), y = unit(y2_arr[idx], "npc") + unit(0.18, "mm"),
              gp = gpar(fontfamily = "Arial", fontsize = 5.45, fontface = "bold", col = "#000000"))
  }

  keys3 <- names(b3)
  y_arr <- vapply(keys3, function(k) 0.5 * (b3[[k]][["y0"]] + b3[[k]][["y1"]]), numeric(1))
  n3 <- length(y_arr)
  min_gap <- 0.073
  if (n3 >= 2L) {
    for (i in 2:n3) y_arr[i] <- min(y_arr[i], y_arr[i - 1L] - min_gap)
    y_arr[n3] <- max(0.055, y_arr[n3])
    for (i in (n3 - 1L):1L) y_arr[i] <- max(y_arr[i], y_arr[i + 1L] + min_gap)
  }
  for (idx in seq_along(keys3)) {
    k <- keys3[idx]
    y0 <- b3[[k]][["y0"]]; y1 <- b3[[k]][["y1"]]
    yc <- 0.5 * (y0 + y1)
    yt <- y_arr[idx]
    grid.rect(x = x3 + bw / 2, y = yc, width = bw, height = y1 - y0,
              gp = gpar(fill = QCOL[k], col = "#000000", lwd = 0.40))
    grid.lines(x = c(x3 + bw, x3 + bw + 0.012, x3 + bw + 0.025), y = c(yc, yc, yt),
               gp = gpar(col = "#475569", lwd = 0.36))
    grid.text(sprintf("%s (%d)", k, b3[[k]][["n"]]), x = x3 + bw + 0.030, y = yt, just = "left",
              gp = gpar(fontfamily = "Arial", fontsize = 5.35, fontface = "bold", col = "#000000"))
  }
}
