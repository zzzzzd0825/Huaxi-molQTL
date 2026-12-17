#!/usr/bin/env Rscript
# Shared helpers, locus preprocessors, and 3-track LD stack builder for Main Figure 3 (Fig3a-Fig3k)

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
  library(ggplot2)
  library(data.table)
})

if (!file.exists(XLSX_PATH)) XLSX_PATH <- file.path(R_DIR, "figure_source_tables.xlsx")

FIG4_DATA <- file.path(OUT_ROOT, "figure_data", "data", "Fig4")
EV_SRC    <- file.path(OUT_ROOT, "figure_data/fig1_architecture", "source_data")
TRK_DIR   <- file.path(IGV_EXP_DIR, "tracks")
GTF_CACHE <- file.path(TRK_DIR, "Fig3_Ensembl104_genes_exons.tsv")
MRPL_GTF  <- file.path(TRK_DIR, "Fig3_MRPL47_Ensembl104_genes_exons.tsv")
MC_DIR    <- file.path(OUT_ROOT, "figure_data/coloc_audit", "baseline", "reproduction", "multimodal_case")

theme_f3 <- function(base_pt = 5.8) {
  theme_classic(base_size = base_pt, base_family = "Arial") +
    theme(
      text              = element_text(family = "Arial", colour = "#000000"),
      plot.title        = element_blank(),
      plot.subtitle     = element_blank(),
      axis.title        = element_text(family = "Arial", size = 5.75, face = "bold", colour = "#000000"),
      axis.text         = element_text(family = "Arial", size = 5.40, colour = "#000000"),
      axis.line         = element_line(colour = "#000000", linewidth = 0.40),
      axis.ticks        = element_line(colour = "#000000", linewidth = 0.32),
      axis.ticks.length = unit(0.75, "mm"),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      legend.text       = element_text(family = "Arial", size = 5.40, colour = "#000000"),
      legend.title      = element_blank(),
      legend.key.size   = unit(1.9, "mm"),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      strip.background  = element_blank(),
      strip.text        = element_blank(),
      panel.grid        = element_blank(),
      panel.background  = element_blank(),
      plot.background   = element_blank(),
      plot.margin       = margin(0.9, 1.0, 0.5, 0.6, "mm")
    )
}

BIN_COLS <- c("#1D78B5", "#A6CEE3", "#32A02C", "#FB7E00", "#E31A1C")

ld_r2_col <- function(r2) {
  out <- rep(BIN_COLS[1], length(r2))
  ok  <- is.finite(r2)
  out[ok & r2 > 0.20] <- BIN_COLS[2]
  out[ok & r2 > 0.40] <- BIN_COLS[3]
  out[ok & r2 > 0.60] <- BIN_COLS[4]
  out[ok & r2 > 0.80] <- BIN_COLS[5]
  out
}

prep_slc_locus <- function(dt, lo_bp, hi_bp, ref_bp) {
  clean_role <- function(role_nm) {
    s <- copy(dt[role == role_nm & as.numeric(pos) >= lo_bp & as.numeric(pos) <= hi_bp])
    s[, `:=`(p_n = as.numeric(pos), yv = -log10(pmax(as.numeric(P), 1e-300)), rv = suppressWarnings(as.numeric(r2)))]
    s[, `:=`(col = ld_r2_col(rv), is_lead = abs(p_n - ref_bp) == min(abs(p_n - ref_bp)), metric_val = fifelse(is.finite(rv), rv, 0))]
    setorder(s, metric_val, is_lead)
    s[, .(x = p_n / 1e6, y = yv, col, is_lead, metric_val)]
  }
  list(gw = clean_role("GWAS"), qt = clean_role("isoQTL"), eq = clean_role("eQTL"), lead_x = ref_bp / 1e6)
}

prep_mrpl_locus <- function(gw_dt, cis_dt, lo_bp, hi_bp, ref_bp) {
  s_apa <- copy(cis_dt[context == "liver__apaQTL" & as.numeric(bp) >= lo_bp & as.numeric(bp) <= hi_bp])
  s_eq  <- copy(cis_dt[context == "liver__eQTL"   & as.numeric(bp) >= lo_bp & as.numeric(bp) <= hi_bp])
  r2_map <- s_apa[, .(bp_n = as.numeric(bp), rv = suppressWarnings(as.numeric(r2)))]

  s_gw <- copy(gw_dt[as.numeric(pos) >= lo_bp & as.numeric(pos) <= hi_bp])
  s_gw[, bp_n := as.numeric(pos)]
  s_gw <- merge(s_gw, r2_map, by = "bp_n", all.x = FALSE)
  s_gw[, yv := -log10(pmax(as.numeric(pvalue), 1e-300))]

  fmt_track <- function(dt_in, pos_col, y_col, rv_col) {
    out <- copy(dt_in)
    out[, `:=`(p_n = as.numeric(get(pos_col)), yv = as.numeric(get(y_col)), rv = suppressWarnings(as.numeric(get(rv_col))))]
    out[, `:=`(col = ld_r2_col(rv), is_lead = (abs(p_n - ref_bp) == min(abs(p_n - ref_bp))), metric_val = fifelse(is.finite(rv), rv, 0))]
    setorder(out, metric_val, is_lead)
    out[, .(x = p_n / 1e6, y = yv, col, is_lead, metric_val)]
  }

  s_apa[, `:=`(bp_n = as.numeric(bp), yv = -log10(pmax(as.numeric(P), 1e-300)), rv = suppressWarnings(as.numeric(r2)))]
  s_eq[,  `:=`(bp_n = as.numeric(bp), yv = -log10(pmax(as.numeric(P), 1e-300)), rv = suppressWarnings(as.numeric(r2)))]

  list(gw = fmt_track(s_gw, "bp_n", "yv", "rv"),
       qt = fmt_track(s_apa, "bp_n", "yv", "rv"),
       eq = fmt_track(s_eq, "bp_n", "yv", "rv"),
       lead_x = ref_bp / 1e6)
}

prep_gene_tracks <- function(locus_key, focal_gene, lo_bp, hi_bp, lead_x, lane_ys, pad_w = 0.025) {
  lo_m <- lo_bp / 1e6; hi_m <- hi_bp / 1e6; span_m <- hi_m - lo_m
  sub_g <- copy(gtf_all[locus == locus_key & feature == "gene" & biotype == "protein_coding"])
  sub_g <- sub_g[!grepl("^ENSBTAG", gene_name) | (gene_name %in% focal_gene)]
  sub_g[, `:=`(x0 = clip_start / 1e6, x1 = clip_end / 1e6)]
  sub_g[, xmid := 0.5 * (x0 + x1)]
  sub_g[, is_focal := (gene_name %in% focal_gene)]
  setorder(sub_g, -is_focal, x0)

  lane_intervals <- list(list(), list(), list())
  lanes <- integer(nrow(sub_g)); lbl_xs <- numeric(nrow(sub_g))
  for (r in seq_len(nrow(sub_g))) {
    gx0 <- sub_g$x0[r]; gx1 <- sub_g$x1[r]; gn <- sub_g$gene_name[r]
    lw <- max(0.092 * span_m, nchar(gn) * pad_w * span_m)
    lx <- min(max(0.5 * (gx0 + gx1), lo_m + 0.115 * span_m), hi_m - 0.115 * span_m)
    if (abs(lx - lead_x) < 0.110 * span_m) {
      if (lead_x - gx0 >= gx1 - lead_x) {
        lx <- min(max(lo_m + 0.115 * span_m, lead_x - 0.120 * span_m), lx)
      } else {
        lx <- max(min(hi_m - 0.115 * span_m, lead_x + 0.120 * span_m), lx)
      }
    }
    u0 <- min(gx0, lx - lw); u1 <- max(gx1, lx + lw)
    picked <- 1L; min_ov <- Inf
    for (ln in 1:3) {
      clash <- any(vapply(lane_intervals[[ln]], function(iv) !(u1 < iv[1] - 0.030 * span_m || u0 > iv[2] + 0.030 * span_m), logical(1)))
      if (!clash) { picked <- ln; break }
      ov_amt <- sum(vapply(lane_intervals[[ln]], function(iv) max(0, min(u1, iv[2]) - max(u0, iv[1])), numeric(1)))
      if (ov_amt < min_ov) { min_ov <- ov_amt; picked <- ln }
    }
    lane_intervals[[picked]][[length(lane_intervals[[picked]]) + 1L]] <- c(u0, u1)
    lanes[r] <- picked; lbl_xs[r] <- lx
  }
  sub_g[, lane := lanes]; sub_g[, lx := lbl_xs]; sub_g[, yg := lane_ys[lane]]

  sub_ex <- merge(
    gtf_all[locus == locus_key & feature == "exon", .(gene_id, ex0 = clip_start / 1e6, ex1 = clip_end / 1e6)],
    sub_g[, .(gene_id, gene_name, yg, is_focal)], by = "gene_id"
  )
  min_exw <- 0.0024 * span_m
  sub_ex[ex1 - ex0 < min_exw, `:=`(ex0 = 0.5 * (ex0 + ex1) - 0.5 * min_exw, ex1 = 0.5 * (ex0 + ex1) + 0.5 * min_exw)]
  list(genes = sub_g, exons = sub_ex)
}

draw_3track_ld_stack <- function(locus_key, focal_gene, focal_col, chrom_lbl,
                                 lo_bp, hi_bp, reg_data, track_specs,
                                 rsid_lbl, rsid_side = "right", rsid_dx = 0.035,
                                 rsid_y_overrides = NULL, show_niu_legend = FALSE) {
  lo_m <- lo_bp / 1e6; hi_m <- hi_bp / 1e6; span_m <- hi_m - lo_m
  lo_pad <- lo_m - 0.020 * span_m; hi_pad <- hi_m + 0.020 * span_m
  lead_x <- reg_data$lead_x

  gt <- prep_gene_tracks(locus_key, names(focal_col), lo_bp, hi_bp, lead_x, lane_ys = c(16.8, 9.2, 1.6), pad_w = 0.026)
  gt$genes[, gcol := fifelse(gene_name %in% names(focal_col), focal_col[gene_name], "#475569")]
  gt$exons[, gcol := fifelse(gene_name %in% names(focal_col), focal_col[gene_name], "#475569")]

  assoc_list <- list(); ax_list <- list(); ytk_list <- list()
  rsid_list <- list(); ptr_list <- list(); h4_list <- list()
  hj <- if (rsid_side == "right") 0 else 1
  for (i in seq_along(track_specs)) {
    ts <- track_specs[[i]]
    df <- copy(ts$df); nm <- ts$lbl; y0 <- ts$y0; hh <- ts$h; sc <- ts$scale; tks <- ts$tks
    df[, yy := y0 + pmin(1.0, y / sc) * hh]
    assoc_list[[i]] <- df
    ax_list[[i]] <- data.table(y0 = y0, y1 = y0 + hh, lbl = nm)
    ytk_list[[i]] <- data.table(y = y0 + (tks / sc) * hh, lbl = sprintf("%d", tks))
    if (!is.null(ts$h4_txt) && nzchar(ts$h4_txt)) {
      h4_list[[length(h4_list) + 1L]] <- data.table(x = lo_m + 0.010 * span_m, y = y0 + hh - 0.5, lbl = ts$h4_txt)
    }

    ld_row <- df[is_lead == TRUE][1L]
    dx_i <- if (length(rsid_dx) >= i) rsid_dx[i] else rsid_dx[1L]
    x_lbl <- ld_row$x + (if (rsid_side == "right") dx_i else -dx_i) * span_m
    y_ov <- if (!is.null(rsid_y_overrides) && length(rsid_y_overrides) >= i) rsid_y_overrides[i] else NA_real_
    y_lbl <- if (is.finite(y_ov)) y_ov else (ld_row$yy + 0.6)
    rsid_list[[i]] <- data.table(x = x_lbl, y = y_lbl, hj = hj, lbl = rsid_lbl)
    if (abs(y_lbl - ld_row$yy) > 2.2 || dx_i > 0.06) {
      sgn <- sign(y_lbl - ld_row$yy)
      if (rsid_side == "left" && dx_i > 0.08) {
        ptr_list[[length(ptr_list) + 1L]] <- data.table(
          x0 = x_lbl + 0.008 * span_m, y0 = y_lbl,
          x1 = ld_row$x - 0.010 * span_m, y1 = ld_row$yy
        )
      } else {
        ptr_x1 <- if (rsid_side == "right") {
          ld_row$x + 0.008 * span_m
        } else if (sgn > 0) {
          ld_row$x - 0.008 * span_m
        } else {
          ld_row$x - 0.009 * span_m
        }
        ptr_y1 <- if (sgn > 0) (ld_row$yy + 1.15) else (ld_row$yy + 0.25)
        ptr_list[[length(ptr_list) + 1L]] <- data.table(
          x0 = if (rsid_side == "right") (x_lbl - 0.006 * span_m) else (x_lbl + 0.006 * span_m),
          y0 = y_lbl - 0.70 * sgn, x1 = ptr_x1, y1 = ptr_y1
        )
      }
    }
  }
  pts_dt  <- rbindlist(assoc_list)
  ax_dt   <- rbindlist(ax_list)
  ytk_dt  <- rbindlist(ytk_list)
  rsid_dt <- rbindlist(rsid_list)
  ptr_dt  <- if (length(ptr_list) > 0L) rbindlist(ptr_list) else NULL
  h4_dt   <- if (length(h4_list) > 0L) rbindlist(h4_list) else NULL

  y_breaks <- c(9.2, 0.5 * (ax_dt$y0 + ax_dt$y1))
  y_labels <- c("Genes", ax_dt$lbl)
  bx <- pretty(c(lo_m + 0.05 * span_m, hi_m - 0.05 * span_m), n = 3)
  bx <- bx[bx >= lo_m + 0.02 * span_m & bx <= hi_m - 0.02 * span_m]

  niu_rows <- data.table(
    y     = seq(99.8, 87.4, length.out = 5L),
    fill  = rev(BIN_COLS),
    label = c("0.8 < r\u00b2 \u2264 1.0", "0.6 < r\u00b2 \u2264 0.8", "0.4 < r\u00b2 \u2264 0.6",
              "0.2 < r\u00b2 \u2264 0.4", "0.0 \u2264 r\u00b2 \u2264 0.2")
  )
  leg_x0 <- hi_m - 0.295 * span_m; leg_sq_w <- 0.022 * span_m; leg_sq_h <- 2.10

  p <- ggplot() +
    annotate("rect", xmin = lead_x - 0.015 * span_m, xmax = lead_x + 0.015 * span_m, ymin = 0.6, ymax = 99.6,
             fill = "#CBB1D5", alpha = 0.28) +
    annotate("segment", x = lead_x, xend = lead_x, y = 0.6, yend = 99.6,
             linetype = "solid", colour = "#6A3D9A", linewidth = 0.36) +
    geom_segment(data = ax_dt, aes(x = lo_pad, xend = hi_pad, y = y0, yend = y0), colour = "#475569", linewidth = 0.30) +
    geom_segment(data = ax_dt, aes(x = lo_pad, xend = lo_pad, y = y0, yend = y1), colour = "#000000", linewidth = 0.40) +
    geom_segment(data = ytk_dt, aes(x = lo_pad - 0.013 * span_m, xend = lo_pad, y = y, yend = y),
                 colour = "#000000", linewidth = 0.34) +
    geom_text(data = ytk_dt, aes(x = lo_pad - 0.018 * span_m, y = y, label = lbl),
              hjust = 1, vjust = 0.5, size = 5.35 / .pt, family = "Arial", colour = "#000000") +
    geom_segment(data = gt$genes, aes(x = x0, xend = x1, y = yg, yend = yg,
                 colour = gcol, linewidth = ifelse(is_focal, 0.56, 0.32))) +
    geom_rect(data = gt$exons, aes(xmin = ex0, xmax = ex1, ymin = yg - 0.72, ymax = yg + 0.72,
              fill = gcol), colour = NA) +
    geom_text(data = gt$genes, aes(x = lx, y = yg + 1.85, label = gene_name,
              fontface = ifelse(is_focal, "bold.italic", "italic")),
              colour = "#000000", hjust = 0.5, vjust = 0, size = 5.35 / .pt, family = "Arial") +
    geom_point(data = pts_dt[!is_lead & metric_val <= 0.20], aes(x = x, y = yy, fill = col),
               shape = 21, colour = "#000000", stroke = 0.14, size = 0.82, alpha = 0.84) +
    geom_point(data = pts_dt[!is_lead & metric_val > 0.20], aes(x = x, y = yy, fill = col),
               shape = 21, colour = "#000000", stroke = 0.18, size = 1.12, alpha = 0.90)
  if (!is.null(ptr_dt) && nrow(ptr_dt) > 0L) {
    p <- p + geom_segment(data = ptr_dt, aes(x = x0, xend = x1, y = y0, yend = y1),
                          colour = "#475569", linewidth = 0.28)
  }
  p <- p +
    geom_point(data = pts_dt[is_lead == TRUE], aes(x = x, y = yy), shape = 23, size = 2.15,
               fill = "#6A3D9A", colour = "white", stroke = 0.65) +
    geom_text(data = rsid_dt, aes(x = x, y = y, label = lbl, hjust = hj),
              vjust = 0.5, size = 5.40 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    scale_fill_identity() + scale_colour_identity() + scale_linewidth_identity() +
    scale_x_continuous(breaks = bx, labels = sprintf("%.2f", bx), expand = c(0, 0)) +
    scale_y_continuous(breaks = y_breaks, labels = y_labels, expand = c(0, 0)) +
    coord_cartesian(xlim = c(lo_pad, hi_pad), ylim = c(0.4, 108.5), clip = "off") +
    labs(x = sprintf("%s position (Mb, ARS-UCD1.2)", chrom_lbl), y = "\u2212log10(P)") +
    theme_f3() +
    theme(
      axis.line.y  = element_blank(), axis.ticks.y = element_blank(),
      axis.text.y  = element_text(size = 5.40, face = "bold", colour = "#000000", margin = margin(r = 6.6, unit = "mm"), lineheight = 1.05),
      axis.title.y = element_text(size = 5.75, face = "bold", colour = "#000000", margin = margin(r = 1.0, unit = "mm")),
      axis.text.x  = element_text(size = 5.40, colour = "#000000"),
      axis.title.x = element_text(size = 5.75, face = "bold", colour = "#000000"),
      plot.margin  = margin(0.8, 1.4, 0.5, 0.5, "mm")
    )

  if (!is.null(h4_dt) && nrow(h4_dt) > 0L) {
    p <- p + geom_text(data = h4_dt, aes(x = x, y = y, label = lbl), hjust = 0, vjust = 1,
                       size = 5.40 / .pt, fontface = "bold", family = "Arial", colour = "#000000")
  }

  if (show_niu_legend) {
    p <- p +
      annotate("rect", xmin = leg_x0 - 0.015 * span_m, xmax = hi_pad, ymin = 83.2, ymax = 106.2, fill = "#FFFFFF", colour = NA) +
      annotate("text", x = leg_x0, y = 103.3, label = "r\u00b2",
               hjust = 0, vjust = 0.5, size = 5.45 / .pt, fontface = "bold.italic", family = "Arial", colour = "#000000") +
      geom_rect(data = niu_rows,
                aes(xmin = leg_x0, xmax = leg_x0 + leg_sq_w, ymin = y - 0.5 * leg_sq_h, ymax = y + 0.5 * leg_sq_h, fill = fill),
                colour = "#000000", linewidth = 0.24) +
      geom_text(data = niu_rows,
                aes(x = leg_x0 + leg_sq_w + 0.014 * span_m, y = y, label = label),
                hjust = 0, vjust = 0.5, size = 5.35 / .pt, family = "Arial", colour = "#000000")
  }
  p
}
