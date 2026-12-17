#!/usr/bin/env Rscript
# Figure 2e: Trait-by-modality colocalization and TWAS map across 35 complex traits

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig2_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig2",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig2")
  )) {
    if (file.exists(file.path(cand, "Fig2_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig2 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig2_common.R"))

coloc_single    <- read_tsv_fast(file.path(OUT_ROOT, "colocalization", "lead_window_results", "all43_14contexts_lead_1Mb_coloc.tsv.gz"))
coloc_joint_all <- read_tsv_fast(file.path(OUT_ROOT, "colocalization/joint_cojo", "results", "joint_COJO_coloc_all.tsv.gz"))
coloc_joint_h4  <- read_tsv_fast(file.path(OUT_ROOT, "colocalization/joint_cojo", "results", "H4_ge_0.8.tsv"))
twas_sum        <- read_tsv_fast(file.path(OUT_ROOT, "twas/omiga", "spredixcan_summary", "analysis_summary.tsv"))
s10d            <- load_fig2_s10d()

make_panel_d <- function() {
  coloc_single[, h4 := as.numeric(PP.H4.abf)]
  coloc_single[, qtl_c := norm_qtl(Modality)]
  coloc_single[, tis_c := tolower(Tissue)]
  mx_single <- coloc_single[is.finite(h4), .(max_h4 = max(h4, na.rm = TRUE)), by = .(Trait, tis_c, qtl_c)]

  j_ok <- coloc_joint_all[status == "tested" & is.finite(as.numeric(PP.H4.abf))]
  j_ok[, `:=`(h4 = as.numeric(PP.H4.abf), tis_c = tolower(Tissue), qtl_c = "Cross-modality")]
  mx_joint_tis <- j_ok[, .(max_h4 = max(h4, na.rm = TRUE)), by = .(Trait, tis_c, qtl_c)]
  mx_all <- rbind(mx_single, mx_joint_tis)

  coloc_s_pos <- coloc_single[h4 >= 0.8]
  coloc_s_id  <- unique(coloc_s_pos[, .(Tissue, Modality, Trait, Gene, Lead)])
  coloc_joint_h4[, h4 := as.numeric(PP.H4.abf)]
  coloc_j_pos  <- coloc_joint_h4[h4 >= 0.8 & status == "tested"]
  coloc_j_uniq <- coloc_j_pos[!coloc_s_id, on = .(Tissue, Modality, Trait, Gene, Lead)]

  twas_pos <- twas_sum[as.numeric(n_significant) > 0]
  twas_pos[, `:=`(qtl_c = norm_qtl(modality), tis_c = tolower(tissue))]
  twas_pos[, ctx_key := paste(tis_c, qtl_c, trait, sep = "__")]
  twas_keys <- unique(twas_pos$ctx_key)

  trait_cats <- list(
    list("Carcass\ncuts", CAT_COL[["Carcass cuts"]], c(
      "striploin", "tenderloin", "rump_meat", "topside", "knuckle",
      "fore_shin", "hind_shin", "Biceps.brachii", "retail_meat", "trim_meat",
      "net_meat_weight", "waist_meat_thickness")),
    list("Organ\nweights", CAT_COL[["Organ weights"]], c(
      "spleenweight", "heartweight", "liverweight", "lungweight",
      "kidneyweight", "testisweight", "penisweight")),
    list("Skeletal &\nbody size", CAT_COL[["Skeletal & body size"]], c(
      "boneweight", "tailweight", "headweight", "carcass_length",
      "carcass_indepth", "carcass_chest_indepth", "hind_leg_length",
      "hind_leg_circumference", "hind_leg_thickness")),
    list("Growth &\nyield", CAT_COL[["Growth & efficiency"]], c(
      "average_daily_gain", "liveweight", "carcass_weight",
      "dressing_percentage", "cattlehide_weight")),
    list("Meat\nquality", CAT_COL[["Meat quality & fat"]], c(
      "fat_coverage_rate", "marbling"))
  )

  row_dt_list <- list()
  grp_spans <- list()
  cur_r <- 1L
  for (g in trait_cats) {
    r0 <- cur_r
    for (tr in g[[3]]) {
      row_dt_list[[cur_r]] <- data.table(r = cur_r, cat = g[[1]], cat_col = g[[2]], Trait = tr, label = pretty_trait_full(tr))
      cur_r <- cur_r + 1L
    }
    grp_spans[[length(grp_spans) + 1L]] <- data.table(cat = g[[1]], col = g[[2]], r0 = r0, r1 = cur_r - 1L)
  }
  rows_dt <- rbindlist(row_dt_list)
  n_rows <- nrow(rows_dt)
  rows_dt[, y := n_rows - r + 1.0]
  grps <- rbindlist(grp_spans)
  grps[, `:=`(ymax = n_rows - r0 + 1.44, ymin = n_rows - r1 + 0.56, ymid = n_rows - 0.5 * (r0 + r1) + 1.0)]

  q8 <- c("eQTL", "exonQTL", "isoQTL", "sQTL", "stQTL", "apaQTL", "edQTL", "Cross-modality")
  q8_lbl <- c("eQTL", "exonQTL", "isoQTL", "sQTL", "stQTL", "apaQTL", "edQTL", "Cross-modality")
  col_meta <- rbind(
    data.table(tis_c = "liver",  qtl_c = q8, tis_lbl = "Liver",  col_lbl = q8_lbl),
    data.table(tis_c = "muscle", qtl_c = q8, tis_lbl = "Muscle", col_lbl = q8_lbl)
  )
  col_meta[, x := c(seq_len(8L), 9.45 + seq(0, 7))]

  cells <- CJ(r = rows_dt$r, x = col_meta$x)
  cells <- merge(cells, rows_dt[, .(r, Trait, y)], by = "r")
  cells <- merge(cells, col_meta, by = "x")
  cells <- merge(cells, mx_all, by = c("Trait", "tis_c", "qtl_c"), all.x = TRUE)
  cells[, is_na_cell := !is.finite(max_h4)]
  cells[is.na(max_h4), max_h4 := 0]
  cells[, ctx_key := paste(tis_c, qtl_c, Trait, sep = "__")]
  cells[, is_twas := ctx_key %in% twas_keys]
  cells[, pass80 := max_h4 >= 0.80]
  cells[, fill_col := scales::col_numeric(c("#FFFFFF", "#E9D6CA", "#F9B063", "#F18072", "#CC625F"), domain = c(0.15, 1.0))(pmin(1, pmax(0.15, max_h4)))]

  bar_e  <- coloc_s_pos[qtl_c == "eQTL", .(n_eq = .N), by = Trait]
  bar_ne <- coloc_s_pos[qtl_c != "eQTL", .(n_ne = .N), by = Trait]
  bar_jt <- coloc_j_uniq[, .(n_jt = .N), by = Trait]
  bars <- merge(rows_dt[, .(Trait, y)], bar_ne, by = "Trait", all.x = TRUE)
  bars <- merge(bars, bar_e,  by = "Trait", all.x = TRUE)
  bars <- merge(bars, bar_jt, by = "Trait", all.x = TRUE)
  for (cn in c("n_ne", "n_eq", "n_jt")) bars[is.na(get(cn)), (cn) := 0L]
  bars[, n_non_eq := n_ne + n_jt]
  bars[, tot_bar := n_non_eq + n_eq]

  max_c  <- 20L
  x_bar0 <- 17.85
  x_barw <- 5.10
  scale_cnt <- function(v) x_bar0 + (v / max_c) * x_barw

  bar_rects <- rbindlist(list(
    bars[n_non_eq > 0, .(y, xmin = scale_cnt(0), xmax = scale_cnt(n_non_eq), fill = "#80B1D2")],
    bars[n_eq > 0,     .(y, xmin = scale_cnt(n_non_eq), xmax = scale_cnt(n_non_eq + n_eq), fill = "#F18072")]
  ))

  tis_strip <- data.table(
    xmin = c(0.55, 9.00), xmax = c(8.45, 16.90),
    ymin = n_rows + 1.50, ymax = n_rows + 2.80,
    fill = c("#FCC3B4", "#80B1D2"), lbl = c("Liver", "Muscle")
  )
  mod_strip <- copy(col_meta)[, .(
    xmin = x - 0.43, xmax = x + 0.43, ymin = n_rows + 0.65, ymax = n_rows + 1.35,
    fill = unname(MOD_COL[qtl_c])
  )]

  axis_ticks_dt <- data.table(tick_val = c(0, 5, 10, 15, 20))
  axis_ticks_dt[, tx := scale_cnt(tick_val)]

  x_left_cat <- -20.8
  col_xs <- c(-20.6, -16.3, -11.4, -6.5)
  leg_mod_dt <- data.table(
    lbl  = MOD_ORD,
    cx   = col_xs[((seq_along(MOD_ORD) - 1L) %% 4L) + 1L],
    ry   = ifelse(seq_along(MOD_ORD) <= 4L, 39.85, 38.75),
    fill = unname(MOD_COL[MOD_ORD])
  )
  ggplot() +
    geom_rect(data = grps, aes(xmin = x_left_cat, xmax = -0.08, ymin = ymin, ymax = ymax, fill = col), alpha = 0.42, colour = NA) +
    geom_text(data = data.frame(x = -20.6, y = 41.05, lbl = "cis-molQTL modalities"),
              aes(x = x, y = y, label = lbl), hjust = 0, vjust = 0.5,
              size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    geom_rect(data = leg_mod_dt, aes(xmin = cx, xmax = cx + 0.78, ymin = ry - 0.36, ymax = ry + 0.36, fill = fill),
              colour = "#000000", linewidth = 0.25) +
    geom_text(data = leg_mod_dt, aes(x = cx + 1.05, y = ry, label = lbl),
              hjust = 0, vjust = 0.5, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    geom_text(data = data.frame(x = -20.6, y = 37.50, lbl = "GWAS colocalization (PP.H4)"),
              aes(x = x, y = y, label = lbl), hjust = 0, vjust = 0.5,
              size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    annotate("point", x = -20.1,  y = 36.35, shape = 21, size = 1.20, fill = "#E9D6CA", colour = "#94A3B8", stroke = 0.30) +
    annotate("text",  x = -19.45, y = 36.35, label = "0.25", hjust = 0, vjust = 0.5, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("point", x = -16.8,  y = 36.35, shape = 21, size = 1.80, fill = "#F9B063", colour = "#94A3B8", stroke = 0.30) +
    annotate("text",  x = -16.10, y = 36.35, label = "0.55", hjust = 0, vjust = 0.5, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("point", x = -13.3,  y = 36.35, shape = 21, size = 2.35, fill = "#CC625F", colour = "#000000", stroke = 0.55) +
    annotate("text",  x = -12.45, y = 36.35, label = "\u22650.80", hjust = 0, vjust = 0.5, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("point", x = -8.9,   y = 36.35, shape = 23, size = 1.45, fill = "#80B1D2", colour = "#748EBB", stroke = 0.38) +
    annotate("text",  x = -8.25,  y = 36.35, label = "TWAS only", hjust = 0, vjust = 0.5, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("point", x = -2.8,   y = 36.35, shape = 4,  size = 1.00, colour = "#64748B", stroke = 0.45) +
    annotate("text",  x = -2.20,  y = 36.35, label = "NA", hjust = 0, vjust = 0.5, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    geom_segment(data = rows_dt, aes(x = 0.6, xend = 8.4, y = y, yend = y), colour = "#F1F5F9", linewidth = 0.25) +
    geom_segment(data = rows_dt, aes(x = 9.05, xend = 16.85, y = y, yend = y), colour = "#F1F5F9", linewidth = 0.25) +
    geom_segment(data = col_meta, aes(x = x, xend = x, y = 0.6, yend = n_rows + 0.4), colour = "#F1F5F9", linewidth = 0.22) +
    geom_hline(yintercept = grps[r1 < n_rows]$ymin, colour = "#CBD5E1", linewidth = 0.28) +
    annotate("segment", x = c(8.725, 17.15), xend = c(8.725, 17.15), y = 0.25, yend = n_rows + 2.80,
             linetype = "solid", colour = "#000000", linewidth = 0.34) +
    geom_text(data = grps, aes(x = x_left_cat + 0.32, y = ymid, label = cat),
              hjust = 0, vjust = 0.5, size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 1.05) +
    geom_text(data = rows_dt, aes(x = -0.25, y = y, label = label,
              fontface = ifelse(Trait %in% c("striploin","fat_coverage_rate","cattlehide_weight","average_daily_gain","spleenweight","hind_leg_circumference","lungweight","marbling","boneweight","knuckle"), "bold", "plain")),
              hjust = 1, vjust = 0.5, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    geom_point(data = cells[is_na_cell & !is_twas], aes(x = x, y = y), shape = 4, size = 0.90,
               colour = "#94A3B8", stroke = 0.42) +
    geom_point(data = cells[max_h4 >= 0.25 & (pass80 | !is_twas)], aes(x = x, y = y, size = max_h4, fill = fill_col,
               colour = ifelse(pass80, "#000000", "#94A3B8"), stroke = ifelse(pass80, 0.52, 0.20)), shape = 21) +
    geom_point(data = cells[!pass80 & is_twas], aes(x = x, y = y), shape = 23, size = 1.45,
               fill = "#80B1D2", colour = "#000000", stroke = 0.42) +
    geom_rect(data = bar_rects, aes(xmin = xmin, xmax = xmax, ymin = y - 0.30, ymax = y + 0.30, fill = fill),
              colour = NA) +
    geom_text(data = bars[tot_bar > 0], aes(x = scale_cnt(tot_bar) + 0.25, y = y, label = tot_bar),
              hjust = 0, vjust = 0.5, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("segment", x = x_bar0, xend = scale_cnt(20), y = 0.25, yend = 0.25, colour = "#000000", linewidth = 0.32) +
    annotate("segment", x = x_bar0, xend = x_bar0, y = 0.25, yend = n_rows + 0.45, colour = "#000000", linewidth = 0.32) +
    geom_segment(data = axis_ticks_dt, aes(x = tx, xend = tx, y = 0.25, yend = -0.10), colour = "#000000", linewidth = 0.28) +
    geom_text(data = axis_ticks_dt, aes(x = tx, y = -0.35, label = tick_val), vjust = 1, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("text", x = x_bar0 + 0.5 * x_barw, y = -1.78, label = "Colocalized associations (n)", size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    geom_rect(data = tis_strip, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill), colour = "white", linewidth = 0.25) +
    geom_text(data = tis_strip, aes(x = 0.5 * (xmin + xmax), y = 0.5 * (ymin + ymax), label = lbl),
              size = 5.45 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    geom_rect(data = mod_strip, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill), colour = "#FFFFFF", linewidth = 0.20) +
    geom_text(data = col_meta, aes(x = x, y = n_rows + 3.05, label = col_lbl), angle = 55, hjust = 0, vjust = 0,
              size = 5.15 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    annotate("rect", xmin = x_bar0 + 0.35, xmax = x_bar0 + 1.25, ymin = n_rows + 0.65, ymax = n_rows + 1.40, fill = "#80B1D2", colour = NA) +
    annotate("text", x = x_bar0 + 1.50, y = n_rows + 1.02, label = "Other phenotypes", hjust = 0, size = 5.30 / .pt, family = "Arial", fontface = "bold", colour = "#000000") +
    annotate("rect", xmin = x_bar0 + 0.35, xmax = x_bar0 + 1.25, ymin = n_rows + 1.85, ymax = n_rows + 2.60, fill = "#F18072", colour = NA) +
    annotate("text", x = x_bar0 + 1.50, y = n_rows + 2.22, label = "Expression (eQTL)", hjust = 0, size = 5.30 / .pt, family = "Arial", fontface = "bold", colour = "#000000") +
    scale_fill_identity() +
    scale_colour_identity() +
    scale_size_area(max_size = 2.30, limits = c(0.15, 1.0), guide = "none") +
    scale_x_continuous(limits = c(x_left_cat - 0.1, x_bar0 + x_barw + 3.45), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-2.3, n_rows + 8.0), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void(base_family = "Arial") +
    theme(panel.background = element_blank(), plot.background = element_blank(),
          plot.margin = margin(0.6, 0.6, 0.4, 0.4, "mm"))
}

save_panel_pdf("Fig2e", 119.7, 112.6, function() {
  print(make_panel_d(), newpage = FALSE)
})
