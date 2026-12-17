#!/usr/bin/env Rscript
# Figure 2h: Twelve representative loci across five colocalization methods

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

evs             <- read_tsv_fast(file.path(OUT_ROOT, "colocalization", "figure_data/statistics", "GWAS_events.tsv"))
fevs            <- read_tsv_fast(file.path(OUT_ROOT, "colocalization", "figure_data/statistics", "GWAS_feature_events.tsv"))
cb_map <- merge(unique(fevs[, .(event_id, region_id, feature_id, tissue, trait)]),
                evs[, .(event_id, cos_npc = suppressWarnings(as.numeric(cos_npc)))],
                by = "event_id", all.x = TRUE)
cb_best_exact <- cb_map[, .(cb_npc = max(cos_npc, na.rm = TRUE)), by = .(region_id, feature_id, tissue, trait)]
s10d <- load_fig2_s10d()

make_panel_f_matrix <- function() {
  cand_meta <- data.table(
    cid        = c("C006067", "C042027", "C048351", "C048352", "C020999", "C031453", "C019556", "C022039", "C010817", "C043405", "C010133", "C010509"),
    gsym       = c("MPRIP", "GHITM", "MRPL47", "ACTL6A", "NSUN5", "LAP3", "SMDT1", "STYXL1", "TECR", "COQ3", "SLC39A11", "GID4"),
    tissue     = c("muscle", "liver", "liver", "liver", "muscle", "muscle", "muscle", "muscle", "muscle", "liver", "muscle", "muscle"),
    qtl_c      = c("sQTL", "exonQTL", "apaQTL", "apaQTL", "sQTL", "sQTL", "sQTL", "isoQTL", "isoQTL", "isoQTL", "isoQTL", "isoQTL"),
    trait      = c("striploin", "fat_coverage_rate", "cattlehide_weight", "cattlehide_weight", "average_daily_gain",
                   "spleenweight", "hind_leg_circumference", "average_daily_gain", "lungweight",
                   "average_daily_gain", "marbling", "striploin"),
    mech_grp   = c("Distinct from\nexpression", "Distinct from\nexpression", "Distinct from\nexpression", "Distinct from\nexpression",
                   "Alternative\nsplicing", "Alternative\nsplicing", "Alternative\nsplicing",
                   "Shared with\nexpression", "Shared with\nexpression", "Shared with\nexpression", "Shared with\nexpression", "Shared with\nexpression"),
    mech_col   = c("#C4E3CC", "#C4E3CC", "#C4E3CC", "#C4E3CC",
                   "#BCB9D8", "#BCB9D8", "#BCB9D8",
                   "#CCE1DE", "#CCE1DE", "#CCE1DE", "#CCE1DE", "#CCE1DE"),
    cond_cls   = c("Independent", "Independent", "Independent", "Independent",
                   "Lower stability", "Lower stability", "Independent",
                   "Tracks expression", "Tracks expression", "Tracks expression", "Tracks expression", "Tracks expression")
  )
  cand_meta[, y := rev(seq_len(.N))]
  cand_meta[, row_lbl := sprintf("%s | %s %s | %s", gsym, ifelse(tissue == "liver", "Liver", "Muscle"), qtl_c, pretty_trait_full(trait))]

  s10_loc <- s10d[comparison_id %in% cand_meta$cid, .(
    cid        = comparison_id,
    region_id  = region_id,
    feature_id = feature_id,
    h4         = h4,
    notE       = m_notE,
    gae        = m_gae,
    hypr       = hypr
  )]
  cand_dt <- merge(cand_meta, s10_loc, by = "cid", all.x = TRUE)
  stopifnot(nrow(cand_dt) == 12L, !any(is.na(cand_dt$h4)))
  cand_dt <- merge(cand_dt, cb_best_exact, by = c("region_id", "feature_id", "tissue", "trait"), all.x = TRUE)
  cand_dt[is.na(cb_npc), cb_npc := 0]
  setorder(cand_dt, -y)

  prob_cols <- c("Pairwise PP.H4", "moloc GA+GA.E", "moloc GAE", "HyPrColoc", "ColocBoost")
  long_p <- rbindlist(list(
    cand_dt[, .(y, meth = "Pairwise PP.H4", val = h4,     is_ind = FALSE)],
    cand_dt[, .(y, meth = "moloc GA+GA.E",  val = notE,   is_ind = TRUE)],
    cand_dt[, .(y, meth = "moloc GAE",      val = gae,    is_ind = FALSE)],
    cand_dt[, .(y, meth = "HyPrColoc",      val = hypr,   is_ind = y >= 9)],
    cand_dt[, .(y, meth = "ColocBoost",     val = cb_npc, is_ind = y == 12)]
  ))
  all_cols <- c(prob_cols, "Conditioned effect")
  long_p[, x := match(meth, all_cols)]
  long_p[, pass80 := val >= 0.80]
  long_p[, fill_col := fifelse(
    is_ind,
    scales::col_numeric(c("#F8FAFC", "#C4E3CC", "#5F9856"), domain = c(0, 1))(pmin(1, pmax(0, val))),
    scales::col_numeric(c("#F8FAFC", "#CCE1DE", "#748EBB"), domain = c(0, 1))(pmin(1, pmax(0, val)))
  )]

  ex_dt <- cand_dt[, .(y, x = 6, cond_cls)]
  ex_dt[, cond_fill := fifelse(cond_cls == "Independent", "#5F9856",
                               fifelse(cond_cls == "Lower stability", "#8D5FA3", "#E9D6CA"))]
  ex_dt[, cond_stroke := fifelse(cond_cls == "Tracks expression", 0.35, 0.48)]
  ex_dt[, cond_col := fifelse(cond_cls == "Tracks expression", "#64748B", "#000000")]

  grps <- cand_dt[, .(ymin = min(y) - 0.44, ymax = max(y) + 0.44,
                      ymid = 0.5 * (min(y) + max(y)), col = mech_col[1]), by = mech_grp]
  left_pad <- -17.6
  col_df <- data.frame(x = 1:6, label = all_cols, stringsAsFactors = FALSE)

  ggplot() +
    geom_rect(data = grps, aes(xmin = left_pad, xmax = 0.38, ymin = ymin, ymax = ymax, fill = col), alpha = 0.44, colour = NA) +
    geom_segment(data = cand_dt, aes(x = 0.55, xend = 6.35, y = y, yend = y), colour = "#F1F5F9", linewidth = 0.32) +
    geom_segment(data = col_df, aes(x = x, xend = x, y = 0.65, yend = 12.35), colour = "#F1F5F9", linewidth = 0.25) +
    geom_hline(yintercept = c(5.5, 8.5), linetype = "solid", colour = "#64748B", linewidth = 0.36) +
    annotate("segment", x = 5.5, xend = 5.5, y = 0.48, yend = 12.42, colour = "#000000", linewidth = 0.34) +
    geom_text(data = grps, aes(x = left_pad + 0.22, y = ymid, label = mech_grp),
              hjust = 0, vjust = 0.5, size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 1.05) +
    geom_text(data = cand_dt, aes(x = -0.15, y = y, label = row_lbl,
              fontface = ifelse(gsym %in% c("MPRIP","GHITM","LAP3","SMDT1","NSUN5"), "bold", "plain")),
              hjust = 1, vjust = 0.5, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    geom_point(data = long_p[val >= 0.08], aes(x = x, y = y, size = val, fill = fill_col,
               colour = ifelse(pass80, "#000000", "#64748B"), stroke = ifelse(pass80, 0.58, 0.24)), shape = 21) +
    geom_point(data = ex_dt, aes(x = x, y = y, fill = cond_fill, colour = cond_col, stroke = cond_stroke),
               shape = 21, size = 2.25) +
    geom_text(data = col_df, aes(x = x, y = 12.60, label = label), angle = 42, hjust = 0, vjust = 0,
              size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    annotate("text",  x = -17.4,  y = 14.75, label = "Posterior:", hjust = 0, size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    annotate("point", x = -14.5,  y = 14.75, shape = 21, size = 1.15, fill = "#E2E8F0", colour = "#64748B", stroke = 0.25) +
    annotate("text",  x = -14.05, y = 14.75, label = "0.25", hjust = 0, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("point", x = -12.3,  y = 14.75, shape = 21, size = 1.85, fill = "#94A3B8", colour = "#64748B", stroke = 0.25) +
    annotate("text",  x = -11.85, y = 14.75, label = "0.50", hjust = 0, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("point", x = -9.95,  y = 14.75, shape = 21, size = 2.35, fill = "#748EBB", colour = "#000000", stroke = 0.58) +
    annotate("text",  x = -9.45,  y = 14.75, label = "\u22650.80 (shared)", hjust = 0, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("point", x = -4.75,  y = 14.75, shape = 21, size = 2.35, fill = "#5F9856", colour = "#000000", stroke = 0.58) +
    annotate("text",  x = -4.25,  y = 14.75, label = "\u22650.80 (GA+GA.E)", hjust = 0, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("text",  x = -17.4,  y = 13.20, label = "Conditioned:", hjust = 0, size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
    annotate("point", x = -13.75, y = 13.20, shape = 21, size = 2.00, fill = "#5F9856", colour = "#000000", stroke = 0.45) +
    annotate("text",  x = -13.30, y = 13.20, label = "Independent", hjust = 0, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("point", x = -9.65,  y = 13.20, shape = 21, size = 2.00, fill = "#8D5FA3", colour = "#000000", stroke = 0.45) +
    annotate("text",  x = -9.20,  y = 13.20, label = "Lower stability", hjust = 0, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    annotate("point", x = -4.65,  y = 13.20, shape = 21, size = 2.00, fill = "#E9D6CA", colour = "#64748B", stroke = 0.35) +
    annotate("text",  x = -4.20,  y = 13.20, label = "Tracks expression", hjust = 0, size = 5.25 / .pt, family = "Arial", colour = "#000000") +
    scale_fill_identity() +
    scale_colour_identity() +
    scale_size_area(max_size = 3.00, limits = c(0, 1), guide = "none") +
    scale_x_continuous(limits = c(left_pad - 0.1, 9.25), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.40, 16.80), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void(base_family = "Arial") +
    theme(panel.background = element_blank(), plot.background = element_blank(),
          plot.margin = margin(0.6, 0.6, 0.4, 0.4, "mm"))
}

save_panel_pdf("Fig2h", 103.4, 63.7, function() {
  print(make_panel_f_matrix(), newpage = FALSE)
})
