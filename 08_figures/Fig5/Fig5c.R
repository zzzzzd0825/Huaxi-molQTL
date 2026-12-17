#!/usr/bin/env Rscript
# Figure 5c: ColocBoost 10-trait colocalization matrix at LAP3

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

pleio <- read_tsv_fast(file.path(LAP3_BASE, "figures", "LAP3_standalone_clean_v2",
                                 "SourceData_Panel02A_10GWAS_Pleiotropy_ColocBoost.tsv"))
trait_name_map <- c(
  "spleenweight"       = "Spleen weight",
  "heartweight"        = "Heart weight",
  "liverweight"        = "Liver weight*",
  "headweight"         = "Head weight",
  "knuckle"            = "Knuckle",
  "boneweight"         = "Bone weight",
  "hind_shin"          = "Hind shin",
  "Biceps.brachii"     = "Biceps brachii",
  "hind_leg_length"    = "Hind leg length",
  "average_daily_gain" = "Average daily gain"
)
col_k5c <- c("in_sQTL_CoS", "in_stQTL_CoS", "in_eQTL_CoS", "in_isoQTL_CoS", "in_Exon6_CoS", "in_Exon2_CoS")
col_l5c <- c("sQTL", "stQTL", "eQTL", "isoQTL", "Exon 6 exonQTL", "Exon 2 exonQTL", "Confidence sets")

cat_spec_5c <- list(
  list("offal_byproduct", "Organ\nweights", "#FCE8E6", "#B91C1C"),
  list("retail_cuts",     "Carcass\ncuts",  "#E6F4EA", "#15803D"),
  list("growth_carcass",  "Growth &\nsize", "#E8F0FE", "#1D4ED8")
)

build_5c_pleio <- function() {
  x_cols <- seq(0.85, 6.95, length.out = 6)
  x_sum  <- 8.30
  y_cur <- 10.6
  row_dt <- list(); mod_dt <- list(); dot_dt <- list()
  for (gi in seq_along(cat_spec_5c)) {
    cs <- cat_spec_5c[[gi]]
    sub <- pleio[category == cs[[1]]]
    n_it <- nrow(sub)
    y_top_m <- y_cur + 0.45
    y_bot_m <- y_cur - (n_it - 1) - 0.45
    mod_dt[[gi]] <- data.table(
      name = cs[[2]], fill_bg = cs[[3]], col_fg = cs[[4]],
      ymin = y_bot_m, ymax = y_top_m, ymid = 0.5 * (y_top_m + y_bot_m)
    )
    for (ii in seq_len(n_it)) {
      r <- sub[ii]
      yy <- y_cur - (ii - 1)
      tr_nm <- if (r$trait %in% names(trait_name_map)) trait_name_map[[r$trait]] else as.character(r$label)
      tcol_a <- if (r$trait %in% names(tr10_col_map)) tr10_col_map[[r$trait]] else COL_SLATE
      row_dt[[length(row_dt) + 1L]] <- data.table(trait = tr_nm, y = yy, a_col = tcol_a)
      for (ci in 1:6) {
        st <- if (toupper(as.character(r[[col_k5c[ci]]])) == "TRUE") 2L else 0L
        dot_dt[[length(dot_dt) + 1L]] <- data.table(x = x_cols[ci], y = yy, state = st)
      }
      st7 <- if (as.integer(r$n_CoS_records) >= 2L) 2L else 1L
      dot_dt[[length(dot_dt) + 1L]] <- data.table(x = x_sum, y = yy, state = st7)
    }
    y_cur <- y_bot_m - 0.85
  }
  rows <- rbindlist(row_dt); mods <- rbindlist(mod_dt); dots <- rbindlist(dot_dt)
  cols_hdr <- data.table(x = c(x_cols, x_sum), lbl = col_l5c)

  brace_list <- list()
  for (mi in seq_len(nrow(mods))) {
    ym0 <- mods$ymin[mi] + 0.12; ym1 <- mods$ymax[mi] - 0.12; ymd <- mods$ymid[mi]
    brace_list[[mi]] <- data.table(
      id = mi,
      x = c(-4.70, -4.85, -4.85, -5.00, -4.85, -4.85, -4.70),
      y = c(ym0, ym0, ymd - 0.10, ymd, ymd + 0.10, ym1, ym1),
      col = mods$col_fg[mi]
    )
  }
  braces <- rbindlist(brace_list)

  dots[, `:=`(
    fill_c = ifelse(state == 2L, COL_BLK, ifelse(state == 1L, "#94A3B8", "#FFFFFF")),
    ring_c = ifelse(state == 2L, COL_BLK, ifelse(state == 1L, COL_BLK, "#94A3B8"))
  )]

  leg_pts <- data.table(
    x = c(-5.2, 0.8, 4.4),
    y = c(-0.35, -0.35, -0.35),
    lbl = c("In set / \u22652 sets", "1 set", "Not in set"),
    fill_c = c(COL_BLK, "#94A3B8", "#FFFFFF"),
    ring_c = c(COL_BLK, COL_BLK, "#94A3B8")
  )

  ggplot() +
    geom_rect(data = mods, aes(xmin = 0.45, xmax = 9.05, ymin = ymin, ymax = ymax, fill = fill_bg), colour = NA) +
    annotate("rect", xmin = 7.35, xmax = 7.72, ymin = 0.3, ymax = 11.2, fill = "#FFFFFF", colour = NA) +
    annotate("segment", x = 7.535, xend = 7.535, y = 0.4, yend = 11.1, colour = COL_MUTE, linewidth = 0.40) +
    geom_path(data = braces, aes(x = x, y = y, group = id, colour = col), linewidth = 0.45) +
    geom_text(data = mods, aes(x = -5.12, y = ymid, label = name),
              colour = COL_BLK, hjust = 1, vjust = 0.5, lineheight = 0.92, size = 5.30 / .pt, fontface = "bold", family = "Arial") +
    geom_point(data = rows, aes(x = 0.05, y = y, fill = a_col), shape = 23, size = 1.60, colour = COL_BLK, stroke = 0.35) +
    geom_text(data = rows, aes(x = -0.32, y = y, label = trait),
              hjust = 1, vjust = 0.5, size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = COL_BLK) +
    geom_point(data = dots, aes(x = x, y = y, fill = fill_c, colour = ring_c),
               shape = 21, size = 2.35, stroke = 0.52) +
    geom_text(data = cols_hdr, aes(x = x - 0.06, y = 11.35, label = lbl),
              angle = 45, hjust = 0, vjust = 0, size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = COL_BLK) +
    geom_point(data = leg_pts, aes(x = x, y = y, fill = fill_c, colour = ring_c),
               shape = 21, size = 2.00, stroke = 0.48) +
    geom_text(data = leg_pts, aes(x = x + 0.36, y = y, label = lbl),
              hjust = 0, vjust = 0.5, size = 5.30 / .pt, family = "Arial", colour = COL_BLK) +
    scale_fill_identity() + scale_colour_identity() +
    coord_cartesian(xlim = c(-7.5, 11.2), ylim = c(-0.90, 15.8), expand = FALSE, clip = "off") +
    theme_void(base_family = "Arial") +
    theme(plot.margin = margin(0.4, 0.8, 0.2, 0.4, "mm"))
}
p5c_pleio <- build_5c_pleio()

save_panel_pdf("Fig5c", 79.8, 38.5, function() {
  print(p5c_pleio, newpage = FALSE)
})
