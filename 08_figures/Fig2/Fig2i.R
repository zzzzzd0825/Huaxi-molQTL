#!/usr/bin/env Rscript
# Figure 2i: Four-step locus-level GRM-REML conditional models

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

ind_rows <- read_tsv_fast(file.path(OUT_ROOT, "locus_lmm/mprip_ghitm", "individual_models.tsv"))

make_panel_g_forest <- function() {
  targets_f <- data.frame(
    cid  = c("C0045", "C0046", "C0017", "C0044"),
    tlbl = c("MPRIP junction 1\nMuscle sQTL (Striploin)\nPP.H4 = 0.974",
             "MPRIP junction 2\nMuscle sQTL (Striploin)\nPP.H4 = 0.942",
             "GHITM exon (Liver)\nexonQTL (Fat coverage)\nPP.H4 = 0.917",
             "GID4 isoform\nMuscle isoQTL (Striploin)\nPP.H4 = 0.822"),
    idx  = 4:1,
    stringsAsFactors = FALSE
  )
  steps_f <- data.frame(
    model = c("baseline_GRM", "expression_GRM", "genetic_conditioning_GRM", "expression_genetic_conditioning_GRM"),
    mlbl  = c("1. Unadjusted GRM", "2. + Gene expression", "3. + Same-gene leads", "4. + Expr. & gene leads"),
    mcol  = c("#748EBB", "#5F9856", "#F9B063", "#CC625F"),
    off   = c(0.24, 0.08, -0.08, -0.24),
    stringsAsFactors = FALSE
  )
  dt_f4 <- merge(ind_rows[tolower(is_nominal_lead) %in% c("true", "1") & comparison_id %in% targets_f$cid],
                 targets_f, by.x = "comparison_id", by.y = "cid")
  dt_f4 <- merge(dt_f4, steps_f, by = "model")
  dt_f4[, `:=`(yy = idx + off * 1.15, b = as.numeric(beta), lo = as.numeric(ci_low), hi = as.numeric(ci_high), pv = as.numeric(p))]
  dt_f4[, mlbl := factor(mlbl, levels = steps_f$mlbl)]
  dt_f4_lbl <- dt_f4[model == "expression_genetic_conditioning_GRM"]
  dt_f4_lbl[, txt := sub("^-", "\u2212", ifelse(pv < 0.005, sprintf("%+.2f (P = %.1e)", b, pv), sprintf("%+.2f (P = %.2g)", b, pv)))]
  dt_f4_lbl[, tx := ifelse(comparison_id == "C0044", 0.14, ifelse(b >= 0, hi + 0.07, lo - 0.07))]
  dt_f4_lbl[, hj := ifelse(comparison_id == "C0044", 0, ifelse(b >= 0, 0, 1))]

  ggplot(dt_f4, aes(y = yy, colour = mlbl)) +
    annotate("rect", xmin = -2.92, xmax = 2.95, ymin = 3.55, ymax = 4.45, fill = "#F8FAFC") +
    annotate("rect", xmin = -2.92, xmax = 2.95, ymin = 1.55, ymax = 2.45, fill = "#F8FAFC") +
    geom_vline(xintercept = 0, linetype = "solid", colour = "#64748B", linewidth = 0.36) +
    geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.68) +
    geom_point(aes(x = b), size = 1.55) +
    geom_text(data = dt_f4_lbl, aes(x = tx, y = yy, label = txt, hjust = hj),
              colour = "#000000", size = 5.25 / .pt, fontface = "bold", family = "Arial", show.legend = FALSE) +
    scale_colour_manual(values = setNames(steps_f$mcol, steps_f$mlbl), name = NULL) +
    scale_y_continuous(breaks = targets_f$idx, labels = targets_f$tlbl, limits = c(0.45, 4.55)) +
    scale_x_continuous(limits = c(-2.92, 2.95), breaks = c(-2.0, -1.0, 0, 1.0, 2.0),
                       labels = c("\u22122", "\u22121", "0", "1", "2"), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = "Genotype effect \u03b2 (SD, 95% CI)", y = NULL) +
    guides(colour = guide_legend(ncol = 1)) +
    theme_f2() +
    theme(legend.position        = "inside",
          legend.position.inside = c(0.988, 0.50),
          legend.justification   = c(1, 0.5),
          legend.background      = element_rect(fill = "#FFFFFF", colour = "#CBD5E1", linewidth = 0.25),
          legend.margin          = margin(0.6, 0.8, 0.6, 0.6, "mm"),
          legend.key.width       = unit(1.5, "mm"),
          legend.key.height      = unit(2.20, "mm"),
          legend.text            = element_text(size = 5.20, family = "Arial", face = "bold", colour = "#000000",
                                                margin = margin(l = 0.6, unit = "mm")),
          axis.text.y            = element_text(size = 5.20, face = "bold", lineheight = 0.96, colour = "#000000",
                                                margin = margin(r = 1.2, unit = "pt")),
          axis.text.x            = element_text(size = 5.30, colour = "#000000"),
          axis.title.x           = element_text(size = 5.45, colour = "#000000"),
          plot.margin            = margin(0.8, 1.2, 0.6, 0.4, "mm"))
}

save_panel_pdf("Fig2i", 75.4, 63.7, function() {
  print(make_panel_g_forest(), newpage = FALSE)
})
