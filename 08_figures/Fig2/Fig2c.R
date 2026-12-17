#!/usr/bin/env Rscript
# Figure 2c: Leave-one-modality-out net signal change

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

loo_rows <- read_tsv_fast(file.path(PAL_DIR, "base_Fig2_h_1.tsv"))

make_panel_b_bot <- function() {
  dt_b2 <- dcast(loo_rows[omitted %in% QLEV], tissue + omitted ~ ifelse(grepl("Lost", class), "lost", "gain"), value.var = "signals")
  dt_b2[, net := -as.numeric(lost) + as.numeric(gain)]
  dt_b2[, tis_lbl := factor(ifelse(tolower(tissue) == "liver", "Liver", "Muscle"), levels = c("Muscle", "Liver"))]
  dt_b2[, qtl_f := factor(norm_qtl(omitted), levels = rev(norm_qtl(QLEV)))]

  ggplot(dt_b2, aes(x = net, y = qtl_f, fill = tis_lbl)) +
    geom_vline(xintercept = 0, colour = "#000000", linewidth = 0.36) +
    geom_col(position = position_dodge(width = 0.76), width = 0.68, colour = NA, linewidth = 0) +
    scale_fill_manual(values = c(Liver = "#F18072", Muscle = "#80B1D2"), guide = "none") +
    scale_x_continuous(limits = c(-1600, 0), breaks = c(-1600, -800, 0), labels = c("\u22121,600", "\u2212800", "0"), expand = c(0.01, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = "Net signal change (one omitted)", y = NULL) +
    theme_f2() +
    theme(axis.text.y  = element_text(size = 5.35, face = "bold", colour = "#000000"),
          axis.text.x  = element_text(size = 5.30, colour = "#000000"),
          axis.title.x = element_text(size = 5.45, colour = "#000000"),
          plot.margin  = margin(0.4, 1.8, 0.4, 0.4, "mm"))
}

save_panel_pdf("Fig2c", 54.2, 32.1, function() {
  print(make_panel_b_bot(), newpage = FALSE)
})
