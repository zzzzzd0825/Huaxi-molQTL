#!/usr/bin/env Rscript
# Figure S1h: Muscle 5-kb Hi-C loop anchor enrichment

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
source(file.path(COMMON_DIR, "supp_common.R"))

hic_rows <- read_tsv_fast(file.path(OUT_ROOT, "epigenomics/abc", "results_muscle_hic", "qtl_lead_loop_anchor_enrichment.tsv"))
dt_hi <- copy(hic_rows)
dt_hi[, q_lbl := map_qdisp(QTL)]
dt_hi[, q_ord := match(q_lbl, map_qdisp(QLEV))]
setorder(dt_hi, q_ord)
dt_hi[, `:=`(idx = .N:1, orv = as.numeric(OR), pv = as.numeric(empirical_P),
             col = ifelse(QTL %in% names(QCOL), QCOL[QTL], ifelse(q_lbl %in% names(QCOL), QCOL[q_lbl], "#748EBB")),
             p_txt = ifelse(as.numeric(empirical_P) <= 1.01e-4,
                            sprintf("OR = %.2f (P \u2264 1.0e-4)", as.numeric(OR)),
                            sprintf("OR = %.2f (P = %.2f)", as.numeric(OR), as.numeric(empirical_P))))]
p_s1h <- ggplot(dt_hi, aes(x = orv, y = factor(idx, levels = rev(dt_hi$idx)), fill = col)) +
  geom_vline(xintercept = 1.0, colour = "#64748B", linewidth = 0.36) +
  geom_col(width = 0.56, colour = NA) +
  geom_text(aes(label = p_txt), hjust = -0.05, size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_identity() +
  scale_y_discrete(breaks = as.character(dt_hi$idx), labels = dt_hi$q_lbl) +
  coord_cartesian(xlim = c(0, 2.55)) +
  scale_x_continuous(breaks = c(0, 0.5, 1.0, 1.5), expand = c(0, 0)) +
  labs(x = "Odds ratio in skeletal muscle 5 kb Hi-C loop anchors", y = NULL) +
  theme_supp() +
  theme(axis.text.y = element_text(size = 5.6, face = "bold", colour = "#000000"),
        axis.title.x = element_text(size = 5.8, colour = "#000000"),
        plot.margin = margin(1.0, 1.4, 0.8, 1.0, "mm"))

save_panel_pdf("FigS1h", 131.8, 37.1, function() {
  print(p_s1h, newpage = FALSE)
})
