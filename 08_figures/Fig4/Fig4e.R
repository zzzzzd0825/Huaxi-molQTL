#!/usr/bin/env Rscript
# Figure 4e: Sequential GRM-REML conditional models at SMDT1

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

grm_rows  <- read_tsv_fast(file.path(OUT_ROOT, "figure_data/fig1_architecture", "inputs", "Fig5d_SMDT1_three_model_effects.tsv"))

st_ord <- c("Base model", "+ expression", "+ expression + eQTL lead")
st_lbl <- c("1. GRM", "2. + Expression", "3. + eQTL")
dt_d <- copy(grm_rows[tissue %in% c("muscle", "liver") & model_step %in% st_ord])
dt_d[, `:=`(
  idx = fifelse(tissue == "muscle", 2.02, 1.00),
  off = fifelse(model_step == "Base model", 0.21, fifelse(model_step == "+ expression", 0.0, -0.21)),
  step_f = factor(model_step, levels = st_ord, labels = st_lbl),
  b = as.numeric(beta), lo = as.numeric(CI_low), hi = as.numeric(CI_high), pv = as.numeric(p)
)]
dt_d[, yy := idx + off]
dt_d_lbl <- dt_d[model_step == "+ expression + eQTL lead"]
dt_d_lbl[, ltxt := fifelse(tissue == "muscle",
                           sprintf("\u2212%.2f (P = %s)", abs(b), fmt_sci_p(pv)),
                           sprintf("\u2212%.2f (P = %.2f)", abs(b), pv))]
dt_d_lbl[, lx := fifelse(tissue == "muscle", -3.98, -4.12)]
dt_d_lbl[, ly := fifelse(tissue == "muscle", 1.44, 0.46)]
dt_d_lbl[, hj := 0.0]
dt_d_lbl[, vj := fifelse(tissue == "muscle", 0.0, 0.5)]

pd <- ggplot(dt_d, aes(y = yy, colour = step_f)) +
  annotate("rect", xmin = -4.35, xmax = 1.45, ymin = 1.38, ymax = 2.45, fill = "#F8FAFC") +
  geom_vline(xintercept = 0, colour = "#64748B", linewidth = 0.34) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.70) +
  geom_point(aes(x = b), size = 1.60) +
  geom_text(data = dt_d_lbl, aes(x = lx, y = ly, label = ltxt, hjust = hj, vjust = vj),
            colour = "#000000", size = 5.35 / .pt, fontface = "bold", family = "Arial", show.legend = FALSE) +
  scale_colour_manual(values = c("1. GRM" = "#748EBB", "2. + Expression" = "#5F9856", "3. + eQTL" = "#CC625F"), name = NULL) +
  scale_y_continuous(breaks = c(1.00, 2.02), labels = c("Liver", "Muscle"), expand = c(0, 0)) +
  scale_x_continuous(breaks = c(-4, -3, -2, -1, 0, 1), labels = fmt_minus(c("-4", "-3", "-2", "-1", "0", "1")),
                     limits = c(-4.35, 1.45), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0.28, 2.55), clip = "off") +
  labs(x = "A-allele \u03b2 (alternative 5' site %)", y = NULL) +
  guides(colour = guide_legend(nrow = 1)) +
  theme_f4(5.9) +
  theme(legend.position = "top",
        legend.justification = c(1, 0.5),
        legend.key.size = unit(1.45, "mm"), legend.key.width = unit(1.7, "mm"),
        legend.text = element_text(size = 5.20, face = "bold", colour = "#000000", margin = margin(l = 1.4, r = 1.8, unit = "pt")),
        legend.margin = margin(b = -1.2, unit = "mm"),
        axis.text.y = element_text(size = 5.45, face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.40, colour = "#000000"),
        axis.title.x = element_text(size = 5.55, colour = "#000000"),
        plot.margin = margin(0.6, 0.7, 0.4, 0.4, "mm"))

save_panel_pdf("Fig4e", 40.6, 53.8, function() {
  print(pd, newpage = FALSE)
})
