#!/usr/bin/env Rscript
# Figure 3j: Three-step sequential GRM-REML conditional models at ACTL6A and MRPL47

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig3_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig3",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig3")
  )) {
    if (file.exists(file.path(cand, "Fig3_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig3 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig3_common.R"))

s14_rows <- load_xlsx_subtable("Table S10", "Table S10a")

t_grm <- data.table(
  gene = c("ACTL6A", "MRPL47", "MRPL47"),
  tissue = c("liver", "liver", "muscle"),
  variant_id = c("chr1:87515605", "chr1:87516548", "chr1:87539472"),
  idx = c(3, 2, 1),
  tlbl = c("ACTL6A Liver apaQTL\nrs42676853 (0.857)",
           "MRPL47 Liver apaQTL\nrs208089878 (0.808)",
           "MRPL47 Muscle sQTL\nrs210003967 (0.843)")
)
h_steps <- data.table(
  model = c("Covariates + GRM", "Covariates + coverage + GRM", "+ total expression", "+ eQTL lead(s)"),
  step  = c("1. GRM", "1. GRM", "2. + Expression", "3. + eQTL"),
  off   = c(0.23, 0.23, 0.00, -0.23)
)
dt_grm <- merge(s14_rows, t_grm, by = c("gene", "tissue", "variant_id"))
dt_grm <- merge(dt_grm, h_steps, by = "model")
dt_grm[, `:=`(z = as.numeric(beta) / pmax(as.numeric(se), 1e-12), pv = as.numeric(p), yy = idx + off)]
dt_grm[, step_f := factor(step, levels = c("1. GRM", "2. + Expression", "3. + eQTL"))]
dt_grm_lbl <- dt_grm[step == "3. + eQTL"]
p_grm_for <- ggplot(dt_grm, aes(y = yy, colour = step_f)) +
  annotate("rect", xmin = -0.5, xmax = 13.8, ymin = 2.55, ymax = 3.45, fill = "#F8FAFC") +
  annotate("rect", xmin = -0.5, xmax = 13.8, ymin = 0.55, ymax = 1.45, fill = "#F8FAFC") +
  geom_vline(xintercept = 0, linetype = "solid", colour = "#64748B", linewidth = 0.34) +
  geom_linerange(aes(xmin = z - 1.96, xmax = z + 1.96), linewidth = 0.64) +
  geom_point(aes(x = z), size = 1.40) +
  geom_text(data = dt_grm_lbl, aes(x = z + 2.25, y = yy, label = sprintf("P = %.1e", pv)),
            colour = "#000000", hjust = 0, size = 5.35 / .pt, fontface = "bold", family = "Arial", show.legend = FALSE) +
  scale_colour_manual(values = c("1. GRM" = "#748EBB", "2. + Expression" = "#5F9856", "3. + eQTL" = "#CC625F"), name = NULL) +
  scale_y_continuous(breaks = t_grm$idx, labels = t_grm$tlbl, expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0, 3, 6, 9, 12), expand = c(0, 0)) +
  coord_cartesian(xlim = c(-0.5, 13.8), ylim = c(0.45, 3.60), clip = "off") +
  labs(x = "Standardized Z (\u03b2/SE \u00b1 1.96)", y = NULL) +
  guides(colour = guide_legend(nrow = 1)) +
  theme_f3() +
  theme(legend.position = "top",
        legend.key.size = unit(1.75, "mm"), legend.key.height = unit(2.1, "mm"),
        legend.margin = margin(0, 0, -1.0, 0, "mm"),
        legend.text = element_text(size = 5.25, family = "Arial", face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.35, face = "bold", lineheight = 1.08, colour = "#000000"),
        axis.text.x = element_text(size = 5.35, colour = "#000000"),
        axis.title.x = element_text(size = 5.55, colour = "#000000"), plot.margin = margin(0.6, 0.8, 0.5, 0.4, "mm"))

save_panel_pdf("Fig3j", 62.2, 49.4, function() {
  print(p_grm_for, newpage = FALSE)
})
