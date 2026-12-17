#!/usr/bin/env Rscript
# Figure 3e: Marbling score across SLC39A11 genotypes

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

tr_vals <- read_tsv_fast(file.path(FIG4_DATA, "trait_genotype_values.tsv"))

dt_mar <- tr_vals[gene == "SLC39A11" & genotype %in% c("CC", "CT", "TT"),
                  .(gt = genotype, d = as.integer(factor(genotype, levels = c("CC", "CT", "TT"))) - 1L, v = as.numeric(value))]
dt_mar <- dt_mar[is.finite(v)]
fit_mar <- summary(lm(v ~ d, data = dt_mar))
p_mar_txt <- sprintf("P = %.2e", fit_mar$coefficients["d", "Pr(>|t|)"])
dt_mar[, gx := as.numeric(factor(gt, levels = c("CC", "CT", "TT")))]
set.seed(42); dt_mar[, jx := gx + runif(.N, -0.16, 0.16)]
p_slc_trait <- ggplot(dt_mar, aes(x = gx, y = v)) +
  geom_point(aes(x = jx, y = v), colour = "#1D78B5", alpha = 0.18, size = 0.38, shape = 16) +
  geom_boxplot(aes(group = d), fill = "#1D78B5", alpha = 0.34, width = 0.48, outlier.shape = NA, colour = "#000000", linewidth = 0.30) +
  stat_summary(fun = median, geom = "line", aes(group = 1), colour = "#000000", linewidth = 0.46) +
  stat_summary(fun = median, geom = "point", aes(group = 1), fill = "#FFFFFF", colour = "#000000", shape = 21, size = 1.10, stroke = 0.40) +
  annotate("text", x = 3.42, y = 2.20, label = paste0(p_mar_txt, " (N = 1,110)"),
           hjust = 1, vjust = 1, size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_x_continuous(breaks = 1:3, labels = c("CC", "CT", "TT")) +
  scale_y_continuous(breaks = c(-2, -1, 0, 1, 2), labels = c("\u22122", "\u22121", "0", "1", "2"), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.48, 3.52), ylim = c(-2.35, 2.32), clip = "off") +
  labs(x = "SLC39A11 rs380628995", y = "Marbling (normalized)") +
  theme_f3() +
  theme(axis.text.x = element_text(size = 5.40, colour = "#000000"),
        axis.text.y = element_text(size = 5.40, colour = "#000000"),
        axis.title.x = element_text(size = 5.65, colour = "#000000"), axis.title.y = element_text(size = 5.45, colour = "#000000"),
        plot.margin = margin(1.0, 0.8, 0.5, 0.5, "mm"))

save_panel_pdf("Fig3e", 57.5, 50.4, function() {
  print(p_slc_trait, newpage = FALSE)
})
