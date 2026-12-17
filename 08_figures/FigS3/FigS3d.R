#!/usr/bin/env Rscript
# Figure S3d: Adjusted average daily gain by COQ3 rs381306409 genotype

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

tr_val <- read_tsv_fast(file.path(FIG4_DATA, "trait_genotype_values.tsv"))

dt_c <- tr_val[gene == "COQ3" & genotype %in% c("AA", "AC", "CC"),
               .(gt = genotype, d = as.integer(factor(genotype, levels = c("AA", "AC", "CC"))) - 1L, v = as.numeric(value))]
dt_c <- dt_c[is.finite(v)]
dt_c[, gx := as.numeric(factor(gt, levels = c("AA", "AC", "CC")))]
set.seed(43); dt_c[, jx := gx + runif(.N, -0.16, 0.16)]
p_s5c <- ggplot(dt_c, aes(x = gx, y = v)) +
  geom_hline(yintercept = 0, colour = "#CBD5E1", linewidth = 0.32) +
  geom_point(aes(x = jx, y = v), colour = "#1D78B5", alpha = 0.16, size = 0.40, shape = 16) +
  geom_boxplot(aes(group = d), fill = "#1D78B5", alpha = 0.34, width = 0.48, outlier.shape = NA, colour = "#000000", linewidth = 0.30) +
  stat_summary(fun = median, geom = "line", aes(group = 1), colour = "#000000", linewidth = 0.48) +
  stat_summary(fun = median, geom = "point", aes(group = 1), fill = "#FFFFFF", colour = "#000000", shape = 21, size = 1.15, stroke = 0.42) +
  annotate("text", x = 3.46, y = 0.64, label = "GWAS P = 1.83e-06\n(n = 1,303)",
           hjust = 1, vjust = 1, lineheight = 0.90, size = 5.45 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_x_continuous(breaks = 1:3, labels = c("AA", "AC", "CC")) +
  scale_y_continuous(breaks = c(-0.6, -0.3, 0, 0.3), labels = fmt_minus(c("-0.6", "-0.3", "0.0", "0.3")), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.48, 3.52), ylim = c(-0.82, 0.68), clip = "off") +
  labs(x = "COQ3 rs381306409", y = "Average daily gain (kg/day, adjusted)") +
  theme_supp() +
  theme(axis.text.y = element_text(size = 5.8, colour = "#000000"), axis.text.x = element_text(size = 5.8, face = "bold", colour = "#000000"),
        plot.margin = margin(1.2, 1.0, 0.8, 1.0, "mm"))

save_panel_pdf("FigS3d", 87.8, 66.7, function() {
  print(p_s5c, newpage = FALSE)
})
