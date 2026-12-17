#!/usr/bin/env Rscript
# Figure S5e: Conditional BTA5 GWAS adjusting for rs41257417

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

gmarg <- read_tsv_fast(file.path(SMDT_DATA, "gwas_marginal.tsv"))
gcond <- read_tsv_fast(file.path(SMDT_DATA, "gwas_cond_lead.tsv"))

gm <- gmarg[as.numeric(bp) >= 112.90e6 & as.numeric(bp) <= 113.20e6, .(x = as.numeric(bp) / 1e6, y = -log10(pmax(as.numeric(p), 1e-20)), mdl = "Marginal GWAS")]
gc <- gcond[as.numeric(bp) >= 112.90e6 & as.numeric(bp) <= 113.20e6, .(x = as.numeric(bp) / 1e6, y = -log10(pmax(as.numeric(p), 1e-20)), mdl = "Conditioned on rs41257417")]
dt_f <- rbind(gc, gm)
p_s6f <- ggplot(dt_f, aes(x = x, y = y, colour = mdl)) +
  geom_vline(xintercept = 113.043067, colour = "#CC625F", alpha = 0.78, linewidth = 0.42) +
  geom_point(size = 0.85, alpha = 0.78) +
  annotate("text", x = 113.0405, y = 6.18, label = "rs41257417", hjust = 1, size = 5.8 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_colour_manual(values = c("Marginal GWAS" = "#1D78B5", "Conditioned on rs41257417" = "#94A3B8"), name = NULL) +
  scale_x_continuous(limits = c(112.90, 113.20)) + scale_y_continuous(limits = c(0, 6.45)) +
  labs(x = "BTA5 position (Mb)", y = "Hind leg circumference \u2212log10(P)") +
  theme_supp() +
  theme(legend.position = "inside", legend.position.inside = c(0.97, 0.96), legend.justification = c(1, 1),
        legend.key.size = unit(2.0, "mm"),
        legend.text = element_text(size = 5.6, colour = "#000000"), plot.margin = margin(1.5, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS5e", 175.7, 58.0, function() {
  print(p_s6f, newpage = FALSE)
})
