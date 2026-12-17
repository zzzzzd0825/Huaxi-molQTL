#!/usr/bin/env Rscript
# Figure S3c: COQ3 eQTL and isoQTL expression across rs381306409 genotypes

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

coq_ab <- read_tsv_fast(file.path(PAL_DIR, "COQ3_genotype_abundance.tsv"))

dt_b <- copy(coq_ab[qtl %in% c("eQTL", "isoQTL")])
dt_b[, `:=`(d = as.integer(round(as.numeric(dosage_A1))), val = as.numeric(value))]
dt_b <- dt_b[d %in% 0:2 & is.finite(val)]
dt_b[, gt := factor(d, levels = 0:2, labels = c("AA", "AC", "CC"))]
dt_b[, qf := factor(qtl, levels = c("eQTL", "isoQTL"), labels = c("eQTL", "isoQTL"))]
p_s5b <- ggplot(dt_b, aes(x = gt, y = val, fill = qf)) +
  geom_hline(yintercept = 0, colour = "#CBD5E1", linewidth = 0.32) +
  geom_boxplot(width = 0.58, outlier.size = 0.45, outlier.alpha = 0.45, linewidth = 0.30,
               colour = "#000000", position = position_dodge(0.68)) +
  annotate("text", x = 3.46, y = 4.55, label = "eQTL P = 7.8e-10\nisoQTL P = 3.6e-09\n(n = 302)",
           hjust = 1, vjust = 1, size = 5.4 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c("eQTL" = "#CC625F", "isoQTL" = "#D2AD50"), name = NULL) +
  scale_y_continuous(breaks = c(-2, 0, 2), labels = fmt_minus(c("-2", "0", "2")), expand = c(0, 0)) +
  coord_cartesian(ylim = c(-3.45, 4.80), clip = "off") +
  labs(x = "COQ3 rs381306409", y = "Normalized expression (SD)") +
  guides(fill = guide_legend(ncol = 1)) +
  theme_supp() +
  theme(legend.position = "inside", legend.position.inside = c(0.04, 0.97), legend.justification = c(0, 1),
        legend.key.size = unit(1.9, "mm"), legend.text = element_text(size = 5.5, family = "Arial", face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.8, colour = "#000000"), axis.text.x = element_text(size = 5.8, face = "bold", colour = "#000000"),
        plot.margin = margin(1.2, 1.0, 0.8, 1.0, "mm"))

save_panel_pdf("FigS3c", 84.2, 66.7, function() {
  print(p_s5b, newpage = FALSE)
})
