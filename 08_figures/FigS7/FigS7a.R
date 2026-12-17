#!/usr/bin/env Rscript
# Figure S7a: BTA6 GWAS significance across complex traits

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

scan <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws3_bta6_gwas_trait_scan.tsv"))

top14 <- copy(scan[1:min(14L, .N)])
top14[, `:=`(idx = .N:1, mlp = -log10(as.numeric(top_unified_p)), lbl = pretty_trait_full(trait))]
top14[, col := ifelse(as.numeric(top_unified_p) < 4.28e-9, "#CC625F", "#80B1D2")]
p_s8a <- ggplot(top14, aes(x = mlp, y = factor(idx, levels = rev(top14$idx)), fill = col)) +
  geom_vline(xintercept = c(-log10(4.28e-9), -log10(1e-5)), colour = c("#475569", "#94A3B8"), alpha = 0.85, linewidth = 0.38) +
  geom_col(width = 0.58, colour = NA) +
  annotate("text", x = -log10(1e-5) - 0.25, y = 14.90, label = "P = 1e-5", hjust = 1, vjust = 0.5,
           size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("text", x = -log10(4.28e-9) + 0.25, y = 14.90, label = "P = 4.28e-9", hjust = 0, vjust = 0.5,
           size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_identity() +
  scale_y_discrete(breaks = as.character(top14$idx), labels = top14$lbl, expand = expansion(add = c(0.6, 1.30))) +
  coord_cartesian(xlim = c(0, 20.5)) + scale_x_continuous(expand = c(0, 0)) +
  labs(x = "Peak \u2212log10(P) (6,166 SNPs)", y = NULL) +
  theme_supp() +
  theme(axis.text.y = element_text(size = 5.7, face = "bold", colour = "#000000"), plot.margin = margin(1.5, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS7a", 83.3, 44.0, function() {
  print(p_s8a, newpage = FALSE)
})
