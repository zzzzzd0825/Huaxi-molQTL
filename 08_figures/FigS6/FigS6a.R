#!/usr/bin/env Rscript
# Figure S6a: Cross-trait GWAS Z-scores at rs41257417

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

ct <- read_tsv_fast(file.path(SMDT_DATA, "crosstrait_lead_clean.tsv"))

ct[, `:=`(z = as.numeric(b) / as.numeric(se), abs_z = abs(as.numeric(b) / as.numeric(se)))]
setorder(ct, -abs_z)
ct_top <- unique(rbind(ct[1:min(17L, .N)], ct[trait == "carcass_length"]))
setorder(ct_top, -abs_z)
ct_top[, `:=`(idx = .N:1, pv = as.numeric(p), is_hl = trait == "hind_leg_circumference", lbl = pretty_trait_full(trait))]
ct_top[, sig_cat := factor(ifelse(is_hl, "Colocalized GWAS signal", ifelse(pv < 0.05, "Nominal P < 0.05", "P \u2265 0.05")),
                           levels = c("Colocalized GWAS signal", "Nominal P < 0.05", "P \u2265 0.05"))]
p_s7a <- ggplot(ct_top, aes(y = idx)) +
  geom_vline(xintercept = 0, colour = "#64748B", linewidth = 0.36) +
  geom_linerange(aes(xmin = z - 1.96, xmax = z + 1.96, colour = sig_cat), linewidth = 0.65) +
  geom_point(aes(x = z, colour = sig_cat, size = ifelse(is_hl, 2.1, 1.5))) +
  geom_text(data = ct_top[pv < 0.05], aes(x = z + 2.35, label = sprintf("P = %.1e", pv)), hjust = 0, size = 5.4 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_colour_manual(values = c("Colocalized GWAS signal" = "#CC625F", "Nominal P < 0.05" = "#748EBB", "P \u2265 0.05" = "#94A3B8"), name = NULL) +
  scale_size_identity() +
  scale_y_continuous(breaks = ct_top$idx, labels = ct_top$lbl) +
  scale_x_continuous(limits = c(-5.4, 13.0), breaks = c(-4, 0, 4, 8), labels = fmt_minus(c("-4", "0", "4", "8"))) +
  labs(x = "GWAS Z-score at rs41257417 (A, \u00b11.96)", y = NULL) +
  guides(colour = guide_legend(nrow = 1)) +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(1.9, "mm"),
        legend.text = element_text(size = 5.35, face = "bold", colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"),
        axis.text.y = element_text(size = 5.7, face = "bold", colour = "#000000"), plot.margin = margin(1.2, 1.2, 1.0, 1.2, "mm"))

save_panel_pdf("FigS6a", 92.4, 142.5, function() {
  print(p_s7a, newpage = FALSE)
})
