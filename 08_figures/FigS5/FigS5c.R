#!/usr/bin/env Rscript
# Figure S5c: Conditional sQTL/eQTL models across SMDT1 locus genes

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

ncond <- read_tsv_fast(file.path(SMDT_DATA, "neighbor_conditional.tsv"))

dt_d <- copy(ncond)
dt_d[, `:=`(idx = .N:1, ptop = pmax(-log10(pmax(as.numeric(p_top), 1e-35)), 0),
            pcond = pmax(-log10(pmax(as.numeric(p_top_after_conditioning_on_lead), 1e-35)), 0),
            tis_lbl = ifelse(tolower(tissue) == "muscle", "Muscle", "Liver"),
            ylb = sprintf("%s (%s)", gene, ifelse(tolower(tissue) == "muscle", "Muscle", "Liver")))]
p_s6d <- ggplot(dt_d, aes(y = idx)) +
  geom_segment(aes(x = pcond, xend = ptop, yend = idx), colour = "#94A3B8", linewidth = 0.7) +
  geom_point(aes(x = pcond, colour = tis_lbl, shape = "+rs41257417"), fill = "white", size = 2.35, stroke = 0.62) +
  geom_point(aes(x = ptop, colour = tis_lbl, shape = "Marginal peak"), size = 1.40) +
  scale_colour_manual(values = c(Liver = "#CC625F", Muscle = "#748EBB"), name = NULL) +
  scale_shape_manual(values = c("Marginal peak" = 16, "+rs41257417" = 21),
                     breaks = c("Marginal peak", "+rs41257417"), name = NULL) +
  scale_y_continuous(breaks = dt_d$idx, labels = dt_d$ylb) +
  scale_x_continuous(limits = c(-1, 35)) +
  labs(x = "Regional peak \u2212log10(P)", y = NULL) +
  guides(colour = guide_legend(nrow = 1, order = 1), shape = guide_legend(nrow = 1, order = 2)) +
  theme_supp() +
  theme(legend.position = "top", legend.box = "horizontal", legend.spacing.x = unit(1.2, "mm"),
        legend.key.size = unit(1.9, "mm"), legend.text = element_text(size = 5.3, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"),
        axis.text.y = element_text(size = 5.8, face = "bold", colour = "#000000"), plot.margin = margin(1.2, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS5c", 86.9, 59.8, function() {
  print(p_s6d, newpage = FALSE)
})
