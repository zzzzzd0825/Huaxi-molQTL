#!/usr/bin/env Rscript
# Figure S6c: AlphaFold 3 chain-level pLDDT confidence metrics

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

cm <- read_tsv_fast(file.path(SMDT_STRUCT, "chain_metrics.tsv"))

cm_sub <- copy(cm[(group %in% c("reference", "skip", "shuffle")) & (entity == "MCU" | entity == group)])
cm_sub[, `:=`(grp_f = factor(group, levels = c("reference", "skip", "shuffle"),
                             labels = c("Reference\n(107 aa)", "Alternative\n(60 aa)", "Shuffled\ncontrol")),
              ent_f = factor(ifelse(entity == "MCU", "MCU chain", "SMDT1 peptide"), levels = c("MCU chain", "SMDT1 peptide")),
              v = as.numeric(mean_CA_plddt))]
p_s7c <- ggplot(cm_sub, aes(x = grp_f, y = v, fill = ent_f)) +
  geom_boxplot(width = 0.56, outlier.shape = NA, linewidth = 0.30, colour = "#000000", alpha = 0.85, position = position_dodge(0.68)) +
  annotate("text", x = 0.58, y = 26.8, label = "n = 15 runs/group", hjust = 0, vjust = 0,
           size = 5.4 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c("MCU chain" = "#748EBB", "SMDT1 peptide" = "#8CD0C3"), name = NULL) +
  coord_cartesian(ylim = c(24, 96)) +
  labs(x = NULL, y = "Mean chain C\u03b1 pLDDT") +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(2.0, "mm"), legend.text = element_text(size = 5.8, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"), axis.text.x = element_text(size = 5.6, face = "bold", lineheight = 0.90, colour = "#000000"),
        plot.margin = margin(1.2, 1.2, 1.2, 1.2, "mm"))

save_panel_pdf("FigS6c", 80.5, 70.2, function() {
  print(p_s7c, newpage = FALSE)
})
