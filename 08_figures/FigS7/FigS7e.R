#!/usr/bin/env Rscript
# Figure S7e: Candidate regulatory element ABC prioritization at BTA6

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

c7 <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws3_lap3_variant_7omics_attribution.tsv"))

c7_sub <- c7[!is.na(cre_element_name) & !(cre_element_name %in% c("", "None", "NA"))]
c7_sub[, score_m := pmax(as.numeric(repo_pip_max_LAP3), as.numeric(lap3_ABC_Score), na.rm = TRUE)]
c7_rep <- c7_sub[, .SD[which.max(score_m)], by = cre_element_name][as.numeric(pos) >= 37100000 & as.numeric(pos) <= 37350000]
setorder(c7_rep, pos)
cre_gene_tag <- function(p) {
  if (p == 37140287L) return(" (LAP3)")
  if (p == 37168746L) return(" (MED28/LAP3)")
  if (p == 37216293L) return(" (MED28/NCAPG)")
  if (p == 37300447L) return(" (NCAPG/FAM184B)")
  if (p == 37321012L) return(" (NCAPG/LCORL)")
  if (p == 37330677L) return(" (LAP3/NCAPG)")
  ""
}
c7_rep[, `:=`(idx = .N:1, abc = as.numeric(lap3_ABC_Score),
              v_plot = pmin(as.numeric(lap3_ABC_Score) * 10.0, 1.0),
              ylb = sprintf("%s chr6:%s%s", tools::toTitleCase(cre_element_class),
                            format(as.integer(pos), big.mark = ","),
                            vapply(as.integer(pos), cre_gene_tag, character(1))),
              txt = sprintf("ABC=%.4f | ATAC=%.1f | H3K27ac=%.1f | mCpG=%.2f",
                            as.numeric(lap3_ABC_Score), as.numeric(enh_norm_ATAC), as.numeric(enh_norm_H3K27ac),
                            as.numeric(enh_WGBS_MeanMeth)))]
p_s8e <- ggplot(c7_rep, aes(x = v_plot, y = factor(idx, levels = rev(c7_rep$idx)))) +
  geom_vline(xintercept = 0.25, colour = "#64748B", alpha = 0.82, linewidth = 0.38) +
  geom_col(width = 0.56, fill = "#F18072", colour = NA) +
  geom_text(aes(x = 1.05, label = txt),
            hjust = 0, size = 5.45 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_y_discrete(breaks = as.character(c7_rep$idx), labels = c7_rep$ylb) +
  coord_cartesian(xlim = c(0, 2.75), clip = "off") + scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1.0), expand = c(0, 0)) +
  guides(x = guide_axis(cap = "upper")) +
  annotation_custom(
    grob = grid::textGrob("Cattle ABC score (scaled 10\u00d7, ceiling 1.0; vertical line ABC = 0.025)",
                          x = unit(0.5 / 2.75, "npc"), y = unit(-4.7, "mm"), just = c("centre", "top"),
                          gp = grid::gpar(fontfamily = "Arial", fontface = "bold", fontsize = 6.2, col = "#000000")),
    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf
  ) +
  labs(x = NULL, y = NULL) +
  theme_supp() +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 5.6, face = "bold", colour = "#000000"), plot.margin = margin(1.2, 1.5, 5.8, 1.2, "mm"))

save_panel_pdf("FigS7e", 175.7, 58.3, function() {
  print(p_s8e, newpage = FALSE)
})
