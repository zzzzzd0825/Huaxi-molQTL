#!/usr/bin/env Rscript
# Figure S1b: Tested molecular phenotypes per gene across modalities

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

cat_rows <- read_tsv_fast(file.path(OUT_ROOT, "figure_data/gene_upset", "source_data", "category_summary.tsv"))

dt_d <- copy(cat_rows[class %in% QLEV])
dt_d[, `:=`(tis_lbl = factor(ifelse(tolower(tissue) == "liver", "Liver", "Muscle"), levels = c("Muscle", "Liver")),
            q_f = factor(class, levels = rev(QLEV), labels = map_phen(rev(QLEV))),
            fpg = as.numeric(mapped_features) / pmax(1, as.numeric(genes)),
            nf = as.integer(mapped_features))]
p_s1d <- ggplot(dt_d, aes(x = fpg, y = q_f, fill = tis_lbl)) +
  geom_col(position = position_dodge(0.84), width = 0.72, colour = NA) +
  geom_text(aes(label = sprintf("%.1f (%s)", fpg, trimws(format(nf, big.mark = ",")))), position = position_dodge(0.92),
            hjust = -0.05, size = 5.12 / .pt, fontface = "plain", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c(Liver = "#F18072", Muscle = "#80B1D2"), breaks = c("Liver", "Muscle"), name = NULL) +
  scale_y_discrete(expand = expansion(add = 0.48)) +
  scale_x_continuous(limits = c(0, 14.5), breaks = c(0, 3, 6, 9), expand = c(0, 0)) +
  labs(x = "Mapped features per gene", y = NULL) +
  theme_supp() +
  theme(legend.position = "inside", legend.position.inside = c(0.97, 0.96), legend.justification = c(1, 1),
        legend.key.size = unit(2.1, "mm"),
        legend.text = element_text(size = 5.8, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 6.0, face = "bold", colour = "#000000"),
        plot.margin = margin(0.8, 1.5, 0.7, 1.2, "mm"))

save_panel_pdf("FigS1b", 89.7, 39.3, function() {
  print(p_s1d, newpage = FALSE)
})
