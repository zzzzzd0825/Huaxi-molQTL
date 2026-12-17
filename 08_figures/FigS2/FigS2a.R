#!/usr/bin/env Rscript
# Figure S2a: Cross-modality signal sharing classifications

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

pat_rows <- read_tsv_fast(file.path(PAL_DIR, "base_Fig2_c_1.tsv"))

dt_a <- copy(pat_rows[comparison %in% c("Within tissue", "Across tissues")])
dt_a[, `:=`(cmp_f = factor(comparison, levels = c("Within tissue", "Across tissues")),
            pat_f = factor(pattern, levels = c("Neither", "H3 only", "H3 and H4", "H4 only")),
            frac = as.numeric(fraction))]
p_s3a <- ggplot(dt_a, aes(x = cmp_f, y = frac, fill = pat_f)) +
  geom_col(width = 0.48, colour = "#FFFFFF", linewidth = 0.40) +
  geom_text(data = dt_a, aes(label = ifelse(frac >= 5, sprintf("%.1f%%", frac), "")), position = position_stack(vjust = 0.5),
            size = 5.6 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c("H4 only" = "#8CD0C3", "H3 and H4" = "#F9B063", "H3 only" = "#CC625F", "Neither" = "#D7D7D5"), name = NULL) +
  scale_y_continuous(limits = c(0, 108), expand = c(0, 0)) +
  labs(x = NULL, y = "Gene-pair fraction (%)") +
  guides(fill = guide_legend(nrow = 2)) +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(2.1, "mm"),
        legend.text = element_text(size = 5.8, colour = "#000000"), legend.margin = margin(b = -1.0, unit = "mm"),
        axis.text.x = element_text(size = 5.8, face = "bold", colour = "#000000"),
        plot.margin = margin(1.2, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS2a", 84.2, 74.1, function() {
  print(p_s3a, newpage = FALSE)
})
