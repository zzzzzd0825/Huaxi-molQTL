#!/usr/bin/env Rscript
# Figure S2c: Cumulative TSS distance distributions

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

ecdf_r   <- read_tsv_fast(file.path(OUT_ROOT, "figure_data/joint_followup", "source_data", "figure_tss_ecdf.tsv.gz"))

spec_c <- data.table(
  tissue = c("liver", "liver", "liver", "muscle", "muscle", "muscle"),
  group  = c("A", "B", "C", "A", "B", "C"),
  lbl    = c("Liver A: expr. (38.6 kb)", "Liver B: other (35.6 kb)",
             "Liver C: unm. (81.8 kb)", "Muscle A: expr. (39.6 kb)",
             "Muscle B: other (34.5 kb)", "Muscle C: unm. (91.9 kb)"),
  col    = c("#F9B063", "#CC625F", "#FCC3B4", "#3B5B92", "#748EBB", "#80B1D2"),
  lw     = c(0.60, 0.85, 0.62, 0.62, 0.85, 0.62)
)
dt_c <- merge(ecdf_r, spec_c, by = c("tissue", "group"))
dt_c[, `:=`(kb = as.numeric(distance_plus1_bp) / 1e3, frac = as.numeric(cumulative_fraction),
            lbl_f = factor(lbl, levels = spec_c$lbl))]
setorder(dt_c, lbl_f, kb)
dt_c_sub <- dt_c[, .SD[seq(1, .N, by = max(1L, floor(.N / 220L)))], by = lbl_f]
p_s3c <- ggplot(dt_c_sub, aes(x = kb, y = frac, colour = lbl_f, linewidth = lw)) +
  geom_hline(yintercept = 0.5, colour = "#CBD5E1", linewidth = 0.36) +
  geom_line() +
  scale_colour_manual(values = setNames(spec_c$col, spec_c$lbl), name = NULL) +
  scale_linewidth_identity() +
  scale_x_log10(breaks = c(0.1, 1, 10, 100, 1000)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.05, 1100), ylim = c(0, 1.04)) +
  labs(x = "|Distance to TSS| (kb)", y = "Cumulative fraction") +
  theme_supp() +
  theme(legend.position = "inside", legend.position.inside = c(0.03, 0.97), legend.justification = c(0, 1),
        legend.key.height = unit(2.1, "mm"),
        legend.text = element_text(size = 5.35, colour = "#000000"), plot.margin = margin(1.5, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS2c", 84.2, 75.3, function() {
  print(p_s3c, newpage = FALSE)
})
