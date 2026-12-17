#!/usr/bin/env Rscript
# Figure 1g: Chromatin state enrichment of fine-mapped cis-molQTLs

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig1_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig1",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig1")
  )) {
    if (file.exists(file.path(cand, "Fig1_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig1 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig1_common.R"))

chrom_meta <- data.frame(
  category = st_map$file_state,
  label_1l = st_map$label_compact,
  stringsAsFactors = FALSE
)
p_g_chrom <- build_enr_panel(
  dt_in = dt_g, meta_df = chrom_meta, is_abc_flag = FALSE,
  x_lims = c(-0.78, 1.18), x_breaks = c(-0.5, 0, 0.5, 1.0),
  group_seps = c(2.5, 3.5, 7.5), y_text_size = 5.65
) + theme(plot.margin = margin(t = 0.6, r = 0.8, b = 0.4, l = 4.0, unit = "mm"))

save_panel_pdf("Fig1g", 93.7, 55.2, function() {
  print(p_g_chrom, newpage = FALSE)
})
