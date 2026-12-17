#!/usr/bin/env Rscript
# Figure 1f: Functional consequence enrichment of fine-mapped cis-molQTLs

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

p_f_func <- build_enr_panel(
  dt_in = dt_f, meta_df = FUNC_META, is_abc_flag = FALSE,
  x_lims = c(-0.82, 1.62), x_breaks = c(-0.5, 0, 0.5, 1.0, 1.5),
  group_seps = numeric(0), y_text_size = 5.75
)

save_panel_pdf("Fig1f", 83.1, 55.2, function() {
  print(p_f_func, newpage = FALSE)
})
