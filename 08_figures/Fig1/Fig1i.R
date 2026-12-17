#!/usr/bin/env Rscript
# Figure 1i: Chromatin-to-modality Sankey alluvial architecture (Liver and Muscle)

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

save_panel_pdf("Fig1i", 176.8, 43.0, function() {
  grid.newpage()
  grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))
  pushViewport(viewport(x = 0.0, y = 0.0, width = 0.493, height = 1.0, just = c("left", "bottom")))
  draw_sankey_v12(dt_sk[tissue == "liver"], "Liver", TCOL["liver"], TCOL_DARK["liver"])
  popViewport()
  pushViewport(viewport(x = 0.507, y = 0.0, width = 0.493, height = 1.0, just = c("left", "bottom")))
  draw_sankey_v12(dt_sk[tissue == "muscle"], "Muscle", TCOL["muscle"], TCOL_DARK["muscle"])
  popViewport()
})
