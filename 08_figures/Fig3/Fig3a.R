#!/usr/bin/env Rscript
# Figure 3a: BTA19 SLC39A11 regional GWAS, isoQTL, and eQTL stack

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig3_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig3",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig3")
  )) {
    if (file.exists(file.path(cand, "Fig3_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig3 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig3_common.R"))

slc_reg <- read_tsv_fast(file.path(PAL_DIR, "SLC39A11_regional_display.tsv"))
gtf_all <- rbind(read_tsv_fast(GTF_CACHE), read_tsv_fast(MRPL_GTF), use.names = TRUE, fill = TRUE)
d_slc   <- prep_slc_locus(slc_reg, 58059192, 58359192, 58209192)
pa <- draw_3track_ld_stack(
  "SLC39A11", "SLC39A11", c("SLC39A11" = "#1D78B5"), "Chromosome 19", 58059192, 58359192, d_slc,
  list(
    list(df = d_slc$gw, lbl = "Marbling\nGWAS",   y0 = 77.0, h = 22.0, scale = 6.2,  tks = c(0, 2, 4, 6)),
    list(df = d_slc$qt, lbl = "Muscle\nisoQTL",   y0 = 51.0, h = 21.6, scale = 12.0, tks = c(0, 4, 8, 12), h4_txt = "PP.H4 = 0.863"),
    list(df = d_slc$eq, lbl = "Muscle\neQTL",     y0 = 25.4, h = 21.6, scale = 15.0, tks = c(0, 5, 10, 15), h4_txt = "PP.H4 = 0.869")
  ),
  "rs380628995", rsid_side = "right", rsid_dx = 0.062,
  rsid_y_overrides = c(96.2, 69.2, 43.8), show_niu_legend = FALSE
)

save_panel_pdf("Fig3a", 90.6, 65.2, function() {
  print(pa, newpage = FALSE)
})
