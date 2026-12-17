#!/usr/bin/env Rscript
# Figure 3g: BTA1 ACTL6A-MRPL47 regional GWAS, apaQTL, and eQTL stack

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

mrpl_gw   <- read_tsv_fast(file.path(OUT_ROOT, "colocalization", "lead_window_results", "accuracy_audit", "L00002.tsv.gz"))
mrpl_cis  <- read_tsv_fast(file.path(MC_DIR, "liver_MRPL47_complete_cis_tracks.tsv.gz"))
gtf_all  <- rbind(read_tsv_fast(GTF_CACHE), read_tsv_fast(MRPL_GTF), use.names = TRUE, fill = TRUE)
d_mrpl   <- prep_mrpl_locus(mrpl_gw, mrpl_cis, 87380000, 87680000, 87516548)
pb <- draw_3track_ld_stack(
  "MRPL47", c("MRPL47", "ACTL6A"), c("MRPL47" = "#1D78B5", "ACTL6A" = "#6A3D9A"), "Chromosome 1", 87380000, 87680000, d_mrpl,
  list(
    list(df = d_mrpl$gw, lbl = "Hide weight\nGWAS", y0 = 77.0, h = 22.0, scale = 6.4, tks = c(0, 2, 4, 6)),
    list(df = d_mrpl$qt, lbl = "Liver\napaQTL",     y0 = 51.0, h = 21.6, scale = 9.5, tks = c(0, 3, 6, 9), h4_txt = "PP.H4 = 0.808"),
    list(df = d_mrpl$eq, lbl = "Liver\neQTL",       y0 = 25.4, h = 21.6, scale = 9.2, tks = c(0, 3, 6, 9), h4_txt = "PP.H4 = 0.080")
  ),
  "rs208089878", rsid_side = "left", rsid_dx = c(0.052, 0.052, 0.165),
  rsid_y_overrides = c(96.0, NA_real_, 40.5), show_niu_legend = TRUE
)

save_panel_pdf("Fig3g", 99.9, 65.7, function() {
  print(pb, newpage = FALSE)
})
