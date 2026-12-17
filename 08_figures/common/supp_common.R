#!/usr/bin/env Rscript
# Shared helpers and theme for Supplementary Figures S1-S7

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
source(file.path(COMMON_DIR, "style_common.R"))
source(file.path(COMMON_DIR, "palette_swatch.R"))

suppressPackageStartupMessages({
  library(grid)
  library(ggplot2)
  library(data.table)
  library(ggrepel)
  library(jsonlite)
})

FIG4_DATA   <- file.path(OUT_ROOT, "figure_data", "data", "Fig4")
SMDT_DATA   <- file.path(OUT_ROOT, "smdt1_panels", "data")
SMDT_STRUCT <- file.path(OUT_ROOT, "smdt1_structure")
LAP3_BASE   <- file.path(OUT_ROOT, "lap3_nmd")
AG1_SUM     <- file.path(OUT_ROOT, "figure_data/alphagenome1", "summary", "AlphaGenome_target_effect_summary.tsv")
AG2_RES     <- file.path(OUT_ROOT, "alphagenome2", "results")
CGX_GW_DIR  <- file.path(OUT_ROOT, "cattlegtex_replication")
AUX_F6  <- file.path(AUX_ROOT, "fig6_assets")

if (!file.exists(XLSX_PATH)) XLSX_PATH <- file.path(R_DIR, "figure_source_tables.xlsx")

fmt_minus <- function(x) gsub("-", "\u2212", x, fixed = TRUE)

QDISP_CLEAN <- c(
  eQTL = "eQTL", eeQTL = "exonQTL", exonQTL = "exonQTL", exQTL = "exonQTL",
  isoQTL = "isoQTL", iQTL = "isoQTL", sQTL = "sQTL", stQTL = "stQTL",
  apaQTL = "apaQTL", edQTL = "edQTL"
)
map_qdisp <- function(x) {
  vapply(as.character(x), function(s) {
    if (s %in% names(QDISP_CLEAN)) QDISP_CLEAN[[s]]
    else gsub("\\biQTL\\b", "isoQTL", gsub("\\bexQTL\\b", "exonQTL", s))
  }, character(1))
}

PHEN_DISP <- c(
  eQTL = "Expression", eeQTL = "Exon", exonQTL = "Exon", exQTL = "Exon",
  isoQTL = "Isoform", iQTL = "Isoform", sQTL = "Splicing", stQTL = "Stability",
  apaQTL = "APA", edQTL = "Editing"
)
map_phen <- function(x) {
  vapply(as.character(x), function(s) if (s %in% names(PHEN_DISP)) PHEN_DISP[[s]] else s, character(1))
}

tile_text_col <- function(hex_vec, cutoff = 136) {
  vapply(hex_vec, function(h) {
    rgb_v <- grDevices::col2rgb(h)[, 1]
    lum <- 0.2126 * rgb_v[1] + 0.7152 * rgb_v[2] + 0.0722 * rgb_v[3]
    if (lum <= cutoff) "#FFFFFF" else "#000000"
  }, character(1))
}

cell_concise_lbl <- function(x) {
  m <- c(
    "Type I myofiber"       = "Type I myofiber",
    "Type II myofiber"      = "Type II myofiber",
    "Satellite cell (MuSC)" = "Muscle satellite cell",
    "Muscle FAP"            = "Muscle FAP",
    "Muscle endothelial"    = "Endothelial cell",
    "Liver hepatocyte"      = "Hepatocyte"
  )
  vapply(as.character(x), function(s) if (s %in% names(m)) m[[s]] else s, character(1))
}

theme_supp <- function(base_pt = 6.2) {
  theme_classic(base_size = base_pt, base_family = "Arial") +
    theme(
      text              = element_text(family = "Arial", colour = "#000000"),
      plot.title        = element_blank(),
      plot.subtitle     = element_blank(),
      axis.title        = element_text(family = "Arial", size = 6.3, face = "bold", colour = "#000000"),
      axis.text         = element_text(family = "Arial", size = 5.7, colour = "#000000"),
      axis.line         = element_line(colour = "#000000", linewidth = 0.35),
      axis.ticks        = element_line(colour = "#000000", linewidth = 0.28),
      axis.ticks.length = unit(0.80, "mm"),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      legend.text       = element_text(family = "Arial", size = 5.6, face = "bold", colour = "#000000"),
      legend.title      = element_blank(),
      legend.key.size   = unit(2.0, "mm"),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      strip.background  = element_blank(),
      strip.text        = element_blank(),
      panel.grid        = element_blank(),
      panel.background  = element_rect(fill = "white", colour = NA),
      plot.background   = element_rect(fill = "white", colour = NA),
      plot.margin       = margin(1.2, 1.4, 0.9, 1.1, "mm")
    )
}
