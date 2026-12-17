#!/usr/bin/env Rscript
# Shared options, paths, palettes, theme_f4(), and gene-model helper for Main Figure 4

options(warn = 2)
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
  library(scales)
  library(jsonlite)
})

if (!file.exists(XLSX_PATH)) XLSX_PATH <- file.path(R_DIR, "figure_source_tables.xlsx")

AG2_RES  <- file.path(OUT_ROOT, "alphagenome2", "results")
SM_WASP  <- file.path(OUT_ROOT, "smdt1_panels", "data")
SM_AF3   <- file.path(OUT_ROOT, "smdt1_structure")
FIG5_DAT <- file.path(OUT_ROOT, "figure_data", "data", "Fig5")
ABC_INP  <- file.path(OUT_ROOT, "epigenomics/abc", "hic_joint_inputs")
MARKS_F  <- file.path(OUT_ROOT, "figure_data/fig1_architecture", "source_data", "Fig5_a_1_marks.tsv")

fmt_sci_p <- function(pv, digits = 1L) {
  vapply(as.numeric(pv), function(p) {
    if (!is.finite(p)) return("NA")
    if (p >= 0.01) return(sprintf("%.2f", p))
    if (p >= 0.001) return(sprintf("%.3f", p))
    s <- sprintf(paste0("%.", digits, "e"), p)
    gsub("e([+-])0+([0-9]+)", "e\\1\\2", s, perl = TRUE)
  }, character(1))
}
fmt_minus <- function(s) gsub("-", "\u2212", s, fixed = TRUE)

theme_f4 <- function(base_pt = 5.9) {
  theme_classic(base_size = base_pt, base_family = "Arial") +
    theme(
      text              = element_text(family = "Arial", colour = "#000000"),
      plot.title        = element_blank(),
      axis.title        = element_text(family = "Arial", size = 5.85, face = "bold", colour = "#000000"),
      axis.text         = element_text(family = "Arial", size = 5.45, colour = "#000000"),
      axis.line         = element_line(colour = "#000000", linewidth = 0.36),
      axis.ticks        = element_line(colour = "#000000", linewidth = 0.30),
      axis.ticks.length = unit(0.70, "mm"),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      legend.text       = element_text(family = "Arial", size = 5.45, colour = "#000000"),
      legend.title      = element_blank(),
      legend.key.size   = unit(1.8, "mm"),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      strip.background  = element_blank(),
      strip.text        = element_blank(),
      panel.grid        = element_blank(),
      panel.background  = element_blank(),
      plot.background   = element_blank(),
      plot.margin       = margin(0.8, 0.8, 0.4, 0.5, "mm")
    )
}

BIN_COLS <- c("#1D78B5", "#A6CEE3", "#32A02C", "#FB7E00", "#E31A1C")
ld_r2_col <- function(r2) {
  out <- rep(BIN_COLS[1], length(r2))
  ok  <- is.finite(r2)
  out[ok & r2 > 0.20] <- BIN_COLS[2]
  out[ok & r2 > 0.40] <- BIN_COLS[3]
  out[ok & r2 > 0.60] <- BIN_COLS[4]
  out[ok & r2 > 0.80] <- BIN_COLS[5]
  out
}

prep_smdt1_genes <- function(wge_rows, lo_m = 113.012, hi_m = 113.100) {
  sub_g <- copy(wge_rows[feature == "gene" & biotype == "protein_coding" & !grepl("^ENSBTAG", gene) &
                           as.numeric(start) / 1e6 >= lo_m & as.numeric(end) / 1e6 <= hi_m])
  sub_g[, `:=`(x0 = as.numeric(start) / 1e6, x1 = as.numeric(end) / 1e6, is_focal = (gene == "SMDT1"))]
  lane_map <- data.table(
    gene  = c("NAGA",   "PHETA2", "SMDT1",   "NDUFA6",  "MGC127055", "CYP2D14"),
    lane  = c(1L,       2L,       1L,        2L,        1L,          2L),
    lx_ov = c(113.0287, 113.0381, 113.0462,  113.0532,  113.0802,    113.0890),
    hj_g  = c(0.5,      0.5,      0.0,       0.5,       0.5,         0.5)
  )
  sub_g <- merge(sub_g, lane_map, by = "gene", all.x = TRUE)
  lane_ys_4a <- c(9.8, 2.5)
  sub_g[, yg := lane_ys_4a[lane]]
  sub_g
}
