#!/usr/bin/env Rscript
# Shared paths, palettes, and theme_f6() for Main Figure 6 (Fig6a-Fig6g)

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
})

LAP3_BASE  <- file.path(OUT_ROOT, "lap3_nmd")
PHY_SD     <- file.path(LAP3_BASE, "figures", "lap3_phylogeny_data", "source_data")
PRED_DIR   <- file.path(LAP3_BASE, "figures", "lap3_phylogeny_data", "protein_chain_predictions")
AG2_RES    <- file.path(OUT_ROOT, "alphagenome2", "results")
AUX_F6 <- file.path(AUX_ROOT, "fig6_assets")

read_tsv_fast <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path)
  data.table::fread(path, sep = "\t", data.table = TRUE, showProgress = FALSE)
}

COL_BLUE   <- "#748EBB"
COL_SKY    <- "#80B1D2"
COL_CRIM   <- "#CC625F"
COL_PINK   <- "#FCC3B4"
COL_AMBER  <- "#F9B063"
COL_PEACH  <- "#E9D6CA"
COL_MINT   <- "#C4E3CC"
COL_VIOLET <- "#8D5FA3"
COL_INK    <- "#000000"
COL_DARK   <- "#000000"
COL_BORDER <- "#CBD5E1"

theme_f6 <- function(base_pt = 5.75) {
  theme_classic(base_size = base_pt, base_family = "Arial") +
    theme(
      text = element_text(family = "Arial", colour = "#000000", size = base_pt),
      plot.title = element_blank(),
      axis.title = element_text(size = 5.75, face = "bold", colour = "#000000"),
      axis.text = element_text(size = 5.45, colour = "#000000"),
      axis.line = element_line(colour = "#000000", linewidth = 0.35),
      axis.ticks = element_line(colour = "#000000", linewidth = 0.32),
      axis.ticks.length = unit(0.75, "mm"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 5.35, colour = "#000000"),
      legend.title = element_text(size = 5.50, face = "bold", colour = "#000000"),
      panel.background = element_rect(fill = "#FFFFFF", colour = NA),
      plot.background = element_rect(fill = "transparent", colour = NA)
    )
}
