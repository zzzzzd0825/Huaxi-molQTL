#!/usr/bin/env Rscript
# Shared paths, palettes, gene label drawer, and theme_f5() for Main Figure 5 (Fig5a-Fig5i)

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
  library(gtable)
  library(ggplot2)
  library(data.table)
  library(scales)
  library(jsonlite)
})

AUX_F6 <- file.path(AUX_ROOT, "fig6_assets")

LAP3_BASE  <- file.path(OUT_ROOT, "lap3_nmd")
WG_DIR     <- file.path(OUT_ROOT, "gwas_cojo")
DATA_REG   <- file.path(LAP3_BASE, "figures", "LAP3_multitrait_region", "data")
AG2_RES    <- file.path(OUT_ROOT, "alphagenome2", "results")
SKIP_DIR   <- file.path(OUT_ROOT, "lap3_skip_read_lmm", "results")
MS_DIR     <- file.path(OUT_ROOT, "manuscript_figures")
TRK_DIR    <- file.path(MS_DIR, "igv_exports", "tracks")
SIG_DIR    <- file.path(OUT_ROOT, "epigenomics/muscle_e2g", "IGV", "Signal_Peaks")
SD_DIR     <- file.path(LAP3_BASE, "figures", "lap3_phylogeny_data", "source_data")

read_tsv_fast <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path)
  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    con <- gzfile(path, open = "rt")
    on.exit(close(con), add = TRUE)
    txt <- paste(readLines(con, warn = FALSE), collapse = "\n")
    return(data.table::fread(text = txt, sep = "\t", data.table = TRUE, showProgress = FALSE))
  }
  data.table::fread(path, sep = "\t", data.table = TRUE, showProgress = FALSE)
}

read_bed_plain <- function(path) {
  if (!file.exists(path)) stop("Missing required BED/bedGraph: ", path)
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(lines) & !grepl("^(track|browser|#)", lines)]
  if (!length(lines)) return(data.table())
  dt <- data.table::fread(text = paste(lines, collapse = "\n"), sep = "\t", header = FALSE,
                          data.table = TRUE, showProgress = FALSE, fill = TRUE)
  if (ncol(dt) >= 4L) {
    data.table::setnames(dt, 1:4, c("chrom", "start", "end", "score"))
  } else if (ncol(dt) == 3L) {
    data.table::setnames(dt, 1:3, c("chrom", "start", "end"))
  }
  dt[chrom %in% c("chr6", "6")]
}

COL_VIOLET <- "#8D5FA3"
COL_GREEN  <- "#5F9856"
COL_CRIM   <- "#CC625F"
COL_BLUE   <- "#748EBB"
COL_TERRA  <- "#F18072"
COL_BLK    <- "#000000"
COL_SLATE  <- "#475569"
COL_MUTE   <- "#94A3B8"
COL_RULE   <- "#CBD5E1"

theme_f5 <- function(base_pt = 5.75) {
  theme_classic(base_size = base_pt, base_family = "Arial") +
    theme(
      text = element_text(family = "Arial", colour = COL_BLK, size = base_pt),
      plot.title = element_blank(),
      axis.title = element_text(size = 5.75, face = "bold", colour = COL_BLK),
      axis.text = element_text(size = 5.45, colour = COL_BLK),
      axis.line = element_line(colour = COL_BLK, linewidth = 0.35),
      axis.ticks = element_line(colour = COL_BLK, linewidth = 0.32),
      axis.ticks.length = unit(0.75, "mm"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 5.40, colour = COL_BLK),
      legend.title = element_text(size = 5.50, face = "bold", colour = COL_BLK),
      panel.background = element_rect(fill = "#FFFFFF", colour = NA),
      plot.background = element_rect(fill = "transparent", colour = NA)
    )
}

fmt_p <- function(p) {
  p <- as.numeric(p)
  if (is.na(p)) return("NA")
  if (p < 0.001) return(gsub("e([+-]?)0*([0-9]+)", "e\\1\\2", sprintf("%.1e", p)))
  sprintf("%.3f", p)
}

draw_gene_mixed <- function(gene, rest, x, y, just_h = "center", vjust = 0.5, col = COL_BLK, fontsize = 5.40, default.units = "npc") {
  g1 <- textGrob(gene, gp = gpar(fontfamily = "Arial", fontface = "bold.italic", fontsize = fontsize, col = col))
  g2 <- textGrob(rest, gp = gpar(fontfamily = "Arial", fontface = "bold",        fontsize = fontsize, col = col))
  w1 <- convertWidth(grobWidth(g1), "mm", valueOnly = TRUE)
  w2 <- convertWidth(grobWidth(g2), "mm", valueOnly = TRUE)
  tot <- w1 + w2
  x_u <- unit(x, default.units)
  y_u <- unit(y, default.units)
  x_start <- if (just_h == "left") {
    x_u
  } else if (just_h == "right") {
    x_u - unit(tot, "mm")
  } else {
    x_u - unit(0.5 * tot, "mm")
  }
  grid.text(gene, x = x_start, y = y_u, just = c(0, vjust),
            gp = gpar(fontfamily = "Arial", fontface = "bold.italic", fontsize = fontsize, col = col))
  grid.text(rest, x = x_start + unit(w1, "mm"), y = y_u, just = c(0, vjust),
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = fontsize, col = col))
}

tr10_spec <- data.table(
  trait = c("spleenweight", "hind_leg_length", "knuckle", "boneweight", "hind_shin",
            "heartweight", "liverweight", "Biceps.brachii", "average_daily_gain", "headweight"),
  short = c("Spleen weight", "Hind leg length", "Knuckle", "Bone weight", "Hind shin",
            "Heart weight", "Liver weight", "Biceps brachii", "Average daily gain", "Head weight"),
  col   = c("#D62728", "#1D78B5", "#2CA02C", "#FB7E00", "#84CC16",
            "#6A3D9A", "#E8799B", "#38BDF8", "#D97706", "#475569")
)
tr10_col_map <- setNames(tr10_spec$col, tr10_spec$trait)

load_lap3_exons <- function() {
  ex_lap3 <- read_tsv_fast(file.path(SD_DIR, "lap3_exon_domain_map.tsv"))
  c_ls <- intersect(c("start", "exon_start", "bp_start", "start_bp"), names(ex_lap3))[1]
  c_le <- intersect(c("end", "exon_end", "bp_end", "end_bp"), names(ex_lap3))[1]
  c_sk <- intersect(c("in_skipped_cassette", "skipped", "is_skipped"), names(ex_lap3))[1]
  ex_lap3[, `:=`(es = as.numeric(get(c_ls)), ee = as.numeric(get(c_le)),
                 issk = if (!is.na(c_sk)) as.integer(get(c_sk)) == 1L else FALSE)]
  l_bp0 <- min(ex_lap3$es); l_bp1 <- max(ex_lap3$ee)
  ex_lap3[, `:=`(
    u0 = 2.25 + 4.10 * (es - l_bp0) / (l_bp1 - l_bp0),
    u1 = 2.25 + 4.10 * (ee - l_bp0) / (l_bp1 - l_bp0)
  )]
  ex_lap3[, `:=`(u0v = 0.5 * (u0 + u1) - pmax(0.055, 0.5 * (u1 - u0)),
                 u1v = 0.5 * (u0 + u1) + pmax(0.055, 0.5 * (u1 - u0)))]
  ex_lap3
}
