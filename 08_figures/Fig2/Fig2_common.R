#!/usr/bin/env Rscript
# Shared helpers, palettes, and theme for Main Figure 2 subpanel scripts (Fig2a-Fig2i)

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
  library(jsonlite)
})

if (!file.exists(XLSX_PATH)) XLSX_PATH <- file.path(R_DIR, "figure_source_tables.xlsx")

MOD_ORD <- c("eQTL", "exonQTL", "isoQTL", "sQTL", "stQTL", "apaQTL", "edQTL", "Cross-modality")
MOD_COL <- c(
  eQTL    = "#CC625F",
  exonQTL = "#F9B063",
  isoQTL  = "#D2AD50",
  sQTL    = "#748EBB",
  stQTL   = "#5F9856",
  apaQTL  = "#8D5FA3",
  edQTL   = "#8CD0C3",
  `Cross-modality` = "#83C297"
)
norm_qtl <- function(x) {
  y <- as.character(x)
  y[y %in% c("exonQTL", "eeQTL", "exQTL")] <- "exonQTL"
  y[y == "splice"] <- "sQTL"
  y[y %in% c("Joint", "Joint+")] <- "Cross-modality"
  y
}

CAT_COL <- c(
  "Carcass cuts"         = "#80B1D2",
  "Organ weights"        = "#BCB9D8",
  "Skeletal & body size" = "#C4E3CC",
  "Growth & efficiency"  = "#FAF5B5",
  "Meat quality & fat"   = "#FCC3B4"
)

TRAIT_CAT_LOOKUP <- c(
  striploin = "Carcass cuts", tenderloin = "Carcass cuts", rump_meat = "Carcass cuts",
  topside = "Carcass cuts", knuckle = "Carcass cuts", fore_shin = "Carcass cuts",
  hind_shin = "Carcass cuts", Biceps.brachii = "Carcass cuts", retail_meat = "Carcass cuts",
  trim_meat = "Carcass cuts", net_meat_weight = "Carcass cuts", waist_meat_thickness = "Carcass cuts",
  high_rib = "Carcass cuts", silver_side = "Carcass cuts", chuck = "Carcass cuts",
  brisket = "Carcass cuts", flank = "Carcass cuts", neck_beef = "Carcass cuts",
  spleenweight = "Organ weights", heartweight = "Organ weights", liverweight = "Organ weights",
  lungweight = "Organ weights", kidneyweight = "Organ weights", testisweight = "Organ weights",
  penisweight = "Organ weights",
  boneweight = "Skeletal & body size", tailweight = "Skeletal & body size", headweight = "Skeletal & body size",
  carcass_length = "Skeletal & body size", carcass_indepth = "Skeletal & body size",
  carcass_chest_indepth = "Skeletal & body size", hind_leg_length = "Skeletal & body size",
  hind_leg_circumference = "Skeletal & body size", hind_leg_thickness = "Skeletal & body size",
  hind_leg_width = "Skeletal & body size",
  average_daily_gain = "Growth & efficiency", liveweight = "Growth & efficiency",
  carcass_weight = "Growth & efficiency", dressing_percentage = "Growth & efficiency",
  cattlehide_weight = "Growth & efficiency",
  fat_coverage_rate = "Meat quality & fat", marbling = "Meat quality & fat"
)

theme_f2 <- function(base_pt = 5.8) {
  theme_classic(base_size = base_pt, base_family = "Arial") +
    theme(
      text              = element_text(family = "Arial", colour = "#000000"),
      plot.title        = element_blank(),
      plot.subtitle     = element_blank(),
      axis.title        = element_text(family = "Arial", size = 5.55, face = "bold", colour = "#000000"),
      axis.text         = element_text(family = "Arial", size = 5.35, colour = "#000000"),
      axis.line         = element_line(colour = "#000000", linewidth = 0.36),
      axis.ticks        = element_line(colour = "#000000", linewidth = 0.30),
      axis.ticks.length = unit(0.80, "mm"),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      legend.text       = element_text(family = "Arial", size = 5.35, colour = "#000000"),
      legend.title      = element_blank(),
      legend.key.size   = unit(2.1, "mm"),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      strip.background  = element_blank(),
      strip.text        = element_blank(),
      panel.grid        = element_blank(),
      panel.background  = element_blank(),
      plot.background   = element_blank(),
      plot.margin       = margin(1.0, 1.2, 0.8, 1.0, "mm")
    )
}

load_fig2_s10d <- function() {
  s10d <- load_xlsx_subtable("Table S8", "Table S8d")
  gmap <- jsonlite::fromJSON(file.path(OUT_ROOT, "figure_data/coloc_summary", "gtf_gene_transcript_map.json"))$genes
  sym_lu <- vapply(gmap, function(z) z$symbol, character(1))

  s10d[, gsym := ifelse(gene_id %in% names(sym_lu), sym_lu[gene_id], sub("ENSBTAG0+", "G", gene_id))]
  s10d[, qtl_c := norm_qtl(qtl)]
  s10d[, tis_c := ifelse(tolower(tissue) == "liver", "Liver", "Muscle")]
  s10d[, cat_c := ifelse(trait %in% names(TRAIT_CAT_LOOKUP), TRAIT_CAT_LOOKUP[trait], "Carcass cuts")]
  s10d[, h4 := as.numeric(pairwise_H4)]
  s10d[, m_gae := as.numeric(moloc_GAE_PPA)]
  s10d[, m_gash := as.numeric(moloc_GA_shared_probability)]
  s10d[, m_notE := pmax(0, m_gash - m_gae)]
  s10d[, hypr_na := !is.finite(as.numeric(hypr_GAE_max_PP)) & !is.finite(as.numeric(hypr_GA_max_PP))]
  s10d[, hypr := fifelse(is.finite(as.numeric(hypr_GAE_max_PP)), as.numeric(hypr_GAE_max_PP),
                         fifelse(is.finite(as.numeric(hypr_GA_max_PP)), as.numeric(hypr_GA_max_PP), NA_real_))]
  s10d
}
