# Shared paths, data loaders, and subpanel PDF export helper

if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(scales)
  library(data.table)
  library(readxl)
})

WS_DIR      <- if (nzchar(Sys.getenv("HUAXI_PROJECT_ROOT", ""))) Sys.getenv("HUAXI_PROJECT_ROOT") else "/path/to/huaxi-molqtl"
AUX_ROOT <- if (nzchar(Sys.getenv("HUAXI_FIGURE_AUX_DIR", ""))) Sys.getenv("HUAXI_FIGURE_AUX_DIR") else "/path/to/huaxi-molqtl/results/figures/aux"
FIG_OUT_DIR  <- if (nzchar(Sys.getenv("HUAXI_FIG_OUT_DIR", ""))) Sys.getenv("HUAXI_FIG_OUT_DIR") else file.path(WS_DIR, "results", "figures")
OUT_ROOT    <- file.path(WS_DIR, "outputs")
PKG_DIR     <- file.path(OUT_ROOT, "manuscript_figures")
R_DIR       <- file.path(PKG_DIR, "R")
IGV_EXP_DIR <- file.path(PKG_DIR, "igv_exports")
XLSX_PATH   <- file.path(R_DIR, "figure_source_tables.xlsx")
PAL_DIR     <- file.path(OUT_ROOT, "figure_data", "data", "palette")

QLEV  <- c("eQTL", "exonQTL", "isoQTL", "sQTL", "stQTL", "apaQTL", "edQTL")
QDISP <- c(
  eQTL = "eQTL", exonQTL = "exonQTL", eeQTL = "exonQTL", exQTL = "exonQTL",
  isoQTL = "isoQTL", sQTL = "sQTL", stQTL = "stQTL",
  apaQTL = "apaQTL", edQTL = "edQTL", Joint = "Joint", `Joint+` = "Joint+"
)

TRAIT_FULL_MAP <- c(
  spleenweight            = "Spleen weight",
  liverweight             = "Liver weight",
  kidneyweight            = "Kidney weight",
  boneweight              = "Bone weight",
  heartweight             = "Heart weight",
  headweight              = "Head weight",
  lungweight              = "Lung weight",
  testisweight            = "Testis weight",
  penisweight             = "Penis weight",
  tailweight              = "Tail weight",
  liveweight              = "Live weight",
  cattlehide_weight       = "Hide weight",
  hideweight              = "Hide weight",
  carcass_indepth         = "Carcass depth",
  carcass_chest_indepth   = "Carcass chest depth",
  carcass_weight          = "Carcass weight",
  fat_coverage_rate       = "Fat coverage rate",
  fat_thickness           = "Backfat thickness",
  fat_weight              = "Carcass fat weight",
  striploin               = "Striploin",
  tenderloin              = "Tenderloin",
  knuckle                 = "Knuckle",
  chuck_tender            = "Chuck tender",
  ribeye                  = "Ribeye",
  loin__eye_muscle_area   = "Loin eye muscle area",
  eye_muscle_area         = "Loin eye muscle area",
  chuck                   = "Chuck",
  brisket                 = "Brisket weight",
  flank                   = "Flank weight",
  Neck_meat               = "Neck meat",
  neck_meat               = "Neck meat",
  neck_beef               = "Neck meat",
  high_rib                = "High rib",
  retail_meat             = "Retail meat",
  rump_meat               = "Rump meat",
  topside                 = "Topside",
  trim_meat               = "Trim meat",
  waist_meat_thickness    = "Waist meat thickness",
  hind_leg_circumference  = "Hind leg circumference",
  hind_leg_length         = "Hind leg length",
  hind_leg_thickness      = "Hind leg thickness",
  hind_leg_width          = "Hind leg width",
  hind_shin               = "Hind shin",
  fore_shin               = "Fore shin",
  body_length             = "Body length",
  withers_height          = "Withers height",
  chest_girth             = "Chest girth",
  chest_width             = "Chest width",
  rump_width              = "Rump width",
  hip_height              = "Hip height",
  average_daily_gain      = "Average daily gain",
  avg_daily_gain          = "Average daily gain",
  ADG                     = "Average daily gain",
  marbling                = "Marbling",
  Biceps.brachii          = "Biceps brachii",
  biceps.brachii          = "Biceps brachii",
  high_grade_meat         = "High-grade meat cut",
  dressing_percentage     = "Dressing percentage",
  net_meat_percentage     = "Net meat percentage",
  net_meat_weight         = "Net meat weight",
  lean_meat_percentage    = "Lean meat percentage",
  carcass_length          = "Carcass length",
  silver_side             = "Silverside",
  silverside              = "Silverside"
)

pretty_trait_full <- function(x) {
  vapply(as.character(x), function(s) {
    s0 <- trimws(s)
    if (s0 %in% names(TRAIT_FULL_MAP)) return(TRAIT_FULL_MAP[[s0]])
    s_low <- tolower(s0)
    if (s_low %in% names(TRAIT_FULL_MAP)) return(TRAIT_FULL_MAP[[s_low]])
    if (grepl("^[a-z]+weight$", s_low) && !grepl("_", s_low)) {
      prefix <- sub("weight$", "", s_low)
      return(paste0(toupper(substr(prefix, 1, 1)), substr(prefix, 2, nchar(prefix)), " weight"))
    }
    clean <- gsub("__+", " ", gsub("[._]+", " ", s0))
    paste0(toupper(substr(clean, 1, 1)), substr(clean, 2, nchar(clean)))
  }, character(1), USE.NAMES = FALSE)
}

read_tsv_fast <- function(path) {
  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    con <- gzfile(path, "rt", encoding = "UTF-8")
    on.exit(close(con), add = TRUE)
    data.table::as.data.table(utils::read.delim(con, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE))
  } else {
    data.table::fread(path, sep = "\t", data.table = TRUE, encoding = "UTF-8", showProgress = FALSE)
  }
}

load_xlsx_subtable <- function(sheet, sub_prefix = NULL) {
  df <- as.data.table(readxl::read_excel(XLSX_PATH, sheet = sheet, col_names = FALSE, .name_repair = "minimal"))
  idx <- 1L
  if (!is.null(sub_prefix)) {
    col1 <- as.character(df[[1]])
    hits <- which(!is.na(col1) & grepl(sub_prefix, col1, fixed = TRUE))
    if (length(hits)) idx <- hits[1L] + 1L
  } else {
    col1 <- as.character(df[[1]])
    if (!is.na(col1[1L]) && grepl("Table|Supplementary", col1[1L])) idx <- 2L
  }
  while (idx <= nrow(df) && sum(!is.na(as.character(df[idx, ]))) < 2L) idx <- idx + 1L
  if (!is.na(df[[1]][idx]) && grepl("^Table ", as.character(df[[1]][idx]))) idx <- idx + 1L
  while (idx <= nrow(df) && sum(!is.na(as.character(df[idx, ]))) < 2L) idx <- idx + 1L
  hdr <- as.character(unlist(df[idx, ]))
  valid_cols <- which(!is.na(hdr) & nzchar(trimws(hdr)))
  hdr <- trimws(hdr[valid_cols])
  sub_rows <- df[(idx + 1L):nrow(df), ..valid_cols]
  c1 <- as.character(sub_rows[[1]])
  c2 <- if (ncol(sub_rows) >= 2L) as.character(sub_rows[[2]]) else c1
  stop_at <- which(is.na(c1) | !nzchar(trimws(c1)) | is.na(c2) | grepl("^(Supplementary Table|Note|Alternative|Table S)", trimws(c1)))
  if (length(stop_at)) {
    first_stop <- stop_at[1L]
    if (first_stop <= 1L) return(data.table())
    sub_rows <- sub_rows[1:(first_stop - 1L)]
  }
  setnames(sub_rows, hdr)
  sub_rows
}

save_panel_pdf <- function(panel_id, width_mm, height_mm, draw_fn) {
  dir.create(FIG_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  pdf_p <- file.path(FIG_OUT_DIR, paste0(panel_id, ".pdf"))
  grDevices::cairo_pdf(
    filename = pdf_p,
    width    = width_mm / 25.4,
    height   = height_mm / 25.4,
    family   = "Arial",
    bg       = "white"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_fn()
  grDevices::dev.off()
  on.exit(NULL, add = FALSE)
  if (!file.exists(pdf_p) || file.info(pdf_p)$size <= 100L) {
    stop("Failed to write non-empty panel PDF: ", pdf_p)
  }
  cat(sprintf("[PANEL OK] %s -> %.1f x %.1f mm (%s)\n", panel_id, width_mm, height_mm, pdf_p))
  invisible(pdf_p)
}
