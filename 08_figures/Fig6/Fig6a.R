#!/usr/bin/env Rscript
# Figure 6a: Three-species LAP3 exon conservation and NMD premature stop codon

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig6_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig6",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig6")
  )) {
    if (file.exists(file.path(cand, "Fig6_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig6 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig6_common.R"))

df_hom <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws4_species_exon_nmd_homology.tsv"))
df_3sp <- read_tsv_fast(file.path(PHY_SD, "lap3_3species_splice_ptc.tsv"))
draw_6c <- function() {
  pushViewport(viewport(x = 0.01, y = 0.77, width = 0.98, height = 0.22, just = c("left", "bottom"),
                        xscale = c(0, 11.4), yscale = c(0, 2.55)))
  grid.text("11/11 conserved internal exons (exon / nt)", x = 5.7, y = 2.42, just = c("center", "top"),
            default.units = "native", gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.35, col = COL_INK))
  hom_int <- df_hom[exon_num %in% paste0("E", 2:12)]
  for (i in seq_len(nrow(hom_int))) {
    rw <- hom_int[i]; sk <- (rw$role_in_317nt_skip == "SKIPPED")
    ex_idx_str <- sub("^E", "", as.character(rw$exon_num))
    grid.rect(x = i - 0.30, y = 0.85, width = 0.90, height = 1.25, default.units = "native",
              gp = gpar(fill = if (sk) "#FEE2E2" else "#E0F2FE", col = if (sk) COL_CRIM else COL_BLUE, lwd = 0.42))
    grid.text(ex_idx_str, x = i - 0.30, y = 1.16, just = "center", default.units = "native",
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = "#000000"))
    grid.text(as.character(rw$cattle_ENSBTAT00000007860_len), x = i - 0.30, y = 0.54, just = "center", default.units = "native",
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = "#000000"))
  }
  popViewport()

  pushViewport(viewport(x = 0.01, y = 0.24, width = 0.98, height = 0.52, just = c("left", "bottom"),
                        xscale = c(-74, 238), yscale = c(-0.22, 3.74)))
  grid.rect(x = 67.5, y = 1.66, width = 135, height = 2.84, default.units = "native",
            gp = gpar(fill = "#FEE2E2", alpha = 0.45, col = NA))
  sp_y <- c(2.52, 1.50, 0.48)
  for (ri in seq_len(nrow(df_3sp))) {
    r <- df_3sp[ri]; yy <- sp_y[ri]
    sp_lbl <- if (r$species == "Human") "Human\n(EIF4A3+)" else r$species
    grid.text(sp_lbl, x = -72, y = yy, just = c("left", "center"), default.units = "native",
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, lineheight = 0.88, col = "#000000"))
    grid.rect(x = -12, y = yy, width = 24, height = 0.40, default.units = "native", gp = gpar(fill = "#BFDBFE", col = COL_BLUE, lwd = 0.48))
    grid.rect(x = 40,  y = yy, width = 80, height = 0.40, default.units = "native", gp = gpar(fill = "#E8EEF5", col = "#475569", lwd = 0.48))
    grid.rect(x = 135, y = yy, width = 110, height = 0.40, default.units = "native", gp = gpar(fill = "#F1F5F9", col = "#475569", lwd = 0.48))
    grid.rect(x = 212.5, y = yy, width = 45, height = 0.40, default.units = "native", gp = gpar(fill = "#CBD5E1", col = "#475569", lwd = 0.48))
  }
  grid.lines(x = c(80, 80),   y = c(0.24, 3.08),  default.units = "native", gp = gpar(col = "#64748B", lwd = 0.62))
  grid.lines(x = c(135, 135), y = c(-0.04, 3.08), default.units = "native", gp = gpar(col = "#F87171", lwd = 0.55))
  grid.lines(x = c(190, 190), y = c(-0.04, 3.08), default.units = "native", gp = gpar(col = "#000000", lwd = 0.72))
  grid.text("Exon 11|12",      x = 80,  y = 3.22, just = c("center", "bottom"), default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))
  grid.text("\u221255 nt",  x = 135, y = 3.22, just = c("center", "bottom"), default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))
  grid.text("Exon 12|13",     x = 194, y = 3.22, just = c("center", "bottom"), default.units = "native",
            gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))

  for (ri in seq_len(nrow(df_3sp))) {
    r <- df_3sp[ri]; yy <- sp_y[ri]
    dist_ejc <- as.numeric(r$dist_to_e11_e12_ejc_nt)
    px <- 190.0 - dist_ejc - 3.0
    grid.text("Exon 7", x = -12, y = yy, default.units = "native", gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))
    if (ri == 1L) {
      grid.text("Exon 11", x = 35,  y = yy, default.units = "native", gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))
      grid.text("Exon 12", x = 112, y = yy, default.units = "native", gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))
      grid.text("Exon 13", x = 212.5, y = yy, default.units = "native", gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))
    }
    grid.lines(x = c(px, px), y = c(yy - 0.22, yy + 0.22), default.units = "native", gp = gpar(col = COL_CRIM, lwd = 1.30))
    tga_x <- if (px < 80) 64 else 94
    tga_j <- if (px < 80) c("right", "bottom") else c("left", "bottom")
    grid.text("TGA", x = tga_x, y = yy + 0.27, just = tga_j, default.units = "native",
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))

    y_dist <- yy - 0.40
    grid.lines(x = c(px, 146),  y = c(y_dist, y_dist), default.units = "native", gp = gpar(col = COL_CRIM, lwd = 0.65))
    grid.lines(x = c(179, 190), y = c(y_dist, y_dist), default.units = "native", gp = gpar(col = COL_CRIM, lwd = 0.65))
    grid.lines(x = c(px, px),   y = c(y_dist - 0.06, y_dist + 0.08), default.units = "native", gp = gpar(col = COL_CRIM, lwd = 0.65))
    grid.lines(x = c(190, 190), y = c(y_dist - 0.06, y_dist + 0.08), default.units = "native", gp = gpar(col = COL_CRIM, lwd = 0.65))
    grid.text(sprintf("\u2212%d nt", round(dist_ejc)), x = 162.5, y = y_dist, just = "center", default.units = "native",
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.25, col = "#000000"))
  }
  popViewport()

  pushViewport(viewport(x = 0.01, y = 0.00, width = 0.98, height = 0.22, just = c("left", "bottom"),
                        xscale = c(0, 105), yscale = c(0, 4.1)))
  grid.rect(x = 60.0, y = 1.60, width = 88.0, height = 3.05, default.units = "native",
            gp = gpar(fill = "#E8EDF3", col = COL_BORDER, lwd = 0.38))
  grid.rect(x = 22.8, y = 1.60, width = 10.0, height = 3.05, default.units = "native",
            gp = gpar(fill = "#DBEAFE", col = NA))
  grid.text("+2 nt frameshift peptides (Exon 7 | Exon 11 \u2192 Exon 11/12 TGA*)", x = 52.5, y = 3.92, just = c("center", "top"),
            default.units = "native", gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = "#000000"))
  aa_y <- c(2.55, 1.60, 0.65)
  sp_nm <- c("Cattle", "Human", "Mouse")
  for (ri in seq_len(nrow(df_3sp))) {
    sq <- as.character(df_3sp$skip_e11_aa[ri])
    fmt <- paste0(substr(sq, 1, 4), "|", substr(sq, 5, nchar(sq)))
    grid.text(sp_nm[ri], x = 0.2, y = aa_y[ri], just = c("left", "center"), default.units = "native",
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = "#000000"))
    grid.text(fmt, x = 18.0, y = aa_y[ri], just = c("left", "center"), default.units = "native",
              gp = gpar(fontfamily = "Arial", fontface = "bold", fontsize = 5.30, col = "#000000"))
  }
  popViewport()
}

save_panel_pdf("Fig6a", 88.6, 52.9, function() {
  grid.newpage(); grid.rect(gp = gpar(fill = "#FFFFFF", col = NA)); draw_6c()
})
