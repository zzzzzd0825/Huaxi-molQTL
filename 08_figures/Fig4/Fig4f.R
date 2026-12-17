#!/usr/bin/env Rscript
# Figure 4f: Reference vs truncated EMRE 2D secondary structure map

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig4_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig4",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig4")
  )) {
    if (file.exists(file.path(cand, "Fig4_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig4 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig4_common.R"))

tp_rows <- read_tsv_fast(file.path(SM_AF3, "targetp_web_observed_summary.tsv"))
read_zip_csv <- function(zip_path, inner_name) {
  con <- unz(zip_path, inner_name)
  lines <- readLines(con, warn = FALSE)
  close(con)
  data.table::fread(text = paste(lines, collapse = "\n"), strip.white = TRUE)
}
nsp_zip <- file.path(SM_AF3, "netsurfp_results.zip")
nsp_ref <- read_zip_csv(nsp_zip, "0000_reference/0000_reference.csv")[, .(pos = as.numeric(n), pH = as.numeric(`p[q3_H]`))]
nsp_alt <- read_zip_csv(nsp_zip, "0001_skip/0001_skip.csv")[, .(pos = as.numeric(n), pH = as.numeric(`p[q3_H]`))]
stopifnot(nrow(nsp_ref) == 107L, nrow(nsp_alt) == 60L)

imap_txt  <- paste(readLines(file.path(SM_AF3, "interface_mapping_summary.json"), warn = FALSE), collapse = " ")
imap_m    <- regmatches(imap_txt, regexpr('"unique_bovine_emre_contact_positions_5A"\\s*:\\s*\\[[^\\]]+\\]', imap_txt, perl = TRUE))
contacts_34 <- as.integer(strsplit(gsub(".*\\[|\\]|\\s", "", imap_m, perl = TRUE), ",")[[1]])
stopifnot(length(contacts_34) == 34L)

dt_c34 <- data.table(pos = contacts_34)
tp_ref <- as.numeric(tp_rows[sequence == "reference"]$mTP[1])
tp_alt <- as.numeric(tp_rows[sequence == "skip"]$mTP[1])

pH_y0 <- 4.55; pH_h <- 1.80
nsp_ref[, yv := pH_y0 + pH_h * pH]
nsp_alt[, yv := pH_y0 + pH_h * pH]

pe <- ggplot() +
  annotate("rect", xmin = 38.5, xmax = 107.5, ymin = 0.55, ymax = 7.04, fill = "#FA9B99", alpha = 0.11) +
  annotate("rect", xmin = 64.5, xmax = 84.5,  ymin = 0.55, ymax = 7.04, fill = "#FEDFB8", alpha = 0.38) +
  annotate("segment", x = 38.5, xend = 38.5, y = 0.55, yend = 7.04, colour = "#94A3B8", linewidth = 0.36) +
  annotate("text", x = 64.0, y = 7.90, label = "Inner membrane (65\u201384)", hjust = 0.5, vjust = 0.5,
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("segment", x = 67.0, xend = 67.0, y = 7.10, yend = 7.64, colour = "#B45309", linewidth = 0.32) +
  annotate("text", x = 19.0, y = 7.30, label = "Matrix (1\u201364)", hjust = 0.5, vjust = 0.5,
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("text", x = 107.0, y = 7.34, label = "Intermembrane\nspace", hjust = 1, vjust = 0.5,
           size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 0.90) +
  annotate("segment", x = c(1, 94), xend = c(65, 107), y = c(6.72, 6.72), yend = c(6.72, 6.72), colour = "#64748B", linewidth = 0.48) +
  annotate("rect", xmin = 65, xmax = 94, ymin = 6.53, ymax = 6.91, fill = "#1D78B5", colour = "#000000", linewidth = 0.32) +
  annotate("text", x = 79.5, y = 6.72, label = "65\u201394 \u03b1-helix", hjust = 0.5, vjust = 0.5,
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#FFFFFF") +
  annotate("segment", x = 1, xend = 107, y = pH_y0, yend = pH_y0, colour = "#94A3B8", linewidth = 0.35) +
  annotate("segment", x = 1, xend = 107, y = pH_y0 + 0.5 * pH_h, yend = pH_y0 + 0.5 * pH_h,
           colour = "#E2E8F0", linewidth = 0.30) +
  geom_ribbon(data = nsp_ref, aes(x = pos, ymin = pH_y0, ymax = yv), fill = "#1D78B5", alpha = 0.24) +
  geom_line(data = nsp_ref, aes(x = pos, y = yv), colour = "#1D78B5", linewidth = 0.65) +
  geom_line(data = nsp_alt, aes(x = pos, y = yv), colour = "#E31A1C", linewidth = 0.58) +
  geom_point(data = nsp_alt[pos == 60], aes(x = pos, y = yv), colour = "#E31A1C", size = 1.25) +
  annotate("segment", x = 1.5, xend = 5.5, y = 6.24, yend = 6.24, colour = "#1D78B5", linewidth = 0.72) +
  annotate("text", x = 6.8, y = 6.24, label = "Reference", hjust = 0, vjust = 0.5,
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("segment", x = 1.5, xend = 5.5, y = 5.84, yend = 5.84, colour = "#E31A1C", linewidth = 0.65) +
  annotate("text", x = 6.8, y = 5.84, label = "Alternative", hjust = 0, vjust = 0.5,
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("text", x = 51.0, y = 6.26, hjust = 0.5, vjust = 0.5, lineheight = 0.90,
           label = sprintf("Targeting:\n%.2f \u2192 %.2f", tp_ref, tp_alt),
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("segment", x = 0.5, xend = 107.5, y = 4.14, yend = 4.14, colour = "#CBD5E1", linewidth = 0.30) +
  annotate("rect", xmin = 1, xmax = 38.5, ymin = 3.30, ymax = 3.80, fill = "#A6CEE3", colour = "#000000", linewidth = 0.30) +
  annotate("rect", xmin = 38.5, xmax = 107, ymin = 3.30, ymax = 3.80, fill = "#1D78B5", colour = "#000000", linewidth = 0.30) +
  annotate("text", x = 19.7, y = 3.55, label = "Shared 1\u201338", size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("text", x = 72.8, y = 3.55, label = "EMRE 39\u2013107", size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#FFFFFF") +
  annotate("rect", xmin = 1, xmax = 38.5, ymin = 2.30, ymax = 2.80, fill = "#A6CEE3", colour = "#000000", linewidth = 0.30) +
  annotate("rect", xmin = 38.5, xmax = 60, ymin = 2.30, ymax = 2.80, fill = "#E31A1C", colour = "#000000", linewidth = 0.30) +
  annotate("rect", xmin = 60.5, xmax = 107, ymin = 2.30, ymax = 2.80, fill = "#FEE2E2", colour = "#FCA5A5", linewidth = 0.28) +
  annotate("text", x = 49.2, y = 2.55, label = "39\u201360", size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#FFFFFF") +
  annotate("text", x = 63.5, y = 2.55, label = "* PTC (61)", hjust = 0, size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("segment", x = 48, xend = 65, y = 1.65, yend = 1.65, colour = "#CBD5E1", linewidth = 0.55) +
  annotate("segment", x = 84, xend = 107, y = 1.65, yend = 1.65, colour = "#CBD5E1", linewidth = 0.55) +
  annotate("rect", xmin = 65, xmax = 84, ymin = 1.43, ymax = 1.87, fill = "#1D78B5", colour = "#000000", linewidth = 0.30) +
  annotate("text", x = 74.5, y = 1.65, label = "65\u201384", size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#FFFFFF") +
  annotate("text", x = 1.8, y = 1.65, label = "No transmembrane\nhelix", hjust = 0, vjust = 0.5, lineheight = 0.88,
           size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("segment", x = 1, xend = 107, y = 0.85, yend = 0.85, colour = "#CBD5E1", linewidth = 0.45) +
  geom_rect(data = dt_c34, aes(xmin = pos - 0.35, xmax = pos + 0.35, ymin = 0.60, ymax = 1.10), fill = "#6A3D9A", colour = NA) +
  annotate("text", x = 35.0, y = 0.85, label = "0/34", hjust = 1, size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_x_continuous(breaks = c(1, 38, 60, 84, 107), limits = c(0, 110), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = c(0.85, 1.65, 2.55, 3.55, 5.45, 6.72),
                     labels = c("PDB 6O5B \u2264 5 \u00c5", "Transmembrane\nhelix", "Alternative\n(60 aa, frameshift)", "Reference\n(107 aa)", "\u03b1-helix\nprobability", "Secondary\nstructure"),
                     limits = c(0.45, 8.12), expand = c(0, 0)) +
  labs(x = "Bovine SMDT1 precursor residue (aa)", y = NULL) +
  theme_f4(5.9) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = 5.30, face = "bold", colour = "#000000", lineheight = 0.88, margin = margin(r = 1.5, unit = "mm")),
        axis.text.x = element_text(size = 5.35, colour = "#000000"),
        axis.title.x = element_text(size = 5.55, colour = "#000000"),
        plot.margin = margin(0.6, 1.4, 0.4, 0.3, "mm"))

save_panel_pdf("Fig4f", 66.6, 52.4, function() {
  print(pe, newpage = FALSE)
})
