#!/usr/bin/env Rscript
# Figure S7g: PDB 1LAM functional sites partitioned by exon block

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
source(file.path(COMMON_DIR, "supp_common.R"))

df_hex <- read_tsv_fast(file.path(AUX_F6, "lam_hexamer_contacts.tsv"))

dt_hex <- copy(df_hex)[count > 0]
dt_hex[, metric_s := factor(ifelse(grepl("^Hex", metric), "Hexamer contacts", "Zn(II)-binding sites"),
                          levels = c("Zn(II)-binding sites", "Hexamer contacts"))]
dt_hex[, reg_f := factor(region, levels = c("E11-E13", "E8-E10", "E1-E7"))]
setorder(dt_hex, metric_s, -reg_f)
dt_hex[, xmax := cumsum(as.numeric(pct)), by = metric_s]
dt_hex[, xmin := xmax - as.numeric(pct)]
dt_hex[, xmid := 0.5 * (xmin + xmax)]
dt_hex[, fill_c := ifelse(region == "E1-E7", "#1D78B5", ifelse(region == "E8-E10", "#D62728", "#D97706"))]
dt_hex[, tcol := "#FFFFFF"]
dt_hex[, lbl_seg := ifelse(region == "E1-E7", sprintf("%d (retained)", count),
                  ifelse(region == "E8-E10", sprintf("%d (excised)", count), sprintf("%d (lost)", count)))]

p_s9d_bot <- ggplot(dt_hex, aes(y = metric_s)) +
geom_rect(aes(xmin = xmin, xmax = xmax, ymin = as.numeric(metric_s) - 0.42, ymax = as.numeric(metric_s) + 0.42, fill = fill_c),
          colour = "#FFFFFF", linewidth = 0.50) +
geom_text(aes(x = xmid, label = lbl_seg, colour = tcol), fontface = "bold", size = 5.4 / .pt, family = "Arial") +
scale_fill_identity() + scale_colour_identity() +
scale_x_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
scale_y_discrete(expand = expansion(add = 0.22)) +
labs(x = "PDB 1LAM functional sites partitioned by exon block (%)", y = NULL) +
theme_supp() +
theme(axis.text.y = element_text(size = 5.6, face = "bold", colour = "#000000"),
      axis.text.x = element_text(size = 5.5, colour = "#000000"),
      axis.title.x = element_text(size = 6.0, colour = "#000000"),
      plot.margin = margin(0.4, 2.5, 0.4, 0.8, "mm"))

save_panel_pdf("FigS7g", 112.4, 24.0, function() {
  print(p_s9d_bot, newpage = FALSE)
})
