#!/usr/bin/env Rscript
# Figure S4c: 401-bp scATAC accessibility track centered at chr6:37,183,090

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

prof <- read_tsv_fast(file.path(AG2_RES, "armB_lap3_37183090_401bp_profile.tsv"))

dt_10d <- copy(prof)
dt_10d[, `:=`(x = as.numeric(rel_bp), y = as.numeric(delta_alt_minus_ref), cfull = cell_concise_lbl(cell_label))]
setorder(dt_10d, cfull, x)
p_s10d <- ggplot(dt_10d, aes(x = x, y = y, colour = cfull)) +
  geom_hline(yintercept = 0, colour = "#CBD5E1", linewidth = 0.36) +
  geom_vline(xintercept = 0, colour = "#000000", linewidth = 0.40) +
  geom_line(linewidth = 0.62) +
  scale_colour_manual(values = setNames(c("#CC625F", "#748EBB", "#80B1D2", "#8D5FA3", "#D2AD50", "#5F9856"),
                                        cell_concise_lbl(c("Satellite cell (MuSC)", "Type I myofiber", "Type II myofiber", "Muscle FAP", "Liver hepatocyte", "Muscle endothelial"))),
                      name = NULL) +
  coord_cartesian(xlim = c(-200, 200), ylim = c(-0.78, 0.12)) +
  scale_x_continuous(breaks = c(-200, -100, 0, 100, 200), labels = fmt_minus(c("-200", "-100", "0", "100", "200"))) +
  scale_y_continuous(breaks = c(-0.75, -0.50, -0.25, 0), labels = fmt_minus(c("-0.75", "-0.50", "-0.25", "0.00"))) +
  labs(x = "Offset from chr6:37,183,090 (bp)", y = "\u0394 scATAC (Alternative \u2212 Reference)") +
  theme_supp() +
  theme(legend.position = "inside", legend.position.inside = c(0.96, 0.05), legend.justification = c(1, 0),
        legend.key.size = unit(1.8, "mm"), legend.text = element_text(size = 5.25, colour = "#000000"),
        axis.title.y = element_text(size = 6.0, colour = "#000000"),
        plot.margin = margin(1.2, 1.5, 0.8, 1.2, "mm"))

save_panel_pdf("FigS4c", 175.7, 69.7, function() {
  print(p_s10d, newpage = FALSE)
})
