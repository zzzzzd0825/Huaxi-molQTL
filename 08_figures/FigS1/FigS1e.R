#!/usr/bin/env Rscript
# Figure S1e: Sequential discovery expansion beyond eQTL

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

s3b_dt <- data.table(
  tis_f = factor(c("Liver\n(19,221 mapped)", "Muscle\n(18,449 mapped)"),
                 levels = c("Muscle\n(18,449 mapped)", "Liver\n(19,221 mapped)")),
  eg    = c(3688L, 5463L),
  add_g = c(1964L, 2415L)
)
s3b_dt[, `:=`(tot_g = eg + add_g, pct_gain = 100.0 * add_g / eg)]
s3b_seg <- rbind(
  s3b_dt[, .(tis_f, seg = "eGenes (FDR \u2264 0.05)", xmin = 0, xmax = eg, xmid = 0.5 * eg,
             lbl = format(eg, big.mark = ","), tcol = "#FFFFFF")],
  s3b_dt[, .(tis_f, seg = "+ Other phenotypes", xmin = eg, xmax = tot_g, xmid = eg + 0.5 * add_g,
             lbl = paste0("+", trimws(format(add_g, big.mark = ","))), tcol = "#000000")]
)
s3b_seg[, `:=`(yi = as.numeric(tis_f),
               seg_f = factor(seg, levels = c("eGenes (FDR \u2264 0.05)", "+ Other phenotypes")))]
s3b_dt[, yi := as.numeric(tis_f)]
p_s1c <- ggplot() +
  geom_rect(data = s3b_seg, aes(xmin = xmin, xmax = xmax, ymin = yi - 0.26, ymax = yi + 0.26, fill = seg_f),
            colour = "#FFFFFF", linewidth = 0.45) +
  geom_text(data = s3b_seg, aes(x = xmid, y = yi, label = lbl, colour = tcol),
            size = 5.7 / .pt, fontface = "bold", family = "Arial") +
  geom_text(data = s3b_dt, aes(x = tot_g + 220, y = yi,
                               label = sprintf("%s\n(+%.1f%%)", trimws(format(tot_g, big.mark = ",")), pct_gain)),
            hjust = 0, vjust = 0.5, lineheight = 0.90, size = 5.6 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c("eGenes (FDR \u2264 0.05)" = "#475569", "+ Other phenotypes" = "#8CD0C3"), name = NULL) +
  scale_colour_identity() +
  scale_y_continuous(breaks = c(1, 2), labels = levels(s3b_dt$tis_f), limits = c(0.42, 2.68), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 10600), breaks = c(0, 3000, 6000, 9000), labels = c("0", "3,000", "6,000", "9,000"), expand = c(0, 0)) +
  labs(x = "Regulated genes discovered", y = NULL) +
  guides(fill = guide_legend(nrow = 1)) +
  theme_supp() +
  theme(legend.position = "top",
        legend.key.size = unit(2.0, "mm"),
        legend.text = element_text(size = 5.5, face = "bold", colour = "#000000"),
        legend.margin = margin(b = -0.8, unit = "mm"),
        axis.text.y = element_text(size = 5.7, face = "bold", lineheight = 0.90, colour = "#000000"),
        plot.margin = margin(1.2, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS1e", 85.1, 42.5, function() {
  print(p_s1c, newpage = FALSE)
})
