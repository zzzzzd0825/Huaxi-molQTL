#!/usr/bin/env Rscript
# Figure S7f: Per-residue AlphaFold C-alpha pLDDT along LAP3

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

plddt_r <- read_tsv_fast(file.path(LAP3_BASE, "figures", "lap3_phylogeny_data", "source_data", "af_p00727_ca_plddt.tsv"))

dt_c <- copy(plddt_r)
dt_c[, `:=`(rx = as.numeric(resi), rp = as.numeric(plddt),
          seg = factor(ifelse(as.numeric(resi) <= 287, "Exons 1\u20137 retained", ifelse(as.numeric(resi) <= 394, "Exons 8\u201310 excised", "Exons 11\u201313 lost")),
                       levels = c("Exons 1\u20137 retained", "Exons 8\u201310 excised", "Exons 11\u201313 lost")))]
p_s9c <- ggplot(dt_c, aes(x = rx, y = rp, colour = seg)) +
annotate("rect", xmin = 1, xmax = 287, ymin = -Inf, ymax = Inf, fill = "#A6CEE3", alpha = 0.22) +
annotate("rect", xmin = 288, xmax = 394, ymin = -Inf, ymax = Inf, fill = "#FA9B99", alpha = 0.30) +
annotate("rect", xmin = 395, xmax = 519, ymin = -Inf, ymax = Inf, fill = "#FEDFB8", alpha = 0.30) +
geom_hline(yintercept = 90, colour = "#64748B", linewidth = 0.36) +
geom_line(linewidth = 0.70) +
scale_colour_manual(values = setNames(c("#1D78B5", "#D62728", "#D97706"), c("Exons 1\u20137 retained", "Exons 8\u201310 excised", "Exons 11\u201313 lost")), name = NULL) +
scale_x_continuous(limits = c(1, 519), expand = c(0.01, 0)) +
scale_y_continuous(limits = c(25, 102)) +
labs(x = "Wild-type LAP3 residue index (1\u2013519 aa)", y = "C\u03b1 pLDDT") +
theme_supp() +
theme(legend.position = "inside", legend.position.inside = c(0.84, 0.26),
      legend.key.size = unit(2.2, "mm"), legend.text = element_text(size = 5.6, face = "bold", colour = "#000000"),
      axis.title.x = element_text(size = 6.2, colour = "#000000"),
      axis.title.y = element_text(size = 6.2, colour = "#000000"),
      plot.margin = margin(1.5, 1.5, 1.0, 1.2, "mm"))

p_s9c <- p_s9c + theme(legend.position = "top", legend.key.size = unit(1.7, "mm"),
                       legend.text = element_text(size = 5.1, face = "bold", colour = "#000000"),
                       legend.margin = margin(b = -0.8, unit = "mm")) + guides(colour = guide_legend(ncol = 1))

save_panel_pdf("FigS7f", 60.4, 57.8, function() {
  print(p_s9c, newpage = FALSE)
})
