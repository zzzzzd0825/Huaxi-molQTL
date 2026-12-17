#!/usr/bin/env Rscript
# Figure S5b: Regional gene colocalization around SMDT1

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

ncol <- read_tsv_fast(file.path(SMDT_DATA, "neighbor_coloc_hindleg.tsv"))

nc_agg <- ncol[, .(h4 = max(as.numeric(PP.H4)), h3 = as.numeric(PP.H3[which.max(as.numeric(PP.H4))])), by = .(gene, tissue, modality)]
setorder(nc_agg, h4)
nc_top <- copy(nc_agg[max(1L, .N - 11L):.N])
nc_top[, `:=`(idx = .N:1, ylb = sprintf("%s | %s %s", gene, ifelse(tolower(tissue) == "muscle", "Muscle", "Liver"), map_qdisp(modality)))]
nc_m <- melt(nc_top, id.vars = c("idx", "ylb", "gene"), measure.vars = c("h4", "h3"), variable.name = "hyp", value.name = "pp")
nc_m[, hyp_lbl := ifelse(hyp == "h4", "PP.H4 (shared)", "PP.H3 (distinct)")]
p_s6c <- ggplot(nc_m, aes(x = pp, y = factor(idx, levels = rev(nc_top$idx)), fill = hyp_lbl)) +
  geom_vline(xintercept = 0.8, colour = "#475569", alpha = 0.82, linewidth = 0.38) +
  geom_col(position = position_dodge(0.72), width = 0.62, colour = NA) +
  scale_fill_manual(values = c("PP.H4 (shared)" = "#8CD0C3", "PP.H3 (distinct)" = "#F18072"), name = NULL) +
  scale_y_discrete(breaks = as.character(nc_top$idx), labels = nc_top$ylb) +
  coord_cartesian(xlim = c(0, 1.08)) + scale_x_continuous(expand = c(0, 0)) +
  labs(x = "Posterior probability (PP.H4 / PP.H3)", y = NULL) +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(2.0, "mm"), legend.text = element_text(size = 5.8, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"),
        axis.text.y = element_text(size = 5.6, face = "bold", colour = "#000000"), plot.margin = margin(1.2, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS5b", 86.0, 49.4, function() {
  print(p_s6c, newpage = FALSE)
})
