#!/usr/bin/env Rscript
# Figure S6b: TargetP-2.0 localization scores for full-length vs truncated EMRE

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

tp <- read_tsv_fast(file.path(SMDT_STRUCT, "targetp_web_observed_summary.tsv"))

seq_m <- c(reference = "Reference\n(107 aa)", skip = "Alternative\n(60 aa)", shuffle_seed20261110 = "Shuffled control\n(60 aa)")
tp[, lbl := factor(ifelse(sequence %in% names(seq_m), seq_m[sequence], sequence), levels = seq_m)]
tp_m <- melt(tp, id.vars = "lbl", measure.vars = c("mTP", "SP", "other"), variable.name = "cls", value.name = "prob")
tp_m[, `:=`(prob = as.numeric(prob), cls_f = factor(cls, levels = c("other", "SP", "mTP"),
                                                    labels = c("Other", "Signal peptide", "Mitochondrial transit peptide")))]
p_s7b <- ggplot(tp_m, aes(x = lbl, y = prob, fill = cls_f)) +
  geom_col(width = 0.48, colour = "#FFFFFF", linewidth = 0.35) +
  geom_text(data = tp_m[cls == "mTP"], aes(y = prob * 0.5, label = sprintf("%.3f", prob)),
            size = 5.8 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c("Mitochondrial transit peptide" = "#8CD0C3", "Signal peptide" = "#F9B063", "Other" = "#D7D7D5"), name = NULL) +
  scale_y_continuous(limits = c(0, 1.12), breaks = c(0, 0.25, 0.5, 0.75, 1.0), expand = c(0, 0)) +
  labs(x = NULL, y = "TargetP-2.0 probability") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(2.0, "mm"), legend.text = element_text(size = 5.5, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"), axis.text.x = element_text(size = 5.8, face = "bold", lineheight = 0.90, colour = "#000000"),
        plot.margin = margin(1.2, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS6b", 80.5, 67.5, function() {
  print(p_s7b, newpage = FALSE)
})
