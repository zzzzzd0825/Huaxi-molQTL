#!/usr/bin/env Rscript
# Figure S1a: RNA-seq library depth and alignment rate QC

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

qc_rows <- read_tsv_fast(file.path(OUT_ROOT, "figure_data/rna_qc", "RNA_QC_summary.tsv"))

qc_sub <- qc_rows[group %in% c("liver", "muscle")]
qc_sub[, tis := factor(ifelse(group == "liver", "Liver\n(n = 302)", "Muscle\n(n = 430)"),
                       levels = c("Liver\n(n = 302)", "Muscle\n(n = 430)"))]
qc_sub[, col := ifelse(group == "liver", "#F18072", "#80B1D2")]
qc_sub[, mean_clean_read_pairs_million := as.numeric(total_clean_read_pairs) / as.numeric(samples) / 1e6]
stopifnot(all(is.finite(qc_sub$mean_clean_read_pairs_million)), all(qc_sub$mean_clean_read_pairs_million > 0))
p_s1b1 <- ggplot(qc_sub, aes(x = tis, y = mean_clean_read_pairs_million, fill = col)) +
  geom_col(width = 0.50, colour = NA) +
  geom_text(aes(label = sprintf("%.2f", mean_clean_read_pairs_million)),
            vjust = -0.35, size = 6.0 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_identity() +
  scale_y_continuous(limits = c(0, 48), breaks = c(0, 15, 30, 45), expand = c(0, 0)) +
  labs(x = NULL, y = "Mean clean pairs (million)") +
  theme_supp() +
  theme(axis.text.x = element_text(size = 5.6, face = "bold", lineheight = 0.90, colour = "#000000"),
        plot.margin = margin(1.8, 0.8, 1.0, 1.2, "mm"))

p_s1b2 <- ggplot(qc_sub, aes(x = tis, y = as.numeric(mean_alignment_rate_pct), fill = col)) +
  geom_col(width = 0.50, colour = NA) +
  geom_text(aes(label = sprintf("%.2f%%", as.numeric(mean_alignment_rate_pct))),
            vjust = -0.35, size = 6.0 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_identity() +
  scale_y_continuous(limits = c(0, 118), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  labs(x = NULL, y = "Mean alignment (%)") +
  theme_supp() +
  theme(axis.text.x = element_text(size = 5.6, face = "bold", lineheight = 0.90, colour = "#000000"),
        plot.margin = margin(1.8, 1.2, 1.0, 0.8, "mm"))

save_panel_pdf("FigS1a", 80.5, 39.3, function() {
  print(p_s1b1 + p_s1b2 + plot_layout(widths = c(0.50, 0.50)), newpage = FALSE)
})
