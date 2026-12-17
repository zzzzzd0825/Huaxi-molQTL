#!/usr/bin/env Rscript
# Figure S2b: Modality exclusivity fractions in joint mapping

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

exc_rows <- read_tsv_fast(file.path(PAL_DIR, "base_Fig2_i_1.tsv"))

dt_b <- copy(exc_rows[required_modality_under_LOO %in% QLEV])
dt_b[, `:=`(q_f = factor(required_modality_under_LOO, levels = rev(QLEV), labels = map_qdisp(rev(QLEV))),
            tis_lbl = factor(ifelse(tolower(tissue) == "liver", "Liver", "Muscle"),
                             levels = c("Muscle", "Liver")),
            v = as.numeric(unambiguous_signals))]
p_s3b <- ggplot(dt_b, aes(x = v, y = q_f, fill = tis_lbl)) +
  geom_col(position = position_dodge(0.72), width = 0.64, colour = NA) +
  geom_text(aes(label = trimws(format(v, big.mark = ","))), position = position_dodge(0.72), hjust = -0.10, size = 5.7 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c("Liver" = "#F18072", "Muscle" = "#80B1D2"),
                    breaks = c("Liver", "Muscle"), name = NULL) +
  scale_x_continuous(limits = c(0, 3450), breaks = c(0, 1000, 2000, 3000), labels = c("0", "1,000", "2,000", "3,000"), expand = c(0, 0)) +
  labs(x = "Modality-unique signals", y = NULL) +
  theme_supp() +
  theme(legend.position = "inside", legend.position.inside = c(0.97, 0.06), legend.justification = c(1, 0),
        legend.key.size = unit(2.0, "mm"), legend.text = element_text(size = 5.6, colour = "#000000"),
        axis.text.y = element_text(size = 6.0, face = "bold", colour = "#000000"),
        plot.margin = margin(1.5, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS2b", 87.8, 74.1, function() {
  print(p_s3b, newpage = FALSE)
})
