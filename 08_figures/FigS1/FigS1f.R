#!/usr/bin/env Rscript
# Figure S1f: CattleGTEx Phase 1 gene-level replication rate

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

s13a_old <- load_xlsx_subtable("Table S3", "Table S3c")
q_13_raw <- c("eQTL", "exonQTL", "isoQTL", "sQTL", "stQTL", "apaQTL")
q_13_clean <- map_qdisp(q_13_raw)
dt_13a <- copy(s13a_old)
dt_13a[, `:=`(
  qm = factor(map_qdisp(molecular_phenotype), levels = rev(q_13_clean)),
  tis = factor(ifelse(tolower(tissue) == "liver", "Liver", "Muscle"), levels = c("Muscle", "Liver")),
  pct = as.numeric(shared_percent)
)]
p_s1f_cgx <- ggplot(dt_13a, aes(x = pct, y = qm, fill = tis)) +
  geom_col(position = position_dodge(0.70), width = 0.60, colour = NA) +
  geom_text(aes(x = pct + 1.5, label = sprintf("%.1f%%", pct)),
            position = position_dodge(0.70), hjust = 0, vjust = 0.5,
            size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c(Liver = "#F18072", Muscle = "#80B1D2"), breaks = c("Liver", "Muscle"), name = NULL) +
  scale_x_continuous(limits = c(0, 118), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  labs(x = "CattleGTEx gene replication (%)", y = NULL) +
  guides(fill = guide_legend(nrow = 1)) +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(1.9, "mm"),
        legend.text = element_text(size = 5.4, face = "bold", colour = "#000000"),
        legend.margin = margin(b = -0.8, unit = "mm"),
        axis.text.y = element_text(size = 5.6, face = "bold", colour = "#000000"),
        axis.title.x = element_text(size = 5.8, colour = "#000000"),
        plot.margin = margin(1.0, 1.4, 0.8, 1.0, "mm"))

save_panel_pdf("FigS1f", 87.3, 42.5, function() {
  print(p_s1f_cgx, newpage = FALSE)
})
