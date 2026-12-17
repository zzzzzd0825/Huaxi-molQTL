#!/usr/bin/env Rscript
# Figure S1g: Genome-wide CattleGTEx allelic concordance and pi1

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

q_13_raw <- c("eQTL", "exonQTL", "isoQTL", "sQTL", "stQTL", "apaQTL")
q_13_clean <- map_qdisp(q_13_raw)

gw_rep <- read_tsv_fast(file.path(CGX_GW_DIR, "Table_S3g_genomewide_lead_CattleGTEx_replication.tsv"))
gw_sub <- copy(gw_rep[local_qtl %in% q_13_raw & tissue %in% c("liver", "muscle")])
gw_sub[, `:=`(
  qm = factor(map_qdisp(local_qtl), levels = rev(q_13_clean)),
  tis = factor(ifelse(tissue == "liver", "Liver", "Muscle"), levels = c("Muscle", "Liver")),
  conc = 100.0 * as.numeric(direction_concordant_all_tested) / as.numeric(tested_pairs),
  pr = as.numeric(pearson_r),
  pi1 = as.numeric(official_qvalue_pi1)
)]
p_s1g1 <- ggplot(gw_sub, aes(x = conc, y = qm, fill = tis)) +
  geom_vline(xintercept = 50, colour = "#94A3B8", linewidth = 0.35) +
  geom_col(position = position_dodge(0.70), width = 0.60, colour = NA) +
  geom_text(aes(x = conc + 1.2, label = sprintf("%.1f%%", conc)),
            position = position_dodge(0.70), hjust = 0, vjust = 0.5,
            size = 5.20 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c(Liver = "#F18072", Muscle = "#80B1D2"), breaks = c("Liver", "Muscle"), name = NULL) +
  scale_x_continuous(limits = c(0, 118), breaks = c(0, 50, 100), expand = c(0, 0)) +
  labs(x = "Direction concordance (%, 20,687 pairs)", y = NULL) +
  guides(fill = guide_legend(nrow = 1)) +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(1.8, "mm"),
        legend.text = element_text(size = 5.3, face = "bold", colour = "#000000"),
        legend.margin = margin(b = -0.8, unit = "mm"),
        axis.text.y = element_text(size = 5.6, face = "bold", colour = "#000000"),
        axis.title.x = element_text(size = 5.8, colour = "#000000"),
        plot.margin = margin(1.0, 1.0, 0.8, 1.0, "mm"))

gw_m <- melt(gw_sub, id.vars = c("qm", "tis"), measure.vars = c("pr", "pi1"), variable.name = "met", value.name = "val")
gw_m[, `:=`(
  yi = as.numeric(qm) + ifelse(tis == "Liver", 0.18, -0.18),
  met_lbl = factor(ifelse(met == "pr", "Pearson r", "Storey \u03c01"), levels = c("Pearson r", "Storey \u03c01")),
  tcol = ifelse(tis == "Liver", "#CC625F", "#1D78B5")
)]
p_s1g2 <- ggplot(gw_m, aes(x = val, y = yi, shape = met_lbl)) +
  geom_vline(xintercept = 0.80, colour = "#CBD5E1", linewidth = 0.35) +
  geom_line(aes(group = interaction(qm, tis), colour = tcol), linewidth = 0.55) +
  geom_point(aes(fill = tcol), colour = "#000000", size = 1.85, stroke = 0.32) +
  scale_colour_identity() +
  scale_fill_identity() +
  scale_shape_manual(values = c("Pearson r" = 21, "Storey \u03c01" = 24), name = NULL) +
  scale_y_continuous(breaks = 1:6, labels = rev(q_13_clean), limits = c(0.45, 6.55), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0.60, 1.00), breaks = c(0.6, 0.8, 1.0), labels = c("0.6", "0.8", "1.0"), expand = c(0, 0)) +
  labs(x = "Effect-size Pearson r and Storey \u03c01", y = NULL) +
  guides(shape = guide_legend(nrow = 1, override.aes = list(fill = "#475569"))) +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(1.8, "mm"),
        legend.text = element_text(size = 5.3, face = "bold", colour = "#000000"),
        legend.margin = margin(b = -0.8, unit = "mm"),
        axis.text.y = element_text(size = 5.6, face = "bold", colour = "#000000"),
        axis.title.x = element_text(size = 5.8, colour = "#000000"),
        plot.margin = margin(1.0, 1.4, 0.8, 0.8, "mm"))

save_panel_pdf("FigS1g", 173.0, 41.5, function() {
  print(p_s1g1 + p_s1g2 + plot_layout(widths = c(0.50, 0.50)), newpage = FALSE)
})
