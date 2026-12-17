#!/usr/bin/env Rscript
# Figure S7d: ColocBoost causal set purity and modality matrix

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

cb <- read_tsv_fast(file.path(LAP3_BASE, "figures", "lap3_colocboost_data", "SourceData_ColocBoost_19_records.tsv"))

cb_dt <- copy(cb)
cb_dt[, `:=`(yi = .N:1, ylb = paste0(region_id, " ", sub("B00", "B", group_id), " | ", pretty_trait_full(trait)),
             pur = as.numeric(purity),
             loc_bin = factor(ifelse(grepl("37159778", top_variable), "37.16",
                                     ifelse(grepl("37183609", top_variable), "37.18", "37.27\u201337.59 Mb")),
                              levels = c("37.16", "37.18", "37.27\u201337.59 Mb")),
             ptxt = sprintf("%.3f (%s)", as.numeric(vapply(strsplit(as.character(top_variable), ":", fixed = TRUE), function(z) if (length(z) >= 2L) z[2] else z[1], character(1))) / 1e6, n_variables))]
mod_6 <- c("sQTL", "stQTL", "eQTL", "isoQTL", "Exon 6", "Exon 2")
dot_d <- rbindlist(lapply(seq_len(nrow(cb_dt)), function(ri) {
  phs <- trimws(strsplit(as.character(cb_dt$phenotypes[ri]), ";", fixed = TRUE)[[1]])
  data.table(yi = cb_dt$yi[ri], ci = 1:6, hit = mod_6 %in% phs, is_s = mod_6 %in% c("sQTL", "stQTL"))
}))
dot_d[, dot_cat := factor(ifelse(hit & is_s, "sQTL/st", ifelse(hit, "Other", "Absent")),
                          levels = c("sQTL/st", "Other", "Absent"))]
p_s8d1 <- ggplot(dot_d, aes(x = ci, y = factor(yi, levels = rev(cb_dt$yi)))) +
  geom_point(aes(size = ifelse(hit, 1.85, 1.05), colour = dot_cat), shape = 16) +
  scale_colour_manual(values = c("sQTL/st" = "#5F9856", "Other" = "#000000", "Absent" = "#CBD5E1"), name = NULL) +
  scale_size_identity() +
  scale_x_continuous(breaks = 1:6, labels = mod_6, limits = c(0.4, 6.6), expand = c(0, 0)) +
  scale_y_discrete(breaks = as.character(cb_dt$yi), labels = cb_dt$ylb, expand = expansion(add = 0.6)) +
  labs(x = NULL, y = NULL) +
  guides(colour = guide_legend(nrow = 1)) +
  theme_supp() +
  theme(legend.position = "top", legend.justification = c(1, 0.5),
        legend.key.size = unit(1.5, "mm"), legend.spacing.x = unit(0.8, "mm"),
        legend.text = element_text(size = 5.20, colour = "#000000"),
        legend.margin = margin(b = -1.0, r = 2.0, unit = "mm"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 5.5, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.4, face = "bold", colour = "#000000"),
        plot.margin = margin(1.2, 0.4, 0.8, 0.8, "mm"))

p_s8d2 <- ggplot(cb_dt, aes(x = pur, y = factor(yi, levels = rev(cb_dt$yi)), fill = loc_bin)) +
  geom_col(width = 0.58, colour = NA) +
  geom_text(aes(label = ptxt), hjust = -0.05, size = 5.3 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c("37.16" = "#F18072", "37.18" = "#8CD0C3", "37.27\u201337.59 Mb" = "#80B1D2"), name = NULL) +
  scale_y_discrete(breaks = as.character(cb_dt$yi), labels = NULL, expand = expansion(add = 0.6)) +
  coord_cartesian(xlim = c(0, 2.75)) +
  scale_x_continuous(breaks = c(0, 0.5, 1.0), expand = c(0, 0)) +
  labs(x = "Min LD r; top Mb (n)", y = NULL) +
  guides(x = guide_axis(cap = "upper"), fill = guide_legend(nrow = 1)) +
  theme_supp() +
  theme(legend.position = "top", legend.justification = c(0.85, 0.5),
        legend.key.size = unit(1.4, "mm"), legend.spacing.x = unit(0.6, "mm"),
        legend.text = element_text(size = 5.20, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"),
        axis.ticks.y = element_blank(), axis.title.x = element_text(size = 5.6, colour = "#000000"),
        axis.text.x = element_text(size = 5.5, colour = "#000000"), plot.margin = margin(1.2, 1.2, 0.8, 0.4, "mm"))

save_panel_pdf("FigS7d", 99.7, 71.6, function() {
  print(p_s8d1 + p_s8d2 + plot_layout(widths = c(0.63, 0.37)), newpage = FALSE)
})
