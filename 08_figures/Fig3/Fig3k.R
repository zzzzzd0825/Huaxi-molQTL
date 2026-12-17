#!/usr/bin/env Rscript
# Figure 3k: MRPL47 splice-junction observation frequency across genotypes

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig3_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig3",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig3")
  )) {
    if (file.exists(file.path(cand, "Fig3_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig3 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig3_common.R"))

mrpl_obs <- read_tsv_fast(file.path(MC_DIR, "MRPL47_junction_observations.tsv"))

dt_sp <- copy(mrpl_obs[variant_id == "chr1:87539472" & read_eligible %in% c("True", "TRUE", "true")])
dt_sp[, `:=`(d = as.integer(round(as.numeric(dosage))), pct = as.numeric(alternative_acceptor_percent))]
dt_sp <- dt_sp[d %in% 0:2 & is.finite(pct)]
dt_sp_sum <- dt_sp[, .(m = mean(pct), sem = sd(pct) / sqrt(.N), n = .N), by = .(tissue, d)]
dt_sp_sum[, src_f := factor(tissue, levels = c("muscle", "liver"),
                            labels = c("Muscle (n = 422, P = 3.3e-5)", "Liver (n = 292, P = 0.54)"))]
dt_sp_sum[, gx := (d + 1.0) + fifelse(tissue == "muscle", -0.07, 0.07)]
p_mrpl_splic <- ggplot(dt_sp_sum, aes(x = gx, y = m, colour = src_f, fill = src_f, shape = src_f, group = src_f)) +
  geom_line(linewidth = 0.60) + geom_linerange(aes(ymin = m - sem, ymax = m + sem), linewidth = 0.48) +
  geom_point(size = 1.95, colour = "#000000", stroke = 0.30) +
  scale_colour_manual(values = c("Muscle (n = 422, P = 3.3e-5)" = "#748EBB", "Liver (n = 292, P = 0.54)" = "#CC625F"), name = NULL) +
  scale_fill_manual(values   = c("Muscle (n = 422, P = 3.3e-5)" = "#80B1D2", "Liver (n = 292, P = 0.54)" = "#F18072"), name = NULL) +
  scale_shape_manual(values  = c("Muscle (n = 422, P = 3.3e-5)" = 21,        "Liver (n = 292, P = 0.54)" = 22), name = NULL) +
  scale_x_continuous(breaks = 1:3, labels = c("AA", "AG", "GG")) +
  scale_y_continuous(breaks = c(0, 0.5, 1.0, 1.5, 2.0), labels = c("0.0", "0.5", "1.0", "1.5", "2.0"), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.55, 3.45), ylim = c(0, 2.45), clip = "off") +
  labs(x = "MRPL47 rs210003967", y = "Alternative 3' splice site (%)") +
  theme_f3() +
  theme(legend.position = "inside", legend.position.inside = c(0.45, 0.87),
        legend.key.height = unit(2.1, "mm"), legend.text = element_text(size = 5.25, family = "Arial", face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.40, colour = "#000000"),
        axis.text.y = element_text(size = 5.40, colour = "#000000"),
        axis.title.x = element_text(size = 5.65, colour = "#000000"), axis.title.y = element_text(size = 5.45, colour = "#000000"),
        plot.margin = margin(1.0, 0.8, 0.5, 0.5, "mm"))

save_panel_pdf("Fig3k", 52.7, 49.4, function() {
  print(p_mrpl_splic, newpage = FALSE)
})
