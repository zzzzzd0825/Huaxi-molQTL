#!/usr/bin/env Rscript
# Figure 4k: Cross-trait GWAS Z-scores at rs41257417 across carcass and growth traits

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig4_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig4",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig4")
  )) {
    if (file.exists(file.path(cand, "Fig4_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig4 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig4_common.R"))

ct_rows <- read_tsv_fast(file.path(SM_WASP, "crosstrait_lead_clean.tsv"))

tr_meta <- data.table(
  trait = c("hind_leg_circumference", "tenderloin", "carcass_weight", "average_daily_gain",
            "ribeye", "silver_side", "rump_meat", "retail_meat", "hind_leg_length", "carcass_length"),
  lbl   = c("Hind leg circumference", "Tenderloin", "Carcass weight", "Average daily gain",
            "Ribeye", "Silverside", "Rump meat", "Retail meat", "Hind leg length", "Carcass length"),
  cls   = c("Muscle girth", rep("Meat / mass", 7L), rep("Body length", 2L)),
  idx   = 10:1
)
dt_4j <- merge(copy(ct_rows), tr_meta, by = "trait")
dt_4j[, `:=`(zv = as.numeric(b) / as.numeric(se))]
dt_4j[, `:=`(
  lo  = zv - 1.96,
  hi  = zv + 1.96,
  cls = factor(cls, levels = c("Muscle girth", "Meat / mass", "Body length"))
)]
setorder(dt_4j, -idx)

pj_trait <- ggplot(dt_4j, aes(y = idx, colour = cls)) +
  annotate("rect", xmin = -3.8, xmax = 6.8, ymin = 2.58, ymax = 10.42, fill = "#FFF7ED") +
  annotate("rect", xmin = -3.8, xmax = 6.8, ymin = 0.62, ymax = 2.42,  fill = "#F1F5F9") +
  annotate("segment", x = 0, xend = 0, y = 0.62, yend = 10.48, colour = "#64748B", linewidth = 0.34) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.55) +
  geom_point(aes(x = zv, size = cls)) +
  scale_colour_manual(values = c("Muscle girth" = "#E31A1C", "Meat / mass" = "#FB7E00", "Body length" = "#64748B"), name = NULL) +
  scale_size_manual(values   = c("Muscle girth" = 1.85,      "Meat / mass" = 1.45,      "Body length" = 1.25),      guide = "none") +
  scale_y_continuous(breaks = dt_4j$idx, labels = dt_4j$lbl, limits = c(0.45, 10.65), expand = c(0, 0)) +
  scale_x_continuous(limits = c(-6.2, 6.8), breaks = c(-5, 0, 5),
                     labels = fmt_minus(c("-5", "0", "5")), expand = c(0, 0)) +
  labs(x = "GWAS Z-score at rs41257417 (A)", y = NULL) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.45))) +
  theme_f4(5.9) +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.key.size = unit(1.3, "mm"), legend.key.height = unit(1.9, "mm"),
        legend.text = element_text(size = 5.25, face = "bold", colour = "#000000", margin = margin(l = 1.4, unit = "pt")),
        axis.text.y = element_text(size = 5.35, face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.35, colour = "#000000"),
        axis.title.x = element_text(size = 5.55, colour = "#000000"),
        plot.margin = margin(0.8, 0.7, 0.4, 0.4, "mm"))

save_panel_pdf("Fig4k", 60.0, 47.9, function() {
  print(pj_trait, newpage = FALSE)
})
