#!/usr/bin/env Rscript
# Figure S2d: Functional odds ratios across joint signal strata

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

or_rows  <- read_tsv_fast(file.path(OUT_ROOT, "figure_data/joint_followup", "source_data", "figure_annotation_odds_ratios.tsv"))

sel_d <- data.table(
  contrast = c("C_vs_AB", "C_vs_AB", "C_vs_AB", "C_vs_AB", "B_vs_A", "B_vs_A"),
  endpoint = c("active_tss", "active_tss", "promoter", "promoter", "active_tss", "promoter"),
  model    = c("unadjusted", "adjusted", "unadjusted", "adjusted", "adjusted", "adjusted"),
  lbl      = c("Group C / A+B:\nActive TSS (unadjusted)", "Group C / A+B:\nActive TSS (adjusted)",
               "Group C / A+B:\nPromoter (unadjusted)", "Group C / A+B:\nPromoter (adjusted)",
               "Group B / A:\nActive TSS (adjusted)", "Group B / A:\nPromoter (adjusted)"),
  idx = 6:1
)
dt_d <- merge(or_rows[tissue %in% c("liver", "muscle")], sel_d, by = c("contrast", "endpoint", "model"))
dt_d[, `:=`(yy = idx + ifelse(tissue == "liver", 0.14, -0.14),
            tis_lbl = ifelse(tissue == "liver", "Liver", "Muscle"),
            orv = as.numeric(odds_ratio), lo = as.numeric(ci_low), hi = as.numeric(ci_high))]
p_s3d <- ggplot(dt_d, aes(y = yy, colour = tis_lbl)) +
  geom_vline(xintercept = 1.0, colour = "#64748B", linewidth = 0.36) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.72) +
  geom_point(aes(x = orv), size = 1.75) +
  scale_colour_manual(values = c(Liver = "#CC625F", Muscle = "#748EBB"), name = NULL) +
  scale_y_continuous(breaks = sel_d$idx, labels = sel_d$lbl, limits = c(0.4, 6.6)) +
  scale_x_continuous(limits = c(0.25, 2.95), breaks = c(0.5, 1.0, 1.5, 2.0, 2.5)) +
  labs(x = "Odds ratio (95% CI)", y = NULL) +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(2.1, "mm"), legend.text = element_text(size = 5.8, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"), axis.text.y = element_text(size = 5.6, face = "bold", lineheight = 0.92, colour = "#000000"),
        plot.margin = margin(1.2, 1.5, 1.0, 1.0, "mm"))

save_panel_pdf("FigS2d", 87.8, 75.3, function() {
  print(p_s3d, newpage = FALSE)
})
