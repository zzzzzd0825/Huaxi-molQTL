#!/usr/bin/env Rscript
# Figure S2f: Median effect-size retention ratios across modalities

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

pair_r  <- read_tsv_fast(file.path(PAL_DIR, "effect_sizes", "paired_effect_sizes.tsv.gz"))
s9_rows <- load_xlsx_subtable("Table S7", "Table S7d")

dt_p <- pair_r[tolower(estimated_pair) %in% c("true", "1", "t")]
dt_p[, `:=`(xb = pmin(abs(as.numeric(beta_before)), 2.199), ya = pmin(abs(as.numeric(beta_after)), 2.199),
            q_clean = map_qdisp(qtl),
            rat = suppressWarnings(as.numeric(absolute_beta_ratio)),
            rat_ok = tolower(ratio_eligible) %in% c("true", "1", "t"))]
dt_p <- dt_p[is.finite(xb) & is.finite(ya)]

q_ne <- c("isoQTL", "exonQTL", "stQTL", "sQTL", "apaQTL", "edQTL")
dt_f <- copy(s9_rows[map_qdisp(Class) %in% q_ne])
ratio_col <- grep("ratio", names(dt_f), value = TRUE)[1]
dt_f[, `:=`(q_f = factor(map_qdisp(Class), levels = q_ne, labels = map_qdisp(q_ne)),
            tis_key = tolower(Tissue),
            q_clean = map_qdisp(Class),
            tis_lbl = factor(ifelse(tolower(Tissue) == "liver", "Liver", "Muscle"), levels = c("Muscle", "Liver")),
            r_val = as.numeric(get(ratio_col)))]
set.seed(2026L)
boot_dt <- rbindlist(lapply(seq_len(nrow(dt_f)), function(ri) {
  sub_r <- dt_p[rat_ok & tolower(tissue) == dt_f$tis_key[ri] & q_clean == dt_f$q_clean[ri] & is.finite(rat)]
  if (!nrow(sub_r)) return(data.table(ci_lo = dt_f$r_val[ri], ci_hi = dt_f$r_val[ri]))
  g_list <- split(sub_r$rat, sub_r$gene_id)
  ng <- length(g_list)
  b_meds <- replicate(2000L, {
    idx_g <- sample.int(ng, ng, replace = TRUE)
    median(unlist(g_list[idx_g], use.names = FALSE))
  })
  qs <- stats::quantile(b_meds, probs = c(0.025, 0.975), names = FALSE)
  data.table(ci_lo = qs[1], ci_hi = qs[2])
}))
dt_f[, `:=`(ci_lo = boot_dt$ci_lo, ci_hi = boot_dt$ci_hi)]
p_s3f <- ggplot(dt_f, aes(x = r_val, y = q_f, fill = tis_lbl, group = tis_lbl)) +
  geom_vline(xintercept = 1.0, colour = "#64748B", linewidth = 0.36) +
  geom_col(position = position_dodge(0.72), width = 0.64, colour = NA) +
  geom_linerange(aes(xmin = ci_lo, xmax = ci_hi), position = position_dodge(0.72), colour = "#000000", linewidth = 0.42) +
  geom_text(aes(x = pmin(r_val, ci_lo) - 0.020, label = sprintf("%.3f", r_val)), position = position_dodge(0.72),
            hjust = 1, size = 5.5 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = c(Liver = "#F18072", Muscle = "#80B1D2"), breaks = c("Liver", "Muscle"), name = NULL) +
  scale_x_continuous(limits = c(0, 1.12), breaks = c(0, 0.25, 0.5, 0.75, 1.0), expand = c(0, 0)) +
  labs(x = "Median |\u03b2 adjusted| / |\u03b2 unadjusted| ratio (95% CI)", y = NULL) +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(2.1, "mm"), legend.text = element_text(size = 6.0, colour = "#000000"),
        legend.margin = margin(b = -1.0, unit = "mm"), axis.text.y = element_text(size = 6.0, face = "bold", colour = "#000000"),
        plot.margin = margin(1.2, 1.5, 1.2, 1.2, "mm"))

save_panel_pdf("FigS2f", 93.3, 77.8, function() {
  print(p_s3f, newpage = FALSE)
})
