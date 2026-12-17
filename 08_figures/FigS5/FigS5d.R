#!/usr/bin/env Rscript
# Figure S5d: SMDT1 region sQTL comparison against CattleGTEx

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

rfm <- read_tsv_fast(file.path(SMDT_DATA, "region_sqtl_finemap.tsv"))

dt_e <- copy(rfm[tissue == "muscle"])
dt_e[, flip_sgn := ifelse(!is.na(a1) & !is.na(a2) & !is.na(cg_alt) & !is.na(cg_ref) & a1 == cg_ref & a2 == cg_alt, -1.0, 1.0)]
dt_e[, `:=`(bx = as.numeric(b2), cy = flip_sgn * as.numeric(cg_b), rv = suppressWarnings(as.numeric(r2_lead)),
            p_hx = as.numeric(p2), p_cg = as.numeric(cg_p))]
dt_e[is.na(rv), rv := 0]
dt_e <- dt_e[is.finite(bx) & is.finite(cy)]
r_e  <- cor(dt_e$bx, dt_e$cy)
n80  <- sum(dt_e$rv >= 0.8)
a80  <- sum(dt_e$rv >= 0.8 & (dt_e$bx * dt_e$cy > 0))
np5  <- sum(is.finite(dt_e$p_hx) & is.finite(dt_e$p_cg) & dt_e$p_hx < 1e-5 & dt_e$p_cg < 1e-5)
ap5  <- sum(is.finite(dt_e$p_hx) & is.finite(dt_e$p_cg) & dt_e$p_hx < 1e-5 & dt_e$p_cg < 1e-5 & (dt_e$bx * dt_e$cy > 0))
dt_e_lo <- dt_e[rv < 0.4][seq(1, .N, by = max(1L, floor(.N / 350L)))]
dt_e_lo[, r2_cat := factor("<0.4", levels = c("<0.4", "0.4\u20130.6", "0.6\u20130.8", "\u22650.8"))]
dt_e_hi <- dt_e[rv >= 0.4][order(rv)]
dt_e_hi[, r2_cat := factor(ifelse(rv >= 0.8, "\u22650.8", ifelse(rv >= 0.6, "0.6\u20130.8", "0.4\u20130.6")),
                           levels = c("<0.4", "0.4\u20130.6", "0.6\u20130.8", "\u22650.8"))]
lim_e <- max(abs(c(dt_e$bx, dt_e$cy)), na.rm = TRUE) * 1.08
p_s6e <- ggplot() +
  geom_hline(yintercept = 0, colour = "#CBD5E1", linewidth = 0.36) +
  geom_vline(xintercept = 0, colour = "#CBD5E1", linewidth = 0.36) +
  geom_point(data = dt_e_lo, aes(x = bx, y = cy, fill = r2_cat), shape = 21, size = 0.78, colour = "#CBD5E1", stroke = 0.14, alpha = 0.65) +
  geom_point(data = dt_e_hi, aes(x = bx, y = cy, fill = r2_cat), shape = 21, size = 1.45, colour = "#000000", stroke = 0.22) +
  annotate("text", x = -lim_e * 0.90, y = lim_e * 0.92, hjust = 0, vjust = 1,
           label = sprintf("r = %.2f (allele-aligned)\nSame direction:\nBoth P < 1e-5: %d/%d\nr\u00b2 \u2265 0.8: %d/%d", r_e, ap5, np5, a80, n80),
           size = 5.3 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 0.92) +
  scale_fill_manual(
    values = c("<0.4" = "#94A3B8", "0.4\u20130.6" = "#32A02C", "0.6\u20130.8" = "#FB7E00", "\u22650.8" = "#E31A1C"),
    drop = FALSE, name = "LD r\u00b2"
  ) +
  scale_x_continuous(limits = c(-lim_e, lim_e)) +
  scale_y_continuous(limits = c(-lim_e, lim_e)) +
  coord_fixed(ratio = 1.0) +
  labs(x = "Huaxi muscle SMDT1 sQTL (\u03b2)", y = "CattleGTEx muscle sQTL (allele-aligned \u03b2)") +
  guides(fill = guide_legend(ncol = 2, override.aes = list(size = 1.9, colour = "#000000", stroke = 0.22))) +
  theme_supp() +
  theme(legend.position = "inside", legend.position.inside = c(0.97, 0.04), legend.justification = c(1, 0),
        legend.title = element_text(size = 5.35, face = "bold", colour = "#000000"),
        legend.key.size = unit(1.7, "mm"), legend.text = element_text(size = 5.25, colour = "#000000"),
        plot.margin = margin(1.5, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS5d", 85.5, 59.8, function() {
  print(p_s6e, newpage = FALSE)
})
