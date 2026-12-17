#!/usr/bin/env Rscript
# Figure 6c: EIF4A3 depletion enriches the orthologous frameshift junction in SRP117312

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig6_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig6",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig6")
  )) {
    if (file.exists(file.path(cand, "Fig6_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig6 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig6_common.R"))

srp_rows <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws4_srp117312_eif4a3_breakdown.tsv"))

r_all <- srp_rows[arm == "Active_EIF4A3_siRNA_T202_T595" & junction == "skip_E7_E11_317nt"][1]
r_t20 <- srp_rows[arm == "Active_chem_T202_T595_high2uM_20uM" & junction == "skip_E7_E11_317nt"][1]
r_si  <- srp_rows[arm == "si_eIF4A3_only" & junction == "skip_E7_E11_317nt"][1]

dt_6g1 <- data.table(
  lbl = factor(c("Control", "All active", "T-202/T-595, 2\u201320 \u03bcM", "EIF4A3 siRNA"),
               levels = c("Control", "All active", "T-202/T-595, 2\u201320 \u03bcM", "EIF4A3 siRNA")),
  pct = c(0.0,
          100.0 * as.numeric(r_all$pos_active) / as.numeric(r_all$n_active),
          100.0 * as.numeric(r_t20$pos_active) / as.numeric(r_t20$n_active),
          100.0 * as.numeric(r_si$pos_active) / as.numeric(r_si$n_active)),
  txt = c(sprintf("0%% (0/%d)", as.integer(r_all$n_ctrl)),
          sprintf("43%% (%d/%d)", as.integer(r_all$pos_active), as.integer(r_all$n_active)),
          sprintf("50%% (%d/%d)", as.integer(r_t20$pos_active), as.integer(r_t20$n_active)),
          sprintf("67%% (%d/%d)", as.integer(r_si$pos_active),  as.integer(r_si$n_active))),
  col = c("#94A3B8", "#80B1D2", "#748EBB", "#CC625F")
)

p6g1 <- ggplot(dt_6g1, aes(x = pct, y = lbl)) +
  geom_vline(xintercept = 0, colour = "#000000", linewidth = 0.35) +
  geom_segment(aes(x = 0, xend = pct, yend = lbl, colour = col), linewidth = 1.05) +
  geom_point(aes(fill = col), shape = 21, size = 2.10, colour = "#000000", stroke = 0.38) +
  geom_text(aes(x = pct + 3.2, label = txt), hjust = 0, vjust = 0.5, size = 5.30 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("text", x = 103, y = 1.15, label = "SRP117312\nP = 0.0033\u20130.025", hjust = 1, vjust = 0,
           lineheight = 0.92, size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_colour_identity() + scale_fill_identity() +
  scale_x_continuous(limits = c(-4, 105), breaks = c(0, 25, 50, 75), expand = c(0, 0)) +
  labs(x = "Exon 7-11 junction+ samples (%)", y = NULL) +
  theme_f6(base_pt = 5.75) +
  theme(axis.text.y = element_text(size = 5.35, face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.35, colour = "#000000"), axis.title.x = element_text(size = 5.45, colour = "#000000"),
        plot.margin = margin(1.2, 0.8, 0.6, 0.4, "mm"))

srp_map <- data.table(
  junction = c("skip_E7_E11_317nt", "skip_E8_E10_89nt", "skip_E3_E5_106nt", "skip_E8_E11_192nt_ctrl"),
  j_lbl = c("Exon 7-11 (317 nt)", "Exon 8-10 (89 nt)", "Exons 3-5 (106 nt)", "In-frame Exons 8-11"),
  yidx = 4:1
)
arm_map <- data.table(
  arm = c("Active_chem_T202_T595_high2uM_20uM", "Active_EIF4A3_siRNA_T202_T595", "si_eIF4A3_only"),
  a_lbl = c("T-202/T-595, 2\u201320 \u03bcM", "All active", "EIF4A3 siRNA"),
  yoff = c(-0.22, 0.0, +0.22)
)
dt_6g2 <- Reduce(function(a, b) merge(a, b, by = intersect(names(a), names(b))), list(srp_rows, srp_map, arm_map))
dt_6g2[, `:=`(
  orv = as.numeric(read_or),
  lo  = pmax(0.011, as.numeric(read_ci_lo)),
  hi  = pmin(5500, as.numeric(read_ci_hi)),
  yy  = yidx + yoff,
  a_f = factor(a_lbl, levels = c("EIF4A3 siRNA", "All active", "T-202/T-595, 2\u201320 \u03bcM"))
)]

p6g2 <- ggplot(dt_6g2, aes(x = orv, y = yy, colour = a_f, shape = a_f)) +
  annotate("rect", xmin = 0.008, xmax = 6200, ymin = 3.55, ymax = 4.45, fill = "#FCC3B4", alpha = 0.28) +
  geom_vline(xintercept = 1.0, colour = "#000000", linewidth = 0.40) +
  geom_segment(aes(x = lo, xend = hi, y = yy, yend = yy), linewidth = 0.55, show.legend = FALSE) +
  geom_point(size = 1.60) +
  geom_text(data = dt_6g2[junction == "skip_E7_E11_317nt" & a_lbl == "EIF4A3 siRNA"],
            aes(x = 4800, y = 4.50, label = "siRNA: 15 and 0 (pooled: 32 and 0)"), hjust = 1, vjust = 0,
            size = 5.30 / .pt, fontface = "bold", family = "Arial", inherit.aes = FALSE, colour = "#000000") +
  scale_colour_manual(values = c("EIF4A3 siRNA" = "#CC625F", "All active" = "#748EBB", "T-202/T-595, 2\u201320 \u03bcM" = "#80B1D2"), name = NULL) +
  scale_shape_manual(values  = c("EIF4A3 siRNA" = 16,       "All active" = 17,       "T-202/T-595, 2\u201320 \u03bcM" = 15),        name = NULL) +
  scale_x_log10(breaks = c(0.01, 0.1, 1, 10, 100, 1000), labels = c("0.01", "0.1", "1", "10", "100", "1,000"), expand = c(0, 0)) +
  scale_y_continuous(breaks = 4:1, labels = srp_map$j_lbl, expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.008, 6200), ylim = c(0.45, 4.95), expand = FALSE) +
  labs(x = "Read odds ratio (relative to Exon 7\u20138, 95% CI)", y = NULL) +
  guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
  theme_f6(base_pt = 5.75) +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.05), legend.justification = c(1, 0),
        legend.key.size = unit(1.5, "mm"), legend.key.height = unit(2.1, "mm"),
        legend.text = element_text(size = 5.25, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.30, face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.35, colour = "#000000"), axis.title.x = element_text(size = 5.45, colour = "#000000"),
        plot.margin = margin(0.4, 0.8, 0.4, 0.4, "mm"))

save_panel_pdf("Fig6c", 87.1, 59.5, function() {
  print(p6g1 / p6g2 + plot_layout(heights = c(0.39, 0.61)), newpage = FALSE)
})
