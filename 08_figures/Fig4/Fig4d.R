#!/usr/bin/env Rscript
# Figure 4d: WASP2 reference-bias-corrected allelic splicing at SMDT1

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

wasp_m <- read_tsv_fast(file.path(SM_WASP, "muscle_A_wasp2_ss_haplotype_junction_counts.tsv"))
wasp_l <- read_tsv_fast(file.path(SM_WASP, "liver_A_wasp2_ss_haplotype_junction_counts.tsv"))
s17a   <- load_xlsx_subtable("Table S10", "Table S10c")
parse_wasp <- function(dt, tis_lbl) {
  sub <- dt[A_haplotype %in% c("1", "2")]
  ar <- ifelse(sub$A_haplotype == "1", as.numeric(sub$h1_ref),  as.numeric(sub$h2_ref))
  ak <- ifelse(sub$A_haplotype == "1", as.numeric(sub$h1_skip), as.numeric(sub$h2_skip))
  gr <- ifelse(sub$A_haplotype == "1", as.numeric(sub$h2_ref),  as.numeric(sub$h1_ref))
  gk <- ifelse(sub$A_haplotype == "1", as.numeric(sub$h2_skip), as.numeric(sub$h1_skip))
  ok <- (ar + ak > 0) & (gr + gk > 0)
  n_min <- pmin(ar[ok] + ak[ok], gr[ok] + gk[ok])
  pids <- seq_len(sum(ok))
  rbind(
    data.table(tis = tis_lbl, hap = "Hap G", pct = 100.0 * gk[ok] / (gr[ok] + gk[ok]),
               pair_key = paste0(tis_lbl, "_", pids), n_min = n_min),
    data.table(tis = tis_lbl, hap = "Hap A", pct = 100.0 * ak[ok] / (ar[ok] + ak[ok]),
               pair_key = paste0(tis_lbl, "_", pids), n_min = n_min)
  )
}
dt_w <- rbind(parse_wasp(wasp_m, "Muscle"), parse_wasp(wasp_l, "Liver"))
dt_w[, grp := factor(paste(tis, hap, sep = "_"), levels = c("Muscle_Hap G", "Muscle_Hap A", "Liver_Hap G", "Liver_Hap A"))]
dt_w[, gx := as.numeric(grp)]
dt_w_lines <- dt_w[n_min >= 5]
med_w <- dt_w[, .(med = median(pct)), by = .(tis, gx)]
s17_p <- s17a[Gene == "SMDT1"]
m_or <- as.numeric(s17_p[Tissue == "muscle"]$Mantel_Haenszel_OR[1]); m_pv <- as.numeric(s17_p[Tissue == "muscle"]$Primary_P[1])
l_or <- as.numeric(s17_p[Tissue == "liver"]$Mantel_Haenszel_OR[1]);  l_pv <- as.numeric(s17_p[Tissue == "liver"]$Primary_P[1])

pc <- ggplot(dt_w, aes(x = gx, y = pct)) +
  geom_vline(xintercept = 2.5, colour = "#CBD5E1", linewidth = 0.36) +
  geom_line(data = dt_w_lines, aes(group = pair_key), colour = "#64748B", alpha = 0.14, linewidth = 0.22) +
  geom_boxplot(aes(group = gx, fill = grp), width = 0.50, alpha = 0.72, outlier.shape = NA, linewidth = 0.28, colour = "#000000", show.legend = FALSE) +
  geom_line(data = med_w, aes(x = gx, y = med, group = tis), colour = "#000000", linewidth = 0.85) +
  geom_point(data = med_w, aes(x = gx, y = med), fill = "#FFFFFF", colour = "#000000", shape = 21, size = 1.60, stroke = 0.55) +
  scale_fill_manual(values = c("Muscle_Hap G" = "#80B1D2", "Muscle_Hap A" = "#F18072",
                               "Liver_Hap G"  = "#80B1D2", "Liver_Hap A"  = "#F18072")) +
  scale_x_continuous(breaks = 1:4, labels = c("G allele", "A allele", "G allele", "A allele")) +
  scale_y_continuous(breaks = c(0, 20, 40, 60), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.5, 4.5), ylim = c(0, 78), clip = "on") +
  annotate("text", x = 1.5, y = 76.5, vjust = 1,
           label = sprintf("Muscle\nOR = %.2f\nP = %s", m_or, fmt_sci_p(m_pv)),
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 0.95) +
  annotate("text", x = 3.5, y = 76.5, vjust = 1,
           label = sprintf("Liver\nOR = %.2f\nP = %s", l_or, fmt_sci_p(l_pv)),
           size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000", lineheight = 0.95) +
  labs(x = "Paired haplotype (rs41257417 heterozygotes)", y = "Alternative 5' splice site (%)") +
  theme_f4(5.9) +
  theme(axis.text.x = element_text(size = 5.35, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.40, colour = "#000000"),
        axis.title.x = element_text(size = 5.60, colour = "#000000"),
        axis.title.y = element_text(size = 5.60, colour = "#000000"),
        plot.margin = margin(0.9, 0.7, 0.4, 0.5, "mm"))

save_panel_pdf("Fig4d", 41.4, 53.8, function() {
  print(pc, newpage = FALSE)
})
