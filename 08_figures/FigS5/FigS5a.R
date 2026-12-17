#!/usr/bin/env Rscript
# Figure S5a: SMDT1 haplotype frequencies and exon 1 donor skipping rates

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

hfreq <- read_tsv_fast(file.path(SMDT_DATA, "haplotype_freq.tsv"))
hskip <- read_tsv_fast(file.path(SMDT_DATA, "haplotype_skip_counts.tsv"))

hap_names <- c(
  "H1 (G; TCAG..GTA)",
  "H2 (A; CATA..ACG)",
  "H3 (G; pos10 T)",
  "H4 (G; pos1 C)",
  "H5 (A; pos2 C)",
  "H6 (A; pos14\u201315 TA)"
)
m_top <- copy(hfreq[tissue == "muscle"])[1:min(6L, .N)]
m_top[, `:=`(idx = .N:1, hap_lbl = hap_names[seq_len(.N)])]
dt_a1 <- merge(hfreq[tissue %in% c("muscle", "liver")], m_top[, .(haplotype, idx, hap_lbl)], by = "haplotype")
dt_a1[, `:=`(tis_lbl = factor(ifelse(tissue == "muscle", "Muscle", "Liver"), levels = c("Muscle", "Liver")), pct = as.numeric(freq) * 100.0)]
p_s6a1 <- ggplot(dt_a1, aes(x = pct, y = factor(idx, levels = rev(m_top$idx)), fill = tis_lbl)) +
  geom_col(position = position_dodge(0.72), width = 0.62, colour = NA) +
  scale_fill_manual(values = c(Liver = "#F18072", Muscle = "#80B1D2"), breaks = c("Liver", "Muscle"), name = NULL) +
  scale_y_discrete(breaks = as.character(m_top$idx), labels = m_top$hap_lbl, expand = expansion(add = 0.6)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Haplotype frequency (%)", y = NULL) +
  theme_supp() +
  theme(legend.position = "inside", legend.position.inside = c(0.86, 0.14), legend.justification = c(1, 0),
        legend.key.size = unit(2.0, "mm"), legend.text = element_text(size = 5.8, colour = "#000000"),
        axis.text.y = element_text(size = 5.7, face = "bold", colour = "#000000"),
        plot.margin = margin(1.5, 0.8, 1.0, 1.2, "mm"))

hsk_agg <- hskip[, .(n_tot = sum(as.numeric(ref) + as.numeric(skip)),
                     n_skip = sum(as.numeric(skip))),
                 by = .(tissue, haplotype)]
hsk_agg[, pct := ifelse(n_tot >= 10, 100.0 * n_skip / n_tot, NA_real_)]
dt_a2 <- merge(hsk_agg[tissue %in% c("muscle", "liver")], m_top[, .(haplotype, idx)], by = "haplotype")
dt_a2 <- dt_a2[is.finite(pct)]
dt_a2[, `:=`(yy = idx + ifelse(tissue == "liver", 0.18, -0.18), col = ifelse(tissue == "muscle", "#80B1D2", "#F18072"))]
p_s6a2 <- ggplot(dt_a2, aes(x = pct, y = yy, fill = col)) +
  geom_point(shape = 21, size = 2.0, colour = "#000000", stroke = 0.35) +
  annotate("text", x = 28, y = 1.0, label = "n < 10 (NA)", size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_identity() +
  scale_y_continuous(breaks = m_top$idx, labels = NULL, limits = c(0.4, nrow(m_top) + 0.6), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 56), breaks = c(0, 25, 50)) +
  labs(x = "Alternative\n5' site (%)", y = NULL) +
  theme_supp() +
  theme(axis.ticks.y = element_blank(), axis.title.x = element_text(size = 6.0, lineheight = 0.92, colour = "#000000"),
        plot.margin = margin(1.5, 1.2, 1.0, 0.4, "mm"))

save_panel_pdf("FigS5a", 86.4, 49.4, function() {
  print(p_s6a1 + p_s6a2 + plot_layout(widths = c(0.72, 0.28)), newpage = FALSE)
})
