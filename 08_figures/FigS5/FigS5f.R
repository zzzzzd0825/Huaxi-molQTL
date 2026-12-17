#!/usr/bin/env Rscript
# Figure S5f: Haplotype-discordance splice odds ratios across seven LD SNPs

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

disc_json <- jsonlite::fromJSON(file.path(SMDT_DATA, "ALLELIC_DISCORDANCE_TEST.json"), simplifyVector = FALSE)
disc_ind  <- read_tsv_fast(file.path(SMDT_DATA, "discordance_individuals.tsv"))

cand_pos <- c(113043067L, 113037479L, 113075723L, 113049104L, 113074946L, 113080802L, 113043819L)
disc_sum <- rbindlist(lapply(disc_json$muscle$candidates, function(r) {
  data.table(
    pos       = as.integer(r$pos),
    n_disc    = as.integer(r$n_discordant_with_lead),
    p_wilc    = if (is.null(r$wilcoxon_discordant_P)) NA_real_ else as.numeric(r$wilcoxon_discordant_P),
    neg_dll   = -as.numeric(r$delta_loglik_vs_best),
    mean_disc = if (is.null(r$mean_y_discordant)) NA_real_ else as.numeric(r$mean_y_discordant)
  )
}))[pos %in% cand_pos]
disc_sum <- merge(data.table(pos = cand_pos, xidx = seq_along(cand_pos)), disc_sum, by = "pos", sort = FALSE)
setorder(disc_sum, xidx)

dm_full <- copy(disc_ind[tissue == "muscle" & candidate %in% cand_pos])
dm_full[, `:=`(xidx = match(as.integer(candidate), cand_pos), grp = ifelse(d == 1, "In-phase heterozygotes", "Discordant"))]
for (cp in c(113074946L, 113080802L)) {
  m_raw <- mean(dm_full[candidate == cp & grp == "Discordant"]$logOR_A_minus_G)
  m_flp <- mean(dm_full[candidate == cp & grp == "Discordant", ifelse(d == -1, -logOR_A_minus_G, logOR_A_minus_G)])
  m_exp <- disc_sum[pos == cp]$mean_disc[1]
  if (abs(m_flp - m_exp) < abs(m_raw - m_exp)) {
    dm_full[candidate == cp & d == -1, logOR_A_minus_G := -logOR_A_minus_G]
  }
}
dm_in <- dm_full[grp == "In-phase heterozygotes"]
set.seed(42L)
dm_disc <- copy(dm_full[grp == "Discordant"])
dm_disc[, xj := xidx + 0.18 + stats::runif(.N, -0.055, 0.055)]

disc_col_dt <- copy(disc_sum)
disc_col_dt[, `:=`(
  xlbl = c("rs41257417\n(SMDT1 Exon 2)", "rs381931283\n(\u22123.5 kb TSS)", "chr5:113,075,723\n(CattleGTEx 5.2e-20)",
           "chr5:113,049,104", "chr5:113,074,946", "chr5:113,080,802", "chr5:113,043,819\n(CattleGTEx eQTL)"),
  top_txt = c("PIP = 0.79\nAbsent in CattleGTEx",
              "PIP = 0.20\nCattleGTEx sQTL\nP = 1.8e-17",
              "n = 7, P = 0.016\nLL diff. = \u221210.8",
              "n = 11, P = 0.002\nLL diff. = \u221211.7",
              "n = 10, P = 0.002\nLL diff. = \u221214.0",
              "n = 12, P = 0.027\nLL diff. = \u221217.9",
              "n = 33, P = 2.3e-6\nLL diff. = \u221231.8"),
  top_y   = c(1.68, 1.62, rep(1.74, 5)),
  top_ff  = rep("bold", 7L)
)]
disc_mean_dt <- disc_sum[!is.na(mean_disc)]

p_s6g <- ggplot() +
  annotate("rect", xmin = 0.48, xmax = 2.48, ymin = -1.80, ymax = 2.38, fill = "#F8FAFC") +
  annotate("segment", x = 2.50, xend = 2.50, y = -1.80, yend = 2.38, colour = "#94A3B8", linewidth = 0.36) +
  annotate("segment", x = 0.45, xend = 7.55, y = 0, yend = 0, colour = "#64748B", linewidth = 0.36) +
  geom_boxplot(data = dm_in, aes(x = xidx - 0.16, y = logOR_A_minus_G, group = xidx),
               width = 0.32, fill = "#93C5FD", colour = "#1D78B5", linewidth = 0.34, outlier.shape = NA, alpha = 0.85) +
  geom_point(data = dm_disc, aes(x = xj, y = logOR_A_minus_G),
             shape = 21, fill = "#E31A1C", colour = "#000000", stroke = 0.20, size = 1.25, alpha = 0.88) +
  geom_segment(data = disc_mean_dt, aes(x = xidx + 0.06, xend = xidx + 0.30, y = mean_disc, yend = mean_disc),
               colour = "#7F1D1D", linewidth = 0.62) +
  annotate("text", x = 1.49, y = 2.22, label = "SuSiE 95% credible set (0/201)",
           hjust = 0.5, vjust = 0.5, size = 5.3 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  geom_text(data = disc_col_dt, aes(x = xidx, y = top_y, label = top_txt, fontface = top_ff),
            hjust = 0.5, vjust = 0.5, size = 5.25 / .pt, family = "Arial", lineheight = 0.88, colour = "#000000") +
  annotate("rect", xmin = 0.56, xmax = 0.72, ymin = -1.36, ymax = -1.24, fill = "#93C5FD", colour = "#1D78B5", linewidth = 0.25) +
  annotate("text", x = 0.78, y = -1.30, label = "Concordant phase (rs41257417)", hjust = 0, vjust = 0.5,
           size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  annotate("point", x = 0.64, y = -1.58, shape = 21, fill = "#E31A1C", colour = "#000000", stroke = 0.20, size = 1.25) +
  annotate("text", x = 0.78, y = -1.58, label = "Discordant (hom./opp.)", hjust = 0, vjust = 0.5,
           size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_x_continuous(breaks = disc_col_dt$xidx, labels = disc_col_dt$xlbl, expand = c(0, 0)) +
  scale_y_continuous(breaks = c(-1.5, -1.0, -0.5, 0, 0.5, 1.0), labels = fmt_minus(c("-1.5", "-1.0", "-0.5", "0.0", "0.5", "1.0")), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.45, 7.55), ylim = c(-1.80, 2.38), clip = "on") +
  labs(x = "High-LD candidate variant on BTA5 (ARS-UCD1.2)", y = "Alternative 5' site log OR (A/G)") +
  theme_supp() +
  theme(axis.text.x  = element_text(size = 5.4, face = "bold", colour = "#000000", lineheight = 0.88),
        plot.margin  = margin(1.2, 1.5, 1.2, 1.2, "mm"))

save_panel_pdf("FigS5f", 175.7, 59.3, function() {
  print(p_s6g, newpage = FALSE)
})
