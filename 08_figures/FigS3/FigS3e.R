#!/usr/bin/env Rscript
# Figure S3e: Multi-trait moloc posterior decomposition across six focal loci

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

s10d_f <- load_xlsx_subtable("Table S8", "Table S8d")
s5f_meta <- data.table(
  cid   = c("C010133", "C043405", "C048352", "C048351", "C042027", "C006067"),
  locus = c("SLC39A11 (Muscle isoQTL)", "COQ3 (Liver isoQTL)", "ACTL6A (Liver apaQTL)",
            "MRPL47 (Liver apaQTL)", "GHITM (Liver exonQTL)", "MPRIP (Muscle sQTL)"),
  eq_h4 = 100.0 * c(0.847819211752102, 0.857435103396755, 0.369656050596130,
                    0.0688778518713359, 0.0213528891423291, 0.0579084763491598)
)
s10d_f <- merge(
  s5f_meta,
  s10d_f[, .(
    cid = comparison_id,
    gae = 100.0 * as.numeric(moloc_GAE_PPA),
    ind = 100.0 * pmax(0, as.numeric(moloc_GA_shared_probability) - as.numeric(moloc_GAE_PPA))
  )],
  by = "cid", sort = FALSE
)
stopifnot(nrow(s10d_f) == 6L, all(is.finite(s10d_f$eq_h4)))
df_f <- melt(s10d_f, id.vars = "locus", measure.vars = c("eq_h4", "gae", "ind"),
             variable.name = "m_key", value.name = "val")
df_f[, metric := c(eq_h4 = "eQTL PP.H4", gae = "Shared with expression (GAE)",
                   ind = "Distinct from expression (GA+GA.E)")[as.character(m_key)]]
df_f[, met_f := factor(metric, levels = c("eQTL PP.H4", "Shared with expression (GAE)", "Distinct from expression (GA+GA.E)"))]
df_f[, loc_f := factor(locus, levels = c("SLC39A11 (Muscle isoQTL)", "COQ3 (Liver isoQTL)", "ACTL6A (Liver apaQTL)",
                                         "MRPL47 (Liver apaQTL)", "GHITM (Liver exonQTL)", "MPRIP (Muscle sQTL)"))]
df_f[, yi := as.numeric(loc_f)]
df_f[, yy := yi + c(-0.26, 0.0, 0.26)[as.integer(met_f)]]
p_s5f <- ggplot(df_f) +
  annotate("rect", xmin = 0, xmax = 100, ymin = 0.45, ymax = 2.48, fill = "#F8FAFC") +
  annotate("segment", x = 0, xend = 100, y = 2.50, yend = 2.50, colour = "#64748B", linewidth = 0.38) +
  geom_vline(xintercept = 80, colour = "#64748B", alpha = 0.78, linewidth = 0.38) +
  geom_rect(aes(xmin = 0, xmax = val, ymin = yy - 0.105, ymax = yy + 0.105, fill = met_f), colour = NA) +
  geom_text(aes(x = val + 2.6, y = yy, label = sprintf("%.1f%%", val)),
            hjust = 0, vjust = 0.5, size = 5.4 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(
    values = c("Distinct from expression (GA+GA.E)" = "#5F9856", "Shared with expression (GAE)" = "#748EBB", "eQTL PP.H4" = "#CC625F"),
    breaks = c("Distinct from expression (GA+GA.E)", "Shared with expression (GAE)", "eQTL PP.H4"), name = NULL
  ) +
  scale_y_continuous(breaks = 1:6, labels = levels(df_f$loc_f), expand = c(0, 0)) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 118), ylim = c(0.45, 6.55), clip = "off") +
  labs(x = "Posterior probability (%)", y = NULL) +
  guides(x = guide_axis(cap = "upper"), fill = guide_legend(nrow = 1)) +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(2.1, "mm"),
        legend.text = element_text(size = 5.8, face = "bold", colour = "#000000"), legend.margin = margin(b = -1.0, unit = "mm"),
        axis.text.y = element_text(size = 5.8, face = "bold", colour = "#000000"), axis.text.x = element_text(size = 5.8, colour = "#000000"),
        plot.margin = margin(1.2, 1.4, 1.0, 1.2, "mm"))

save_panel_pdf("FigS3e", 175.7, 66.7, function() {
  print(p_s5f, newpage = FALSE)
})
