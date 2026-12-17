#!/usr/bin/env Rscript
# Figure 3h: Cross-tissue colocalization PP.H4 matrix at ACTL6A and MRPL47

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

mrpl_h4 <- read_tsv_fast(file.path(MC_DIR, "all_trait_coloc_at_both_genes.tsv.gz"))

h4_agg <- mrpl_h4[Trait == "cattlehide_weight" & gene_symbol %in% c("ACTL6A", "MRPL47"),
                  .(h4 = max(as.numeric(PP.H4.abf), na.rm = TRUE)),
                  by = .(gene_symbol, Tissue, Modality)]
h4_agg[, mod := fifelse(Modality %in% c("exQTL", "eeQTL"), "exonQTL", Modality)]
h4_agg[, ctx := sprintf("%s %s", gene_symbol, ifelse(Tissue == "liver", "Liver", "Muscle"))]
grid_f <- CJ(
  ctx = c("ACTL6A Liver", "ACTL6A Muscle", "MRPL47 Liver", "MRPL47 Muscle"),
  mod = c("eQTL", "exonQTL", "isoQTL", "sQTL", "stQTL", "apaQTL")
)
dt_mat <- merge(grid_f, h4_agg[, .(ctx, mod, h4)], by = c("ctx", "mod"), all.x = TRUE)
dt_mat[, ctx_f := factor(ctx, levels = c("ACTL6A Liver", "ACTL6A Muscle", "MRPL47 Liver", "MRPL47 Muscle"))]
dt_mat[, mod_f := factor(mod, levels = rev(c("eQTL", "exonQTL", "isoQTL", "sQTL", "stQTL", "apaQTL")))]
dt_mat[, lbl := fifelse(is.finite(h4), sprintf("%.2f", h4), "N/A")]
dt_mat[, tcol := fifelse(is.finite(h4) & h4 >= 0.78, "#FFFFFF", "#000000")]
dt_mat[, hit := is.finite(h4) & h4 >= 0.80]
p_mrpl_mat <- ggplot(dt_mat, aes(x = ctx_f, y = mod_f)) +
  geom_tile(aes(fill = h4), colour = "#E2E8F0", linewidth = 0.30) +
  geom_tile(data = dt_mat[hit == TRUE], fill = NA, colour = "#000000", linewidth = 0.68) +
  geom_text(aes(label = lbl, colour = tcol, fontface = ifelse(hit, "bold", "plain")),
            size = 5.40 / .pt, family = "Arial") +
  scale_fill_gradientn(
    colours = c("#FFFFFF", "#FCECCA", "#FCC3B4", "#F07874", "#CC625F"),
    values  = scales::rescale(c(0, 0.25, 0.55, 0.78, 1.00)),
    limits  = c(0, 1), breaks = c(0, 0.5, 1.0), labels = c("0", "0.5", "1"),
    na.value = "#F1F5F9", name = "PP.H4",
    guide = guide_colorbar(display = "rectangles", nbin = 64, barheight = unit(1.5, "mm"), barwidth = unit(18, "mm"),
                           ticks = TRUE, ticks.colour = "#000000", frame.colour = "#000000")
  ) +
  scale_colour_identity() +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "GWAS colocalization (PP.H4)", y = NULL) +
  theme_f3() +
  theme(legend.position = "top",
        legend.title = element_text(size = 5.30, face = "bold", colour = "#000000", margin = margin(r = 1.5, unit = "mm")),
        legend.text = element_text(size = 5.25, colour = "#000000"),
        legend.margin = margin(0, 0, -1.2, 0, "mm"),
        axis.line = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.x = element_line(colour = "#000000", linewidth = 0.32),
        axis.text.x = element_text(angle = 38, hjust = 1, vjust = 1, size = 5.35, face = "bold", colour = "#000000"),
        axis.text.y = element_text(size = 5.40, face = "bold", colour = "#000000"),
        axis.title.x = element_text(size = 5.55, colour = "#000000"),
        plot.margin = margin(0.6, 0.8, 0.4, 0.6, "mm"))

save_panel_pdf("Fig3h", 76.5, 65.7, function() {
  print(p_mrpl_mat, newpage = FALSE)
})
