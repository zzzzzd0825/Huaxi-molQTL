#!/usr/bin/env Rscript
# Figure 5d: BTA6 TWAS significance across modalities and complex traits

resolve_fig_panel_dir <- function() {
  if (exists("PANEL_DIR", inherits = TRUE) && dir.exists(get("PANEL_DIR", inherits = TRUE))) {
    return(get("PANEL_DIR", inherits = TRUE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) > 0L) {
    d <- dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "Fig5_common.R"))) return(d)
  }
  for (cand in c(
    ".",
    "08_figures/Fig5",
    file.path(Sys.getenv("HUAXI_PROJECT_ROOT", "."), "08_figures", "Fig5")
  )) {
    if (file.exists(file.path(cand, "Fig5_common.R"))) {
      return(normalizePath(cand, winslash = "/", mustWork = FALSE))
    }
  }
  stop("Cannot locate 08_figures/Fig5 directory; run from repository root or set HUAXI_PROJECT_ROOT.")
}
PANEL_DIR <- resolve_fig_panel_dir()
source(file.path(PANEL_DIR, "Fig5_common.R"))

df_twas <- read_tsv_fast(file.path(AUX_F6, "twas_bta6_matrix.tsv"))
twas_tr_map <- c(
  "Spleen wt" = "Spleen weight",
  "Knuckle"   = "Knuckle",
  "Hind leg"  = "Hind leg length",
  "Bone wt"   = "Bone weight",
  "Heart wt"  = "Heart weight",
  "Liver wt"  = "Liver weight"
)
twas_col_map <- c(
  "LAP3 sQTL"  = "LAP3 sQTL",
  "LAP3 stQTL" = "LAP3 stQTL",
  "LAP3 eQTL"  = "LAP3 eQTL",
  "LAP3 iso"   = "LAP3 isoQTL",
  "LAP3 exQTL" = "LAP3 exonQTL",
  "NCAPG"      = "NCAPG",
  "LCORL"      = "LCORL"
)
dt_5d <- copy(df_twas)
dt_5d[, z := as.numeric(zscore)]
dt_5d[, is_sig := is.finite(z)]
dt_5d[, tr_full := unname(twas_tr_map[trait_label])]
dt_5d[, col_full := unname(twas_col_map[col_label])]
dt_5d[, cf := factor(col_full, levels = c("LAP3 sQTL", "LAP3 stQTL", "LAP3 eQTL", "LAP3 isoQTL", "LAP3 exonQTL", "NCAPG", "LCORL"))]
dt_5d[, tf := factor(tr_full, levels = rev(c("Spleen weight", "Knuckle", "Hind leg length", "Bone weight", "Heart weight", "Liver weight")))]
dt_5d[, ztxt := ifelse(is_sig, ifelse(z < 0, paste0("\u2212", sprintf("%.1f", abs(z))), sprintf("+%.1f", z)), "")]
dt_5d[, tcol := ifelse(is_sig & abs(z) >= 5.5, "#FFFFFF", COL_BLK)]

p5d_twas <- ggplot(dt_5d, aes(x = cf, y = tf)) +
  geom_tile(fill = "#F8FAFC", colour = "#E2E8F0", linewidth = 0.40) +
  geom_vline(xintercept = 5.5, colour = COL_BLK, linewidth = 0.60) +
  geom_point(data = dt_5d[is_sig == FALSE], shape = 16, size = 1.25, colour = COL_MUTE) +
  geom_point(data = dt_5d[is_sig == TRUE], aes(fill = z, size = abs(z)), shape = 21, colour = COL_BLK, stroke = 0.35) +
  geom_text(data = dt_5d[is_sig == TRUE], aes(label = ztxt, colour = tcol), fontface = "bold", size = 5.30 / .pt, family = "Arial") +
  scale_colour_identity() +
  scale_size_continuous(range = c(4.65, 5.75), guide = "none") +
  scale_fill_gradient2(low = COL_BLUE, mid = "#F1F5F9", high = COL_CRIM, midpoint = 0.0,
                       limits = c(-7.5, 6.5), breaks = c(-6, -3, 0, 3, 6), name = "TWAS Z",
                       guide = guide_colorbar(display = "rectangles", nbin = 64, barheight = unit(1.7, "mm"), barwidth = unit(24, "mm"),
                                              ticks = TRUE, ticks.colour = COL_BLK, frame.colour = COL_BLK)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_cartesian(ylim = c(0.5, 6.5), expand = FALSE, clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_f5(base_pt = 5.75) +
  theme(legend.position = "top",
        legend.title = element_text(size = 5.45, face = "bold", colour = COL_BLK, margin = margin(r = 1.5, unit = "mm")),
        legend.text = element_text(size = 5.35, colour = COL_BLK),
        legend.margin = margin(0, 0, -1.4, 0, "mm"),
        axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 36, hjust = 1, vjust = 1, size = 5.25, face = "bold", colour = COL_BLK),
        axis.text.y = element_text(size = 5.45, face = "bold", colour = COL_BLK),
        plot.margin = margin(0.2, 0.8, 1.2, 0.4, "mm"))

save_panel_pdf("Fig5d", 97.0, 38.5, function() {
  print(p5d_twas, newpage = FALSE)
})
