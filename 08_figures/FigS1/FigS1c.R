#!/usr/bin/env Rscript
# Figure S1c: Exclusive multi-modality UpSet intersections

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

up_rows  <- data.table::fread(file.path(OUT_ROOT, "figure_data/gene_upset", "source_data", "exclusive_intersections.tsv"),
colClasses = list(character = "pattern"), encoding = "UTF-8", showProgress = FALSE)

up_wide <- dcast(up_rows, pattern ~ tolower(tissue), value.var = "genes", fill = 0)
up_wide[, tot := liver + muscle]
setorder(up_wide, -tot)
top12 <- up_wide[1:min(12L, .N)]
top12[, rk := seq_len(.N)]
up_bar <- melt(top12, id.vars = "rk", measure.vars = c("liver", "muscle"), variable.name = "tis", value.name = "genes")
up_bar[, tis_lbl := ifelse(tis == "liver", "Liver", "Muscle")]

p_s1f1 <- ggplot(up_bar, aes(x = factor(rk), y = genes, fill = tis_lbl)) +
  geom_col(position = position_dodge(0.72), width = 0.64, colour = NA) +
  scale_fill_manual(values = c(Liver = "#F18072", Muscle = "#80B1D2"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
  labs(x = NULL, y = "Exclusive mapped genes") +
  theme_supp() +
  theme(legend.position = "inside", legend.position.inside = c(0.96, 0.94), legend.justification = c(1, 1),
        legend.key.size = unit(2.1, "mm"), legend.text = element_text(size = 5.8, face = "bold", colour = "#000000"),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.margin = margin(1.8, 1.5, 0.4, 1.2, "mm"))

dot_list <- list(); seg_list <- list()
for (ri in seq_len(nrow(top12))) {
  pat_str <- gsub(" ", "0", sprintf("%7s", as.character(top12$pattern[ri])))
  chars <- strsplit(pat_str, "")[[1]]
  on_y <- integer(0)
  for (qi in seq_len(7L)) {
    yy <- 8L - qi; hit <- chars[qi] == "1"
    if (hit) on_y <- c(on_y, yy)
    dot_list[[length(dot_list) + 1L]] <- data.table(x = ri, y = yy, col = if (hit) QCOL[QLEV[qi]] else "#E2E8F0", hit = hit)
  }
  if (length(on_y) > 1L) seg_list[[length(seg_list) + 1L]] <- data.table(x = ri, ymin = min(on_y), ymax = max(on_y))
}
dt_dots <- rbindlist(dot_list); dt_segs <- rbindlist(seg_list)
p_s1f2 <- ggplot() +
  geom_segment(data = dt_segs, aes(x = x, xend = x, y = ymin, yend = ymax), colour = "#334155", linewidth = 0.60) +
  geom_point(data = dt_dots, aes(x = x, y = y, fill = col, shape = ifelse(hit, 21, 16), size = ifelse(hit, 2.2, 1.2)), colour = "#000000", stroke = 0.30) +
  scale_fill_identity() + scale_shape_identity() + scale_size_identity() +
  scale_x_continuous(breaks = 1:12, labels = paste0("#", 1:12), limits = c(0.4, 12.6), expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:7, labels = rev(map_phen(QLEV)), limits = c(0.4, 7.6), expand = c(0, 0)) +
  labs(x = "Intersection rank", y = NULL) +
  theme_supp() +
  theme(axis.text.y = element_text(size = 5.8, face = "bold", colour = "#000000"),
        axis.text.x = element_text(size = 5.8, face = "bold", colour = "#000000"),
        plot.margin = margin(0.4, 1.5, 1.2, 1.2, "mm"))

save_panel_pdf("FigS1c", 88.8, 65.2, function() {
  print(p_s1f1 / p_s1f2 + plot_layout(heights = c(0.50, 0.50)), newpage = FALSE)
})
