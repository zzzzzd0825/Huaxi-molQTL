#!/usr/bin/env Rscript
# Figure S3a: Trait coverage by colocalization and TWAS across categories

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

s2a  <- load_xlsx_subtable("Table S2", "Table S2a")
s10a <- load_xlsx_subtable("Table S8", "Table S8a")
s12  <- load_xlsx_subtable("Table S9")

coloc_trs <- unique(s10a[as.numeric(PP.H4.abf) >= 0.8]$Trait)
twas_trs  <- unique(s12$trait)
union_trs <- union(coloc_trs, twas_trs)
dt_a <- s2a[, .(tot = .N,
                n_c = sum(`Trait ID` %in% coloc_trs),
                n_t = sum(`Trait ID` %in% twas_trs),
                n_u = sum(`Trait ID` %in% union_trs)), by = Category]
setorder(dt_a, -tot)
dt_a[, idx := .N:1]
dt_a_m <- melt(dt_a, id.vars = c("Category", "idx", "tot"), measure.vars = c("n_c", "n_t"), variable.name = "typ", value.name = "cnt")
dt_a_m[, typ_lbl := factor(ifelse(typ == "n_c", "Colocalization PP.H4 \u2265 0.8", "TWAS FDR < 0.05"),
                           levels = c("Colocalization PP.H4 \u2265 0.8", "TWAS FDR < 0.05"))]
p_s4a <- ggplot(dt_a, aes(y = factor(idx, levels = rev(dt_a$idx)))) +
  geom_col(aes(x = tot), width = 0.64, fill = "#E5E7EB", colour = NA) +
  geom_col(data = dt_a_m, aes(x = cnt, y = factor(idx, levels = rev(dt_a$idx)), fill = typ_lbl), position = position_dodge(0.55), width = 0.50, colour = NA) +
  geom_text(aes(x = tot + 0.35, label = sprintf("%d/%d (union: %d)", n_c, tot, n_u)), hjust = 0, size = 5.35 / .pt, fontface = "bold", family = "Arial", colour = "#000000") +
  scale_fill_manual(values = setNames(c("#8CD0C3", "#748EBB"), c("Colocalization PP.H4 \u2265 0.8", "TWAS FDR < 0.05")), name = NULL) +
  scale_y_discrete(breaks = as.character(dt_a$idx), labels = dt_a$Category) +
  coord_cartesian(xlim = c(0, max(dt_a$tot) + 12.2)) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "Traits (colocalized / total; union with TWAS)", y = NULL) +
  theme_supp() +
  theme(legend.position = "inside", legend.position.inside = c(0.97, 0.06), legend.justification = c(1, 0),
        legend.key.size = unit(2.0, "mm"),
        legend.text = element_text(size = 5.5, colour = "#000000"), axis.text.y = element_text(size = 5.8, face = "bold", colour = "#000000"),
        plot.margin = margin(1.5, 1.5, 1.0, 1.2, "mm"))

save_panel_pdf("FigS3a", 94.2, 66.2, function() {
  print(p_s4a, newpage = FALSE)
})
