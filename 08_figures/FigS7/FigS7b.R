#!/usr/bin/env Rscript
# Figure S7b: coloc.susie vs coloc.abf posterior probability comparison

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

coloc <- read_tsv_fast(file.path(LAP3_BASE, "tables", "ws3_unified_coloc_results.tsv"))

full_c <- coloc[window == "Full_1Mb", .(
  sh4 = suppressWarnings(max(as.numeric(susie_H4_1e5), na.rm = TRUE)),
  ah4 = suppressWarnings(max(as.numeric(abf_H4_1e5), na.rm = TRUE))
), by = .(trait1, trait2)]
tr_b <- c("spleenweight", "knuckle", "boneweight", "hind_shin", "hind_leg_length", "fore_shin", "heartweight", "headweight")
tr_b_f <- factor(tr_b, levels = tr_b, labels = pretty_trait_full(tr_b))
specs_b <- data.table(
  trait2 = c("muscle_NCAPG_Orig_eQTL", "muscle_NCAPG_Orig_eQTL", "muscle_LAP3_exonQTL_E6_constit"),
  meth   = c("SuSiE", "ABF", "ABF"),
  lbl    = c("NCAPG eQTL (SuSiE)", "NCAPG eQTL (ABF)", "LAP3 Exon 6 (ABF)"),
  col    = c("#748EBB", "#F9B063", "#F18072")
)
b_list <- lapply(seq_len(nrow(specs_b)), function(si) {
  sp <- specs_b[si]
  vals <- vapply(tr_b, function(t) {
    h <- full_c[trait1 == t & trait2 == sp$trait2]
    if (!nrow(h)) return(NA_real_)
    v <- if (sp$meth == "SuSiE") h$sh4[1] else h$ah4[1]
    if (is.finite(v)) v else NA_real_
  }, numeric(1))
  data.table(tr = tr_b_f, pp = vals, lbl = sp$lbl)
})
dt_8b <- rbindlist(b_list)
dt_8b[, lbl := factor(lbl, levels = specs_b$lbl)]
p_s8b <- ggplot(dt_8b, aes(x = tr, y = pp, fill = lbl)) +
  geom_hline(yintercept = 0.8, colour = "#64748B", alpha = 0.78, linewidth = 0.38) +
  geom_col(position = position_dodge(0.76), width = 0.68, colour = NA, na.rm = TRUE) +
  geom_text(data = dt_8b[!is.finite(pp)], aes(x = as.numeric(tr) - 0.253, y = 0.03, label = "NA"),
            angle = 90, hjust = 0, vjust = 0.5, size = 5.25 / .pt, fontface = "bold", family = "Arial", colour = "#000000", inherit.aes = FALSE) +
  scale_fill_manual(values = setNames(specs_b$col, specs_b$lbl), name = NULL) +
  scale_y_continuous(limits = c(0, 1.06), expand = c(0, 0)) +
  labs(x = NULL, y = "Colocalization PP.H4") +
  theme_supp() +
  theme(legend.position = "top", legend.key.size = unit(1.9, "mm"),
        legend.text = element_text(size = 5.6, colour = "#000000"), legend.margin = margin(b = -1.0, unit = "mm"),
        axis.text.x = element_text(angle = 40, hjust = 1, size = 5.6, face = "bold", colour = "#000000"),
        plot.margin = margin(1.2, 1.5, 0.8, 1.2, "mm"))

save_panel_pdf("FigS7b", 89.7, 44.0, function() {
  print(p_s8b, newpage = FALSE)
})
