#!/usr/bin/env Rscript
# Install CRAN dependencies for Huaxi-molQTL

cran_pkgs <- c(
  "data.table", "ggplot2", "patchwork", "scales", "ggrepel",
  "jsonlite", "readxl", "gtable", "coloc", "susieR", "remotes"
)
missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0L) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

# remotes::install_github("clagiamba/moloc")
# remotes::install_github("jrs95/hyprcoloc")
# remotes::install_github("StatFunGen/colocboost")
cat("[OK] CRAN dependencies checked/installed:", paste(cran_pkgs, collapse = ", "), "\n")
