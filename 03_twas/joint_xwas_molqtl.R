# Cross-modality S-PrediXcan TWAS aggregation and Benjamini-Hochberg FDR calibration

stopifnot(all(nzchar(Sys.getenv(c("HUAXI_PROJECT_ROOT")))))
library(data.table)
P <- Sys.getenv("HUAXI_PROJECT_ROOT")
O <- file.path(P, 'twas/joint_xwas')
dir.create(O, recursive = TRUE, showWarnings = FALSE)
readtab <- function(p) {
  fread(p, na.strings = c('NA', 'NaN', ''), showProgress = FALSE)
}
files <- list.files(
  file.path(P, 'twas/results'),
  pattern = '\\.csv$',
  recursive = TRUE,
  full.names = TRUE
)
stopifnot(length(files) == 516L)
x <- rbindlist(
  lapply(files, function(f) {
    d <- readtab(f)
    d[, `:=`(
      tissue = basename(dirname(dirname(f))),
      qtl_input = basename(dirname(f)),
      trait = sub('\\.csv$', '', basename(f)),
      xwas_source = f
    )]
    d
  }),
  fill = TRUE
)
setnames(x, 'gene', 'phe_id')
x[,
  qtl := fcase(
    qtl_input == 'eeQTL' , 'exonQTL' , qtl_input == 'splice' , 'sQTL' ,
    default = qtl_input
  )
]
keys <- c('tissue', 'qtl', 'phe_id')
stopifnot(
  !anyDuplicated(x[, c(keys, 'trait'), with = FALSE]),
  all(is.finite(x$pvalue)),
  all(x$pvalue >= 0 & x$pvalue <= 1)
)
x[, xwas_fdr_trait := p.adjust(pvalue, 'BH'), by = trait]
x[, xwas_fdr_global := p.adjust(pvalue, 'BH')]
x[,
  xwas_fdr_stratum_secondary := p.adjust(pvalue, 'BH'),
  by = .(trait, tissue, qtl)
]
old <- readtab(file.path(
  P,
  'results/source_data/BH_all_phenotypes.tsv'
))
old <- old[, .(
  tissue,
  qtl,
  phe_id,
  qtl_original_beta_p = beta_p,
  qtl_original_fdr = bh_fdr
)]
stopifnot(!anyDuplicated(old[, ..keys]))
x <- merge(x, old, by = keys, all.x = TRUE, sort = FALSE)
groups <- unique(x[, .(tissue, qtl)])
meta <- list()
status <- list()
counts <- list()
current <- list()
for (i in seq_len(nrow(groups))) {
  t <- groups$tissue[i]
  q <- groups$qtl[i]
  d <- file.path(P, 'conditional_signals', t, q)
  complete <- file.exists(file.path(d, 'CONDITIONAL_COMPLETED.json'))
  meta[[i]] <- data.table(
    tissue = t,
    qtl = q,
    conditional_complete = complete,
    covariance_comparison = if (t == 'liver' && q == 'apaQTL') {
      'QTLtools_new302_vs_SuSiE_old299'
    } else if (q == 'stQTL') {
      'SuSiE_autoPCs_QTLtools_adjustment_requires_comparison'
    } else {
      'see_input_provenance'
    }
  )
  if (file.exists(file.path(d, 'BH.all.tsv'))) {
    b <- readtab(file.path(d, 'BH.all.tsv'))
    current[[i]] <- b[, .(
      tissue = t,
      qtl = q,
      phe_id,
      qtl_current_beta_p = beta_p,
      qtl_current_fdr = BH_FDR
    )]
  }
  if (complete) {
    b <- readtab(file.path(d, 'independent_signal_counts.tsv'))
    setnames(
      b,
      c('phenotype_id', 'n_independent_signals'),
      c('phe_id', 'conditional_forward_rank_count')
    )
    v <- readtab(file.path(d, 'independent_signals.tsv'))
    v <- v[,
      .(conditional_backward_best_count = .N),
      by = .(tissue, qtl, phe_id = phenotype_id)
    ]
    counts[[i]] <- merge(b, v, by = keys, all.x = TRUE)
  }
  sf <- list.files(
    file.path(P, 'independent_signals', t, q, 'models'),
    pattern = '\\.status.tsv$',
    full.names = TRUE
  )
  if (length(sf)) {
    status[[i]] <- rbindlist(
      lapply(sf, function(f) tryCatch(readtab(f), error = function(e) NULL)),
      fill = TRUE
    )
  }
}
for (b in list(rbindlist(meta), rbindlist(current), rbindlist(counts))) {
  if (nrow(b)) {
    kk <- intersect(keys, names(b))
    stopifnot(!anyDuplicated(b[, ..kk]))
    x <- merge(x, b, by = kk, all.x = TRUE, sort = FALSE)
  }
}
s <- rbindlist(status, fill = TRUE)
if (nrow(s)) {
  s <- s[,
    intersect(c(keys, 'status', 'n', 'n_variants', 'n_CS', 'model'), names(s)),
    with = FALSE
  ]
  setnames(
    s,
    setdiff(names(s), keys),
    paste0('susie_', setdiff(names(s), keys))
  )
  stopifnot(!anyDuplicated(s[, ..keys]))
  x <- merge(x, s, by = keys, all.x = TRUE, sort = FALSE)
}
if (!'susie_status' %in% names(x)) {
  x[, susie_status := NA_character_]
}
x[
  is.na(susie_status),
  susie_status := fifelse(
    !is.na(qtl_original_fdr) & qtl_original_fdr <= .05,
    'pending_or_missing_selected_model',
    'not_in_original_BH_SuSiE_selection'
  )
]
x[,
  quality_priority := trait %chin%
    c('marbling', 'fat_coverage_rate', 'loin__eye_muscle_area')
]
x[,
  gene_id_embedded := ifelse(
    grepl('ENSBTAG[0-9]+', phe_id),
    sub('.*?(ENSBTAG[0-9]+).*', '\\1', phe_id, perl = TRUE),
    NA_character_
  )
]
x[,
  evidence := fcase(
    xwas_fdr_trait <= .05 & qtl_current_fdr <= .05 , 'xWAS_and_current_cisQTL' , xwas_fdr_trait <= .05 , 'xWAS_only_or_QTL_unavailable' ,
    default = 'not_xWAS_FDR_significant'
  )
]
setorder(x, trait, xwas_fdr_trait, pvalue)
fwrite(
  x,
  file.path(O, 'all_joint_results.tsv.gz'),
  sep = '\t',
  compress = 'gzip'
)
fwrite(
  x[xwas_fdr_trait <= .05],
  file.path(O, 'significant_joint_candidates.tsv'),
  sep = '\t'
)
fwrite(
  x[quality_priority & xwas_fdr_trait <= .05],
  file.path(O, 'quality_trait_candidates.tsv'),
  sep = '\t'
)
summary <- x[,
  .(
    n_tests = .N,
    n_xwas_fdr = sum(xwas_fdr_trait <= .05),
    n_global_fdr = sum(xwas_fdr_global <= .05),
    n_xwas_and_qtl = sum(
      xwas_fdr_trait <= .05 & qtl_current_fdr <= .05,
      na.rm = TRUE
    )
  ),
  by = .(trait, tissue, qtl, quality_priority)
]
fwrite(summary, file.path(O, 'trait_group_summary.tsv'), sep = '\t')
fwrite(
  rbindlist(meta),
  file.path(O, 'analysis_status_snapshot.tsv'),
  sep = '\t'
)
capture.output(sessionInfo(), file = file.path(O, 'R_sessionInfo.txt'))
writeLines(
  c(
    paste('Snapshot:', Sys.time()),
    paste('Files:', length(files)),
    paste('Rows:', nrow(x)),
    paste('Primary significant:', sum(x$xwas_fdr_trait <= .05)),
    paste('Global significant:', sum(x$xwas_fdr_global <= .05)),
    paste(
      'Quality significant:',
      sum(x$quality_priority & x$xwas_fdr_trait <= .05)
    )
  ),
  file.path(O, 'COMPLETED.txt')
)
