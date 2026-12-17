# moloc and HyPrColoc multi-trait colocalization worker

conda_root <- Sys.getenv("HUAXI_CONDA_ROOT", "")
CODE <- dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]),
  mustWork = TRUE
))
a <- commandArgs(TRUE)
O <- normalizePath(a[1], mustWork = TRUE)
id <- a[2]
P <- dirname(O)
version <- 'three_trait_full_native_conda_v1'
extra_libs <- c(
  if (nzchar(conda_root)) file.path(conda_root, "envs/plot/lib/R/library") else character(0),
  file.path(P, 'R_libs')
)
.libPaths(c(extra_libs[dir.exists(extra_libs)], .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(Matrix)
  library(moloc)
  library(hyprcoloc)
  library(coloc)
})
setDTthreads(1)
source(file.path(CODE, 'helpers.R'))
input <- readRDS(file.path(O, 'inputs', paste0(id, '.rds')))
stopifnot(identical(input$identity$comparison_id, id))
dat <- align_three(input$data)
dest <- file.path(O, 'results', id)
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
marker <- file.path(dest, 'COMPLETED.json')
if (file.exists(marker)) {
  previous <- read_json(marker, simplifyVector = TRUE)
  stopifnot(
    previous$complete,
    previous$analysis_version == version,
    previous$comparison_id == id,
    previous$n_SNPs == nrow(dat[[1]])
  )
  quit(status = 0)
}
started <- Sys.time()
set.seed(20261013)
settings <- rbindlist(list(
  data.table(
    setting = 'paper_priors_mixture',
    p1 = 1e-4,
    p2 = 1e-6,
    p3 = 1e-7,
    variance = 'mixture'
  ),
  data.table(
    setting = 'paper_priors_common_W',
    p1 = 1e-4,
    p2 = 1e-6,
    p3 = 1e-7,
    variance = 'common_W'
  ),
  data.table(
    setting = 'half_shared_priors_mixture',
    p1 = 1e-4,
    p2 = 5e-7,
    p3 = 5e-8,
    variance = 'mixture'
  ),
  data.table(
    setting = 'half_shared_priors_common_W',
    p1 = 1e-4,
    p2 = 5e-7,
    p3 = 5e-8,
    variance = 'common_W'
  ),
  data.table(
    setting = 'tenth_shared_priors_mixture',
    p1 = 1e-4,
    p2 = 1e-7,
    p3 = 1e-8,
    variance = 'mixture'
  ),
  data.table(
    setting = 'tenth_shared_priors_common_W',
    p1 = 1e-4,
    p2 = 1e-7,
    p3 = 1e-8,
    variance = 'common_W'
  )
))
moloc_rows <- list()
moloc_raw <- list()
for (i in seq_len(nrow(settings))) {
  setting <- settings[i]
  warning_text <- character()
  ans <- withCallingHandlers(
    moloc_test(
      dat,
      prior_var = if (setting$variance == 'mixture') {
        c(.01, .1, .5)
      } else {
        'default'
      },
      priors = c(setting$p1, setting$p2, setting$p3),
      save.SNP.info = FALSE
    ),
    warning = function(w) {
      warning_text <<- c(warning_text, conditionMessage(w))
      invokeRestart('muffleWarning')
    }
  )
  pp <- as.data.table(ans[[1]], keep.rownames = 'native_pattern')
  stopifnot(
    nrow(pp) == 15L,
    all(is.finite(pp$PPA) & pp$PPA >= 0 & pp$PPA <= 1),
    abs(sum(pp$PPA) - 1) < 1e-10,
    ans$nsnps == nrow(dat[[1]])
  )
  pp[, `:=`(
    comparison_id = id,
    setting = setting$setting,
    pattern = vapply(native_pattern, pattern_label, character(1)),
    p1 = setting$p1,
    p2 = setting$p2,
    p3 = setting$p3,
    effect_prior_variance = setting$variance,
    warnings = paste(unique(warning_text), collapse = ' | ')
  )]
  moloc_rows[[setting$setting]] <- pp
  moloc_raw[[setting$setting]] <- ans
}
fwrite(
  rbindlist(moloc_rows),
  file.path(dest, 'moloc_posteriors.tsv'),
  sep = '\t'
)
saveRDS(moloc_raw, file.path(dest, 'moloc_results.rds'))

betas <- do.call(cbind, lapply(dat, function(d) d$BETA / d$sdY))
ses <- do.call(cbind, lapply(dat, function(d) d$SE / d$sdY))
rownames(betas) <- rownames(ses) <- dat[[1]]$SNP
colnames(betas) <- colnames(ses) <- c('G', 'A', 'E')
hypr_rows <- list()
hypr_raw <- list()
hypr_summary <- list()
credible <- list()
for (pc in c(.02, .01, .005)) {
  for (threshold in c(.5, .7, .9)) {
    label <- paste0(
      'pc_',
      format(pc, scientific = FALSE),
      '_threshold_',
      threshold
    )
    ans <- hyprcoloc(
      betas,
      ses,
      trait.names = c('G', 'A', 'E'),
      snp.id = dat[[1]]$SNP,
      trait.subset = as.integer(1:3),
      ld.matrix = Diagonal(nrow(betas)),
      prior.1 = 1e-4,
      prior.c = pc,
      reg.thresh = threshold,
      align.thresh = threshold,
      ind.traits = TRUE,
      snpscores = TRUE
    )
    z <- as.data.table(ans$results)
    stopifnot(all(
      is.na(z$posterior_prob) |
        (is.finite(z$posterior_prob) &
          z$posterior_prob >= 0 &
          z$posterior_prob <= 1)
    ))
    flags <- c(GA = FALSE, GE = FALSE, AE = FALSE, GAE = FALSE)
    for (k in seq_len(nrow(z))) {
      tr <- strsplit(as.character(z$traits[k]), ', ', fixed = TRUE)[[1]]
      if (is.na(z$traits[k]) || identical(tr, 'None')) {
        next
      }
      stopifnot(all(tr %in% c('G', 'A', 'E')), length(tr) >= 2L)
      flags['GA'] <- flags['GA'] || all(c('G', 'A') %in% tr)
      flags['GE'] <- flags['GE'] || all(c('G', 'E') %in% tr)
      flags['AE'] <- flags['AE'] || all(c('A', 'E') %in% tr)
      flags['GAE'] <- flags['GAE'] || all(c('G', 'A', 'E') %in% tr)
      score <- ans[[2]][[k]]
      stopifnot(
        length(score) == nrow(betas),
        abs(sum(score) - 1) < 1e-6,
        all(is.finite(score) & score >= 0),
        all(names(score) %in% dat[[1]]$SNP)
      )
      members <- credible_members(score)
      credible[[length(credible) + 1L]] <- data.table(
        comparison_id = id,
        setting = label,
        cluster = z$traits[k],
        SNP = members,
        conditional_shared_variant_probability = as.numeric(score[members])
      )
    }
    z[, `:=`(
      comparison_id = id,
      setting = label,
      prior_1 = 1e-4,
      prior_c = pc,
      regional_threshold = threshold,
      alignment_threshold = threshold,
      independence_assumption = TRUE
    )]
    hypr_rows[[label]] <- z
    hypr_raw[[label]] <- ans
    hypr_summary[[label]] <- data.table(
      comparison_id = id,
      setting = label,
      prior_c = pc,
      threshold = threshold,
      GA_same_cluster = flags['GA'],
      GE_same_cluster = flags['GE'],
      AE_same_cluster = flags['AE'],
      GAE_same_cluster = flags['GAE'],
      n_reported_clusters = sum(!is.na(z$traits) & z$traits != 'None')
    )
  }
}
fwrite(
  rbindlist(hypr_rows, fill = TRUE),
  file.path(dest, 'hyprcoloc_clusters.tsv'),
  sep = '\t'
)
fwrite(
  rbindlist(hypr_summary),
  file.path(dest, 'hyprcoloc_membership.tsv'),
  sep = '\t'
)
if (length(credible)) {
  fwrite(
    rbindlist(credible),
    file.path(dest, 'hyprcoloc_credible_sets.tsv'),
    sep = '\t'
  )
}
saveRDS(hypr_raw, file.path(dest, 'hyprcoloc_results.rds'))

pairs <- list(GA = c(1, 2), GE = c(1, 3), AE = c(2, 3))
pair_rows <- list()
for (pair in names(pairs)) {
  for (prior in c(1e-5, 5e-6, 1e-6)) {
    ds <- lapply(dat[pairs[[pair]]], function(d) {
      list(
        snp = d$SNP,
        beta = d$BETA,
        varbeta = d$SE^2,
        MAF = d$MAF,
        N = d$N[1],
        sdY = d$sdY[1],
        type = 'quant'
      )
    })
    answer <- suppressWarnings(coloc.abf(
      ds[[1]],
      ds[[2]],
      p1 = 1e-4,
      p2 = 1e-4,
      p12 = prior
    ))
    values <- as.list(answer$summary)
    stopifnot(
      all(is.finite(unlist(values))),
      abs(sum(unlist(values[grep('PP.H', names(values), fixed = TRUE)])) - 1) <
        1e-10
    )
    pair_rows[[length(pair_rows) + 1L]] <- as.data.table(c(
      list(
        comparison_id = id,
        pair = pair,
        requested_p12 = prior,
        effective_p1 = answer$priors[['p1']],
        effective_p2 = answer$priors[['p2']],
        effective_p12 = answer$priors[['p12']]
      ),
      values
    ))
  }
}
fwrite(
  rbindlist(pair_rows, fill = TRUE),
  file.path(dest, 'matched_SNP_pairwise_coloc.tsv'),
  sep = '\t'
)
capture.output(sessionInfo(), file = file.path(dest, 'sessionInfo.txt'))
write_json(
  list(
    complete = TRUE,
    analysis_version = version,
    comparison_id = id,
    n_SNPs = nrow(dat[[1]]),
    n_moloc_settings = 6L,
    n_moloc_pattern_rows = 90L,
    n_hyprcoloc_settings = 9L,
    n_matched_pairwise_settings = 9L,
    moloc_version = as.character(packageVersion('moloc')),
    hyprcoloc_version = as.character(packageVersion('hyprcoloc')),
    package_environment = 'plot',
    sample_overlap_mode = 'default independence model',
    elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = 'secs'))
  ),
  marker,
  pretty = TRUE,
  auto_unbox = TRUE
)
cat('COMPARISON_COMPLETE', id, '\n')
