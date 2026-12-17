#!/usr/bin/env Rscript
# Unified BTA6 LAP3-NCAPG-LCORL SuSiE fine-mapping and colocalization

suppressPackageStartupMessages({
  library(data.table)
  library(susieR)
  library(coloc)
  library(hyprcoloc)
})
setDTthreads(1)

molqtl_data_root <- Sys.getenv("MOLQTL_DATA_ROOT", unset = NA_character_)
if (is.na(molqtl_data_root) || !nzchar(molqtl_data_root)) stop("Missing required environment variable: MOLQTL_DATA_ROOT")

BASE <- file.path(molqtl_data_root, "huaxi_molqtl/lap3_nmd")
WORK <- file.path(BASE, "work/unified_inputs")
TAB  <- file.path(BASE, "tables")
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

cat("Loading harmonized SNP panel, LD matrices, GWAS & phenotype tables...\n")
snps <- fread(file.path(WORK, "snps_unified.tsv"))
P <- nrow(snps)
snp_ids <- snps$snp_id
idx_500 <- which(snps$in_500kb == 1L)
idx_L0414 <- which(snps$pos <= 37059193L)
idx_L0733 <- which(snps$pos <= 36907398L)
cat(sprintf("SNPs: Full_1Mb=%d | Sens_500kb=%d | Trunc_L0414=%d | Trunc_L0733=%d\n",
            P, length(idx_500), length(idx_L0414), length(idx_L0733)))

load_R <- function(fname) {
  con <- file(file.path(WORK, fname), "rb")
  on.exit(close(con))
  vec <- readBin(con, what = "numeric", n = P * P, size = 8)
  M <- matrix(vec, nrow = P, ncol = P)
  M <- 0.5 * (M + t(M))
  diag(M) <- 1.0
  rownames(M) <- colnames(M) <- snp_ids
  M
}

R_1577 <- load_R("R_1577_f64.bin")
manifest <- fread(file.path(WORK, "trait_manifest.tsv"))
gwas_dt  <- fread(file.path(WORK, "gwas_14traits_unified.tsv"))

load_tissue_data <- function(tissue) {
  Xdt <- fread(file.path(WORK, sprintf("X_%s_dosage.tsv.gz", tissue)))
  X <- as.matrix(Xdt[, -1, with = FALSE])
  rownames(X) <- Xdt$sample_id
  colnames(X) <- snp_ids
  Ydt <- fread(file.path(WORK, sprintf("Y_%s_phenotypes.tsv", tissue)))
  stopifnot(identical(Xdt$sample_id, Ydt$sample_id))
  mods <- c("eQTL", "isoQTL", "sQTL", "exonQTL", "stQTL", "apaQTL")
  covs <- list()
  for (m in mods) {
    cdt <- fread(file.path(WORK, sprintf("cov_%s_%s.tsv", tissue, m)))
    stopifnot(identical(Xdt$sample_id, cdt$sample_id))
    covs[[m]] <- as.matrix(cdt[, -1, with = FALSE])
  }
  list(X = X, Ydt = Ydt, covs = covs)
}

mus_dat <- load_tissue_data("muscle")
liv_dat <- load_tissue_data("liver")

fit_ind_trait <- function(X, y_raw, C, win_idx, trait_id, tissue, window_label) {
  keep <- is.finite(y_raw)
  yk <- as.numeric(y_raw[keep])
  Ck <- C[keep, , drop = FALSE]
  design <- cbind(1.0, Ck)
  Q <- qr.Q(qr(design))
  y_res <- as.numeric(yk - Q %*% crossprod(Q, yk))
  y_res <- as.numeric(y_res / sd(y_res))

  X_sub <- X[keep, win_idx, drop = FALSE]
  X_res <- X_sub - Q %*% crossprod(Q, X_sub)
  sids <- snp_ids[win_idx]
  colnames(X_res) <- sids

  ssx <- colSums(X_res^2)
  xy  <- as.numeric(crossprod(X_res, y_res))
  beta <- ifelse(ssx > 1e-10, xy / ssx, 0.0)
  rss_tot <- sum(y_res^2)
  rss_j <- pmax(rss_tot - beta * xy, 1e-12)
  df <- sum(keep) - ncol(design) - 1L
  varbeta <- ifelse(ssx > 1e-10, rss_j / (df * ssx), 1.0)
  se <- sqrt(varbeta)
  z  <- ifelse(se > 0, beta / se, 0.0)
  pval <- 2.0 * pt(abs(z), df = df, lower.tail = FALSE)

  fit <- tryCatch(
    susieR::susie(
      X_res, y_res,
      L = 10L, coverage = 0.95, min_abs_corr = 0.5,
      estimate_residual_variance = TRUE, standardize = TRUE, max_iter = 250
    ),
    error = function(e) NULL
  )
  conv <- if (!is.null(fit)) isTRUE(fit$converged) else FALSE
  bf_pure <- NULL
  sig_rows <- list()
  n_cs_pure <- 0L
  max_pip <- 0.0
  top_pip_snp <- sids[which.min(pval)]

  if (!is.null(fit)) {
    max_pip <- max(fit$pip)
    top_pip_snp <- sids[which.max(fit$pip)]
    cs_idx <- fit$sets$cs_index
    if (!is.null(cs_idx) && length(cs_idx) > 0L) {
      k_pure <- which(fit$sets$coverage >= 0.95 & fit$sets$purity$min.abs.corr >= 0.5)
      if (length(k_pure) > 0L) {
        n_cs_pure <- length(k_pure)
        ix <- cs_idx[k_pure]
        bf_mat <- fit$lbf_variable[ix, , drop = FALSE]
        colnames(bf_mat) <- sids
        bf_pure <- bf_mat
        for (ii in seq_along(k_pure)) {
          kk <- k_pure[ii]
          lidx <- ix[ii]
          mem <- fit$sets$cs[[kk]]
          pips <- fit$pip[mem]
          ord <- order(-pips)
          lead_mem <- mem[ord[1]]
          sig_rows[[ii]] <- data.table(
            window = window_label, domain = "molQTL", tissue = tissue, trait_id = trait_id,
            n = sum(keep), n_snps = length(sids), converged = conv, s_hat = NA_real_,
            cs_rank = ii, lbf_index = lidx, cs_size = length(mem),
            cs_coverage = fit$sets$coverage[kk],
            min_abs_corr = fit$sets$purity$min.abs.corr[kk],
            cs_lead_snp = sids[lead_mem], cs_lead_pos = snps$pos[win_idx[lead_mem]],
            cs_lead_pip = pips[ord[1]],
            marginal_lead_snp = sids[which.min(pval)],
            marginal_lead_p = min(pval),
            max_pip = max_pip
          )
        }
      }
    }
  }
  if (length(sig_rows) == 0L) {
    sig_rows[[1]] <- data.table(
      window = window_label, domain = "molQTL", tissue = tissue, trait_id = trait_id,
      n = sum(keep), n_snps = length(sids), converged = conv, s_hat = NA_real_,
      cs_rank = 0L, lbf_index = NA_integer_, cs_size = 0L,
      cs_coverage = NA_real_, min_abs_corr = NA_real_,
      cs_lead_snp = top_pip_snp, cs_lead_pos = snps$pos[win_idx[match(top_pip_snp, sids)]],
      cs_lead_pip = max_pip,
      marginal_lead_snp = sids[which.min(pval)],
      marginal_lead_p = min(pval),
      max_pip = max_pip
    )
  }

  pip_dt <- NULL
  if (window_label == "Full_1Mb") {
    pip_vec <- if (!is.null(fit)) as.numeric(fit$pip) else rep(0.0, length(sids))
    in_cs_vec <- rep(FALSE, length(sids))
    cs_lbl_vec <- rep("", length(sids))
    if (!is.null(fit) && !is.null(fit$sets$cs_index) && length(fit$sets$cs_index) > 0L) {
      k_p <- which(fit$sets$coverage >= 0.95 & fit$sets$purity$min.abs.corr >= 0.5)
      for (ii in seq_along(k_p)) {
        mem <- fit$sets$cs[[k_p[ii]]]
        in_cs_vec[mem] <- TRUE
        cs_lbl_vec[mem] <- ifelse(cs_lbl_vec[mem] == "", paste0("CS", ii), paste0(cs_lbl_vec[mem], ";CS", ii))
      }
    }
    pip_dt <- data.table(
      trait_id = trait_id, tissue = tissue, snp_id = sids, pos = snps$pos[win_idx],
      pip = pip_vec, in_pure_cs = in_cs_vec, cs_id = cs_lbl_vec, marginal_p = pval, z = z
    )
  }

  sumstat <- list(
    snp = sids, position = snps$pos[win_idx],
    beta = beta, varbeta = varbeta, MAF = pmax(pmin(snps$af_muscle[win_idx], 1 - snps$af_muscle[win_idx]), 1e-4),
    type = "quant", N = sum(keep), sdY = 1.0, z = z, p = pval
  )
  if (tissue == "liver") sumstat$MAF <- pmax(pmin(snps$af_liver[win_idx], 1 - snps$af_liver[win_idx]), 1e-4)

  list(bf = bf_pure, sumstat = sumstat, sig_dt = rbindlist(sig_rows), pip_dt = pip_dt, y_res = y_res, keep = keep, conv = conv, n_cs = n_cs_pure)
}

fit_gwas_trait <- function(g_sub, R_win, win_idx, window_label) {
  trait <- g_sub$trait[1]
  n_gwas <- g_sub$n_samples[1]
  sids <- g_sub$snp_id
  z <- g_sub$z_alt
  beta <- g_sub$beta_alt
  varbeta <- g_sub$se^2
  maf <- pmax(pmin(g_sub$freq_alt, 1 - g_sub$freq_alt), 1e-4)

  s_hat <- tryCatch(susieR::estimate_s_rss(z = z, R = R_win, n = n_gwas), error = function(e) NA_real_)
  reg_note <- "raw_R1577"
  fit <- tryCatch(
    suppressWarnings(susieR::susie_rss(
      z = z, R = R_win, n = n_gwas, L = 10L, coverage = 0.95, min_abs_corr = 0.5,
      estimate_residual_variance = FALSE, max_iter = 250
    )),
    error = function(e) NULL
  )
  if (is.null(fit) || !isTRUE(fit$converged)) {
    reg_note <- "reg_0.999_R1577"
    R_reg <- 0.999 * R_win + 0.001 * diag(nrow(R_win))
    fit <- tryCatch(
      suppressWarnings(susieR::susie_rss(
        z = z, R = R_reg, n = n_gwas, L = 10L, coverage = 0.95, min_abs_corr = 0.5,
        estimate_residual_variance = FALSE, max_iter = 250
      )),
      error = function(e) NULL
    )
  }

  conv <- if (!is.null(fit)) isTRUE(fit$converged) else FALSE
  bf_pure <- NULL
  sig_rows <- list()
  max_pip <- if (!is.null(fit)) max(fit$pip) else 0.0
  top_pip_snp <- if (!is.null(fit)) sids[which.max(fit$pip)] else sids[which.min(g_sub$p)]

  if (!is.null(fit)) {
    cs_idx <- fit$sets$cs_index
    if (!is.null(cs_idx) && length(cs_idx) > 0L) {
      k_pure <- which(fit$sets$coverage >= 0.95 & fit$sets$purity$min.abs.corr >= 0.5)
      if (length(k_pure) > 0L) {
        ix <- cs_idx[k_pure]
        bf_mat <- fit$lbf_variable[ix, , drop = FALSE]
        colnames(bf_mat) <- sids
        bf_pure <- bf_mat
        for (ii in seq_along(k_pure)) {
          kk <- k_pure[ii]
          lidx <- ix[ii]
          mem <- fit$sets$cs[[kk]]
          pips <- fit$pip[mem]
          ord <- order(-pips)
          lead_mem <- mem[ord[1]]
          sig_rows[[ii]] <- data.table(
            window = window_label, domain = "GWAS", tissue = g_sub$category[1], trait_id = trait,
            n = n_gwas, n_snps = length(sids), converged = conv, s_hat = s_hat,
            cs_rank = ii, lbf_index = lidx, cs_size = length(mem),
            cs_coverage = fit$sets$coverage[kk],
            min_abs_corr = fit$sets$purity$min.abs.corr[kk],
            cs_lead_snp = sids[lead_mem], cs_lead_pos = g_sub$pos[lead_mem],
            cs_lead_pip = pips[ord[1]],
            marginal_lead_snp = sids[which.min(g_sub$p)],
            marginal_lead_p = min(g_sub$p),
            max_pip = max_pip
          )
        }
      }
    }
  }
  if (length(sig_rows) == 0L) {
    sig_rows[[1]] <- data.table(
      window = window_label, domain = "GWAS", tissue = g_sub$category[1], trait_id = trait,
      n = n_gwas, n_snps = length(sids), converged = conv, s_hat = s_hat,
      cs_rank = 0L, lbf_index = NA_integer_, cs_size = 0L,
      cs_coverage = NA_real_, min_abs_corr = NA_real_,
      cs_lead_snp = top_pip_snp, cs_lead_pos = g_sub$pos[match(top_pip_snp, sids)],
      cs_lead_pip = max_pip,
      marginal_lead_snp = sids[which.min(g_sub$p)],
      marginal_lead_p = min(g_sub$p),
      max_pip = max_pip
    )
  }

  sumstat <- list(
    snp = sids, position = g_sub$pos,
    beta = beta, varbeta = varbeta, MAF = maf,
    type = "quant", N = n_gwas, z = z, p = g_sub$p
  )
  cat(sprintf("  [GWAS %-18s %9s] s_hat=%.4f reg=%s conv=%s n_CS=%d top=%s (P=%.2e)\n",
              trait, window_label, ifelse(is.na(s_hat), -1, s_hat), reg_note, conv,
              ifelse(is.null(bf_pure), 0L, nrow(bf_pure)), sids[which.min(g_sub$p)], min(g_sub$p)))
  list(bf = bf_pure, sumstat = sumstat, sig_dt = rbindlist(sig_rows), s_hat = s_hat, conv = conv)
}

run_pair_coloc <- function(obj1, obj2, id1, id2, block, window_label, sub_snps = NULL) {
  d1 <- obj1$sumstat
  d2 <- obj2$sumstat
  if (!is.null(sub_snps)) {
    k1 <- which(d1$snp %in% sub_snps)
    k2 <- which(d2$snp %in% sub_snps)
    filter_ds <- function(d, k) {
      out <- list(snp = d$snp[k], position = d$position[k], beta = d$beta[k], varbeta = d$varbeta[k], MAF = d$MAF[k], type = d$type, N = d$N)
      if (!is.null(d$sdY)) out$sdY <- d$sdY
      out
    }
    d1 <- filter_ds(d1, k1)
    d2 <- filter_ds(d2, k2)
  } else {
    d1_clean <- list(snp = d1$snp, position = d1$position, beta = d1$beta, varbeta = d1$varbeta, MAF = d1$MAF, type = d1$type, N = d1$N)
    if (!is.null(d1$sdY)) d1_clean$sdY <- d1$sdY
    d2_clean <- list(snp = d2$snp, position = d2$position, beta = d2$beta, varbeta = d2$varbeta, MAF = d2$MAF, type = d2$type, N = d2$N)
    if (!is.null(d2$sdY)) d2_clean$sdY <- d2$sdY
    d1 <- d1_clean; d2 <- d2_clean
  }

  abf_1e5 <- tryCatch(suppressWarnings(coloc::coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)), error = function(e) NULL)
  abf_5e6 <- tryCatch(suppressWarnings(coloc::coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 5e-6)), error = function(e) NULL)
  abf_1e6 <- tryCatch(suppressWarnings(coloc::coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-6)), error = function(e) NULL)
  ns <- if (!is.null(abf_1e5)) as.integer(abf_1e5$summary[["nsnps"]]) else length(intersect(d1$snp, d2$snp))
  abf_h3 <- if (!is.null(abf_1e5)) as.numeric(abf_1e5$summary[["PP.H3.abf"]]) else NA_real_
  abf_h4 <- if (!is.null(abf_1e5)) as.numeric(abf_1e5$summary[["PP.H4.abf"]]) else NA_real_
  abf_h4_5e6 <- if (!is.null(abf_5e6)) as.numeric(abf_5e6$summary[["PP.H4.abf"]]) else NA_real_
  abf_h4_1e6 <- if (!is.null(abf_1e6)) as.numeric(abf_1e6$summary[["PP.H4.abf"]]) else NA_real_
  abf_top_snp <- if (!is.null(abf_1e5)) abf_1e5$results$snp[which.max(abf_1e5$results$SNP.PP.H4)] else NA_character_
  abf_top_pp <- if (!is.null(abf_1e5)) max(abf_1e5$results$SNP.PP.H4) else NA_real_

  susie_rows <- list()
  if (is.null(sub_snps) && !is.null(obj1$bf) && !is.null(obj2$bf)) {
    f1 <- tryCatch(suppressWarnings(coloc::coloc.bf_bf(obj1$bf, obj2$bf, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5, overlap.min = 0.5, trim_by_posterior = FALSE)), error = function(e) NULL)
    f5 <- tryCatch(suppressWarnings(coloc::coloc.bf_bf(obj1$bf, obj2$bf, p1 = 1e-4, p2 = 1e-4, p12 = 5e-6, overlap.min = 0.5, trim_by_posterior = FALSE)), error = function(e) NULL)
    f6 <- tryCatch(suppressWarnings(coloc::coloc.bf_bf(obj1$bf, obj2$bf, p1 = 1e-4, p2 = 1e-4, p12 = 1e-6, overlap.min = 0.5, trim_by_posterior = FALSE)), error = function(e) NULL)
    if (!is.null(f1) && !is.null(f1$summary) && nrow(f1$summary) > 0L) {
      s1 <- as.data.table(f1$summary)
      s5 <- if (!is.null(f5) && !is.null(f5$summary)) as.data.table(f5$summary)[, .(idx1, idx2, susie_H4_5e6 = PP.H4.abf)] else data.table()
      s6 <- if (!is.null(f6) && !is.null(f6$summary)) as.data.table(f6$summary)[, .(idx1, idx2, susie_H4_1e6 = PP.H4.abf)] else data.table()
      if (nrow(s5) > 0) s1 <- merge(s1, s5, by = c("idx1", "idx2"), all.x = TRUE) else s1[, susie_H4_5e6 := NA_real_]
      if (nrow(s6) > 0) s1 <- merge(s1, s6, by = c("idx1", "idx2"), all.x = TRUE) else s1[, susie_H4_1e6 := NA_real_]
      for (r_i in seq_len(nrow(s1))) {
        susie_rows[[r_i]] <- data.table(
          block = block, window = window_label, trait1 = id1, trait2 = id2,
          nsnps = as.integer(s1$nsnps[r_i]),
          susie_idx1 = as.integer(s1$idx1[r_i]), susie_idx2 = as.integer(s1$idx2[r_i]),
          hit1 = as.character(s1$hit1[r_i]), hit2 = as.character(s1$hit2[r_i]),
          susie_H3_1e5 = as.numeric(s1$PP.H3.abf[r_i]),
          susie_H4_1e5 = as.numeric(s1$PP.H4.abf[r_i]),
          susie_H4_5e6 = as.numeric(s1$susie_H4_5e6[r_i]),
          susie_H4_1e6 = as.numeric(s1$susie_H4_1e6[r_i]),
          abf_H3_1e5 = abf_h3, abf_H4_1e5 = abf_h4,
          abf_H4_5e6 = abf_h4_5e6, abf_H4_1e6 = abf_h4_1e6,
          abf_top_snp = abf_top_snp, abf_top_pp = abf_top_pp
        )
      }
    }
  }
  if (length(susie_rows) == 0L) {
    susie_rows[[1]] <- data.table(
      block = block, window = window_label, trait1 = id1, trait2 = id2,
      nsnps = ns, susie_idx1 = NA_integer_, susie_idx2 = NA_integer_,
      hit1 = NA_character_, hit2 = NA_character_,
      susie_H3_1e5 = NA_real_, susie_H4_1e5 = NA_real_,
      susie_H4_5e6 = NA_real_, susie_H4_1e6 = NA_real_,
      abf_H3_1e5 = abf_h3, abf_H4_1e5 = abf_h4,
      abf_H4_5e6 = abf_h4_5e6, abf_H4_1e6 = abf_h4_1e6,
      abf_top_snp = abf_top_snp, abf_top_pp = abf_top_pp
    )
  }
  rbindlist(susie_rows)
}

run_window_suite <- function(win_idx, window_label) {
  cat(sprintf("\n=== Fitting SuSiE & coloc suite for %s (P=%d SNPs) ===\n", window_label, length(win_idx)))
  sids_win <- snp_ids[win_idx]
  mol_fits <- list()
  sig_all <- list()

  for (r_i in seq_len(nrow(manifest))) {
    mr <- manifest[r_i]
    tid <- mr$trait_id
    tiss <- mr$tissue
    cmod <- mr$cov_mod
    td <- if (tiss == "muscle") mus_dat else liv_dat
    y_raw <- td$Ydt[[tid]]
    C <- td$covs[[cmod]]
    res <- fit_ind_trait(td$X, y_raw, C, win_idx, tid, tiss, window_label)
    mol_fits[[tid]] <- res
    sig_all[[length(sig_all) + 1L]] <- res$sig_dt
  }

  gwas_fits <- list()
  R_win <- R_1577[win_idx, win_idx, drop = FALSE]
  for (tr in unique(gwas_dt$trait)) {
    gsub <- gwas_dt[trait == tr & snp_id %in% sids_win]
    gsub <- gsub[match(sids_win, gsub$snp_id)]
    stopifnot(identical(gsub$snp_id, sids_win))
    gf <- fit_gwas_trait(gsub, R_win, win_idx, window_label)
    gwas_fits[[tr]] <- gf
    sig_all[[length(sig_all) + 1L]] <- gf$sig_dt
  }

  all_mols <- names(mol_fits)
  lap3_mus_core <- all_mols[grepl("^muscle_LAP3_", all_mols)]
  lap3_liv_core <- all_mols[grepl("^liver_LAP3_", all_mols)]
  lap3_focus <- c(
    "muscle_LAP3_Orig_eQTL", "muscle_LAP3_Constit10_eQTL", "muscle_LAP3_isoQTL",
    "muscle_LAP3_37151070_37163239", "muscle_LAP3_sQTL_37151070_37163239", "muscle_LAP3_BAM_317skip_PSI",
    "muscle_LAP3_Orig_stQTL", "muscle_LAP3_Constit10_All12_stQTL_allN", "muscle_LAP3_Constit10_All12_stQTL_ge10",
    "muscle_LAP3_Constit10_Constit8_stQTL", "muscle_LAP3_All12_Intron_iQTL", "muscle_LAP3_UnsplConstit8_iQTL",
    "muscle_LAP3_apaQTL",
    "liver_LAP3_Orig_eQTL", "liver_LAP3_Constit10_eQTL", "liver_LAP3_isoQTL", "liver_LAP3_BAM_317skip_PSI",
    "liver_LAP3_Orig_stQTL", "liver_LAP3_Constit10_All12_stQTL_allN", "liver_LAP3_All12_Intron_iQTL", "liver_LAP3_UnsplConstit8_iQTL"
  )
  lap3_focus <- intersect(lap3_focus, all_mols)
  neigh_mols <- all_mols[!grepl("_LAP3_", all_mols)]

  coloc_rows <- list()
  for (tiss_list in list(lap3_mus_core, lap3_liv_core)) {
    if (length(tiss_list) >= 2L) {
      for (i in seq_len(length(tiss_list) - 1L)) {
        for (j in (i + 1L):length(tiss_list)) {
          t1 <- tiss_list[i]; t2 <- tiss_list[j]
          if (grepl("exonQTL", t1) && grepl("exonQTL", t2)) next
          coloc_rows[[length(coloc_rows) + 1L]] <- run_pair_coloc(mol_fits[[t1]], mol_fits[[t2]], t1, t2, "BlockA_LAP3_internal", window_label)
        }
      }
    }
  }
  for (tm in intersect(lap3_focus, lap3_mus_core)) {
    tl <- sub("^muscle_", "liver_", tm)
    if (tl %in% names(mol_fits)) {
      coloc_rows[[length(coloc_rows) + 1L]] <- run_pair_coloc(mol_fits[[tm]], mol_fits[[tl]], tm, tl, "BlockA_LAP3_MuscleVsLiver", window_label)
    }
  }

  for (tlap in lap3_focus) {
    tiss_pref <- if (grepl("^muscle_", tlap)) "^muscle_" else "^liver_"
    for (tnei in neigh_mols[grepl(tiss_pref, neigh_mols)]) {
      coloc_rows[[length(coloc_rows) + 1L]] <- run_pair_coloc(mol_fits[[tlap]], mol_fits[[tnei]], tlap, tnei, "BlockB_LAP3_vs_Neighbors", window_label)
    }
  }

  for (gname in names(gwas_fits)) {
    for (tm in all_mols) {
      blk <- if (grepl("_LAP3_", tm)) "BlockC_GWAS_vs_LAP3" else "BlockC_GWAS_vs_Neighbors"
      coloc_rows[[length(coloc_rows) + 1L]] <- run_pair_coloc(gwas_fits[[gname]], mol_fits[[tm]], gname, tm, blk, window_label)
    }
  }

  if (window_label == "Full_1Mb") {
    trunc_traits <- c(
      "muscle_LAP3_Orig_eQTL", "muscle_LAP3_Constit10_eQTL", "muscle_LAP3_BAM_317skip_PSI",
      "muscle_LAP3_Constit10_All12_stQTL_allN", "muscle_MED28_Orig_eQTL", "muscle_FAM184B_Orig_stQTL",
      "muscle_NCAPG_Orig_eQTL", "muscle_ABCG2_Orig_eQTL", "muscle_PPM1K_Orig_eQTL"
    )
    trunc_traits <- intersect(trunc_traits, all_mols)
    trunc_gwas <- intersect(c("knuckle", "hind_shin", "hind_leg_length", "heartweight", "boneweight", "spleenweight"), names(gwas_fits))
    for (wlbl in c("Trunc_L0414_le37059193", "Trunc_L0733_le36907398")) {
      sub_ids <- if (wlbl == "Trunc_L0414_le37059193") snp_ids[idx_L0414] else snp_ids[idx_L0733]
      for (gname in trunc_gwas) {
        for (tm in trunc_traits) {
          coloc_rows[[length(coloc_rows) + 1L]] <- run_pair_coloc(gwas_fits[[gname]], mol_fits[[tm]], gname, tm, wlbl, wlbl, sub_snps = sub_ids)
        }
      }
    }
  }

  if (window_label == "Full_1Mb") {
    pip_list <- lapply(mol_fits, function(x) x$pip_dt)
    fwrite(rbindlist(pip_list), file.path(WORK, "unified_mol_susie_pips.tsv.gz"), sep = "\t", compress = "gzip")
    cat("Saved Full_1Mb per-SNP unified SuSiE PIPs.\n")
  }

  list(sig_dt = rbindlist(sig_all), coloc_dt = rbindlist(coloc_rows), mol_fits = mol_fits, gwas_fits = gwas_fits)
}

res_1Mb  <- run_window_suite(seq_len(P), "Full_1Mb")
res_500k <- run_window_suite(idx_500, "Sens_500kb")

sig_combined   <- rbindlist(list(res_1Mb$sig_dt, res_500k$sig_dt))
coloc_combined <- rbindlist(list(res_1Mb$coloc_dt, res_500k$coloc_dt))

fwrite(sig_combined,   file.path(TAB, "ws3_unified_susie_signals.tsv"), sep = "\t")
fwrite(coloc_combined, file.path(TAB, "ws3_unified_coloc_results.tsv"), sep = "\t")
cat(sprintf("Saved %d SuSiE signal rows & %d coloc comparison rows.\n", nrow(sig_combined), nrow(coloc_combined)))

run_hypr <- function(set_name, trait_specs) {
  tnames <- names(trait_specs)
  B_list <- list(); S_list <- list()
  for (nm in tnames) {
    sp <- trait_specs[[nm]]
    obj <- if (sp[1] == "mol") res_1Mb$mol_fits[[sp[2]]] else res_1Mb$gwas_fits[[sp[2]]]
    if (is.null(obj)) stop("Missing HyPrColoc trait: ", sp[2])
    B_list[[nm]] <- obj$sumstat$beta
    S_list[[nm]] <- sqrt(obj$sumstat$varbeta)
  }
  betas <- do.call(cbind, B_list)
  ses   <- do.call(cbind, S_list)
  rownames(betas) <- rownames(ses) <- snp_ids
  colnames(betas) <- colnames(ses) <- tnames
  res <- hyprcoloc::hyprcoloc(betas, ses, trait.names = tnames, snp.id = snp_ids, bb.alg = TRUE, snpscores = TRUE)
  dt <- as.data.table(res$results)
  dt[, cluster_set := set_name]
  dt
}

s1_traits <- list(
  LAP3_Orig_eQTL      = c("mol", "muscle_LAP3_Orig_eQTL"),
  LAP3_Constit10_eQTL = c("mol", "muscle_LAP3_Constit10_eQTL"),
  LAP3_isoQTL         = c("mol", "muscle_LAP3_isoQTL"),
  LAP3_BAM_317skip    = c("mol", "muscle_LAP3_BAM_317skip_PSI"),
  LAP3_Constit10_st   = c("mol", "muscle_LAP3_Constit10_All12_stQTL_allN"),
  LAP3_All12_iQTL     = c("mol", "muscle_LAP3_All12_Intron_iQTL"),
  GWAS_knuckle        = c("gwas", "knuckle"),
  GWAS_hind_shin      = c("gwas", "hind_shin"),
  GWAS_hind_leg_len   = c("gwas", "hind_leg_length"),
  GWAS_heartweight    = c("gwas", "heartweight"),
  GWAS_boneweight     = c("gwas", "boneweight"),
  GWAS_carcass_len    = c("gwas", "carcass_length"),
  GWAS_spleenweight   = c("gwas", "spleenweight")
)
s2_traits <- list(
  Liv_LAP3_Orig_eQTL  = c("mol", "liver_LAP3_Orig_eQTL"),
  Liv_LAP3_Constit10e = c("mol", "liver_LAP3_Constit10_eQTL"),
  Liv_LAP3_BAM317     = c("mol", "liver_LAP3_BAM_317skip_PSI"),
  Liv_LAP3_Constit10st= c("mol", "liver_LAP3_Constit10_All12_stQTL_allN"),
  Liv_LAP3_All12_iQTL = c("mol", "liver_LAP3_All12_Intron_iQTL"),
  GWAS_liverweight    = c("gwas", "liverweight"),
  GWAS_spleenweight   = c("gwas", "spleenweight"),
  GWAS_knuckle        = c("gwas", "knuckle"),
  GWAS_hind_leg_len   = c("gwas", "hind_leg_length")
)
s3_traits <- list(
  LAP3_Constit10_eQTL = c("mol", "muscle_LAP3_Constit10_eQTL"),
  LAP3_BAM_317skip    = c("mol", "muscle_LAP3_BAM_317skip_PSI"),
  LAP3_Constit10_st   = c("mol", "muscle_LAP3_Constit10_All12_stQTL_allN"),
  MED28_eQTL          = c("mol", "muscle_MED28_Orig_eQTL"),
  FAM184B_stQTL       = c("mol", "muscle_FAM184B_Orig_stQTL"),
  NCAPG_eQTL          = c("mol", "muscle_NCAPG_Orig_eQTL"),
  LCORL_eQTL          = c("mol", "muscle_LCORL_Orig_eQTL"),
  DCAF16_eQTL         = c("mol", "muscle_DCAF16_Orig_eQTL"),
  GWAS_knuckle        = c("gwas", "knuckle"),
  GWAS_hind_leg_len   = c("gwas", "hind_leg_length"),
  GWAS_heartweight    = c("gwas", "heartweight"),
  GWAS_boneweight     = c("gwas", "boneweight"),
  GWAS_spleenweight   = c("gwas", "spleenweight")
)

h1 <- run_hypr("Set1_Muscle_LAP3_Layers_plus_GWAS", s1_traits)
h2 <- run_hypr("Set2_Liver_LAP3_Layers_plus_GWAS", s2_traits)
h3 <- run_hypr("Set3_Muscle_LAP3_vs_Neighbors_plus_GWAS", s3_traits)
hypr_dt <- rbindlist(list(h1, h2, h3), fill = TRUE)
fwrite(hypr_dt, file.path(TAB, "ws3_hyprcoloc_clusters.tsv"), sep = "\t")
print(hypr_dt)
cat("WS3_COLOC_R_COMPLETE\n")
