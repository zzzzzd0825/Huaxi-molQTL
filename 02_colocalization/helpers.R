# Shared configuration pattern helper for multi-trait colocalization

pattern_label <- function(x) {
  if (x == 'zero') {
    return('NONE')
  }
  chartr('abc', 'GAE', gsub(',', '.', x, fixed = TRUE))
}

nominal_se <- function(beta, r2, N) {
  stopifnot(
    length(beta) == length(r2),
    all(is.finite(beta)),
    all(is.finite(r2)),
    all(r2 > 0 & r2 < 1),
    all(is.finite(N) & N > 2),
    all(beta != 0)
  )
  abs(beta) * sqrt((1 - r2) / (r2 * (N - 2)))
}

align_three <- function(x) {
  stopifnot(length(x) == 3L)
  for (d in x) {
    stopifnot(
      all(c('SNP', 'BETA', 'SE', 'MAF', 'N') %in% names(d)),
      !anyDuplicated(d$SNP),
      all(is.finite(d$BETA)),
      all(is.finite(d$SE) & d$SE > 0),
      all(is.finite(d$MAF) & d$MAF > 0 & d$MAF <= .5),
      all(is.finite(d$N) & d$N > 2)
    )
  }
  keys <- sort(Reduce(intersect, lapply(x, `[[`, 'SNP')))
  stopifnot(length(keys) >= 2L)
  ans <- lapply(x, function(d) d[match(keys, d$SNP), , drop = FALSE])
  stopifnot(
    identical(ans[[1]]$SNP, ans[[2]]$SNP),
    identical(ans[[2]]$SNP, ans[[3]]$SNP)
  )
  names(ans) <- c('G', 'A', 'E')
  ans
}

credible_members <- function(x, coverage = .95) {
  stopifnot(
    !is.null(names(x)),
    all(is.finite(x) & x >= 0),
    abs(sum(x) - 1) < 1e-6,
    coverage > 0,
    coverage <= 1
  )
  x <- sort(x, decreasing = TRUE)
  ix <- which(cumsum(x) >= coverage)[1]
  if (is.na(ix)) {
    ix <- length(x)
  }
  names(x)[seq_len(ix)]
}
