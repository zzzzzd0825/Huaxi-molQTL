# Cross-modality coloc.abf within +/-1 Mb of GCTA-COJO lead SNPs

suppressPackageStartupMessages({library(data.table); library(coloc); library(jsonlite)})
setDTthreads(1)
args <- commandArgs(TRUE)
stopifnot(length(args) == 6L, packageVersion('coloc') == '5.2.3')
project <- args[1]
dest <- args[2]
tissue <- args[3]
modality <- args[4]
chrom <- as.integer(args[5])
pilot <- args[6] == 'pilot'
old <- file.path(project, 'colocalization')
manifest <- fread(file.path(old, 'coloc/trait_manifest.tsv'))
qtl_n <- if (tissue == 'liver') 302L else 430L
key_fields <- c('Tissue', 'Modality', 'Trait', 'Gene', 'Lead')
posterior_fields <- paste0('PP.H', 0:4, '.abf')
pairs <- fread(file.path(dest, 'pairs.tsv'), sep='	', quote='', na.strings=NULL)
stopifnot(nrow(pairs) > 0L, !anyDuplicated(pairs[, ..key_fields]),
          all(pairs$Chr == chrom), all(pairs$Tissue == tissue), all(pairs$Modality == modality))
nominal <- file.path(dest, 'full.nominal.txt.gz')
con <- gzfile(nominal, 'rt')
has_nominal <- length(readLines(con, n=1L)) > 0L
close(con)
q <- data.table(Gene=character(), SNP=character(), pos=integer(), P_value=numeric(), MAF=numeric(), qtl_alleles=character())
if (has_nominal) {
  x <- fread(cmd=paste('gzip -dc --', shQuote(nominal)), header=FALSE, sep=' ',
             select=c(1L,2L,6L,8L,9L,10L,12L), quote='')
  setnames(x, c('Gene', 'phenotype_chr', 'declared_n', 'SNP', 'variant_chr', 'pos', 'P_value'))
  stopifnot(all(x$phenotype_chr == chrom & x$variant_chr == chrom), all(x$Gene %chin% pairs$Gene),
            !anyDuplicated(x[, .(Gene, SNP)]), !anyDuplicated(x[, .(Gene, pos)]),
            all(x$SNP == paste0('chr', chrom, ':', x$pos)),
            all(is.finite(x$P_value) & x$P_value >= 0 & x$P_value <= 1))
  counts <- x[, .(actual_n=.N, expected_min=min(declared_n), expected_max=max(declared_n)), by=Gene]
  stopifnot(all(counts$actual_n == counts$expected_min & counts$actual_n == counts$expected_max))
  x[, code := as.numeric(chrom) * 1e9 + pos]
  freq <- as.data.table(readRDS(file.path(project, 'colocalization/intermodal/frequencies',
                                         paste0(tissue, '_chr', chrom, '.rds'))))
  q <- merge(x[, .(Gene, SNP, pos, P_value, code)], freq[, .(code, MAF, qtl_alleles=alleles)],
             by='code', all.x=TRUE, sort=FALSE)
  stopifnot(nrow(q) == nrow(x), all(is.finite(q$MAF) & q$MAF > 0 & q$MAF < 1), !anyNA(q$qtl_alleles))
  q[, code := NULL]
  rm(x, freq)
}
setkey(q, Gene)
nominal_features <- unique(q$Gene)
out <- vector('list', nrow(pairs))
audited <- FALSE
counter <- 0L
warnings <- list()
dir.create(file.path(dest, 'audit'), showWarnings=FALSE)
for (gw_trait in unique(pairs$Trait)) {
  gwas_dir <- file.path(old, 'full_nominal/gwas', gw_trait)
  completion <- fromJSON(file.path(gwas_dir, 'COMPLETED.json'))
  gwas <- as.data.table(readRDS(file.path(gwas_dir, paste0('chr', chrom, '.rds'))))
  gwas_n <- manifest[trait == gw_trait, n_samples]
  stopifnot(length(gwas_n) == 1L, completion$complete, gwas_n == completion$N,
            nrow(gwas) == completion$chromosome_counts[chrom], !anyDuplicated(gwas$pos),
            all(is.finite(gwas$pvalue) & gwas$pvalue > 0 & gwas$pvalue <= 1),
            all(is.finite(gwas$Freq) & gwas$Freq > 0 & gwas$Freq < 1))
  setkey(gwas, pos)
  eligible <- pairs[Trait == gw_trait]
  for (lead_snp in unique(eligible$Lead)) {
    locus <- eligible[Lead == lead_snp]
    start <- unique(locus$Window_start)
    end <- unique(locus$Window_end)
    stopifnot(length(start) == 1L, length(end) == 1L)
    region <- gwas[pos >= start & pos <= end]
    qtl_window <- q[.(locus$Gene), nomatch=0L][pos >= start & pos <= end]
    joint <- merge(qtl_window, region, by='pos', sort=FALSE)
    stopifnot(all(joint$qtl_alleles == joint$alleles), !anyDuplicated(joint[, .(Gene, SNP)]))
    setkey(joint, Gene)
    for (index in seq_len(nrow(locus))) {
      pair <- locus[index]
      input <- joint[.(pair$Gene), nomatch=0L]
      shared <- nrow(input)
      result <- pair[, ..key_fields]
      result[, nsnps := shared]
      counter <- counter + 1L
      if (shared < 500L) {
        reason <- if (!pair$Gene %chin% nominal_features) 'no_QTL_nominal_pairs' else if (shared == 0L) 'no_shared_SNPs' else 'fewer_than_500_shared_SNPs'
        result[, status := reason]
        out[[counter]] <- result
        next
      }
      abf <- withCallingHandlers(coloc.abf(
        dataset1=list(pvalues=pmax(input$P_value, .Machine$double.xmin), MAF=input$MAF,
                      N=qtl_n, type='quant', snp=input$SNP),
        dataset2=list(pvalues=input$pvalue, MAF=input$Freq, N=gwas_n, type='quant', snp=input$SNP),
        p1=1e-4, p2=1e-4, p12=1e-5), warning=function(warning) {
          message <- conditionMessage(warning)
          warnings[[message]] <<- if (is.null(warnings[[message]])) 1L else warnings[[message]] + 1L
          invokeRestart('muffleWarning')
        })
      stats <- abf$summary
      posterior <- as.data.table(abf$results)[, .(SNP=snp, SNP.PP.H4)]
      stopifnot(stats[['nsnps']] == shared, setequal(posterior$SNP, input$SNP),
                all(is.finite(stats)), all(stats[-1] >= 0 & stats[-1] <= 1),
                abs(sum(stats[-1]) - 1) < 1e-10, abs(sum(posterior$SNP.PP.H4) - 1) < 1e-10)
      setorder(posterior, -SNP.PP.H4, SNP)
      result[, (posterior_fields) := as.list(stats[posterior_fields])]
      represented <- strsplit(pair$Joint_leads, ';', fixed=TRUE)[[1]]
      result[, ':='(SNP_min=min(input$pos), SNP_max=max(input$pos), QTL_N=qtl_n, GWAS_N=gwas_n,
                    lead_in_common_SNPs=lead_snp %chin% input$SNP, n_GWAS_P_ge1e5=sum(input$pvalue >= 1e-5),
                    Best_shared_SNP=posterior$SNP[1], Best_SNP_PP_H4=posterior$SNP.PP.H4[1],
                    Joint_leads_in_common_SNPs=paste(represented[represented %chin% input$SNP], collapse=';'),
                    status='tested', audit_file='')]
      if (pilot || !audited || stats[['PP.H4.abf']] >= .8) {
        entry <- sprintf('audit/%05d.tsv.gz', counter)
        data <- merge(input[, .(SNP, P_value, MAF, pvalue, Freq)], posterior, by='SNP', sort=FALSE)
        fwrite(data, file.path(dest, entry), sep='	')
        result[, audit_file := entry]
        audited <- TRUE
      }
      out[[counter]] <- result
    }
  }
  rm(gwas, eligible)
}
results <- rbindlist(out, fill=TRUE)
stopifnot(counter == nrow(pairs), nrow(results) == nrow(pairs), !anyDuplicated(results[, ..key_fields]))
fwrite(results, file.path(dest, 'worker.tsv'), sep='	', na='')
write_json(list(coloc_version=as.character(packageVersion('coloc')), nominal_pairs=nrow(q),
                nominal_features=length(nominal_features), n_tested=sum(results$status == 'tested'),
                n_candidates=nrow(pairs), warning_counts=warnings),
           file.path(dest, 'WORKER.json'), pretty=TRUE, auto_unbox=TRUE)
