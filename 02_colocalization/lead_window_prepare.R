# Prepare GWAS summary statistics for +/-1 Mb GCTA-COJO lead windows

suppressPackageStartupMessages({library(data.table);library(jsonlite)})
setDTthreads(1)
O <- '/path/to/huaxi-molqtl/colocalization'
D <- file.path(O,'gwas_lead_1Mb_p1e5')
tr <- commandArgs(TRUE)[1]
m <- fread(file.path(O,'coloc/trait_manifest.tsv'))[trait==tr]
stopifnot(nrow(m)==1L)
dest <- file.path(D,'gwas',tr)
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
done <- file.path(dest,'COMPLETED.json')
if(file.exists(done))quit(status=0)
x <- fread(m$source)
stopifnot(nrow(x)==m$n_tested,all(x$Chr%in%1:29),!anyDuplicated(x$SNP),
 all(x$SNP==paste0('chr',x$Chr,':',x$bp)),all(is.finite(x$b)),
 all(is.finite(x$se)&x$se>0),all(is.finite(x$p)&x$p>0&x$p<=1),
 all(x$Freq>0&x$Freq<1),all(x$A1!=x$A2))
old <- fread(file.path(O,'coloc/gwas',paste0(tr,'.tsv')))
stopifnot(setequal(x[p<1e-5,SNP],old$SNP))
counts <- list()
for(ch in 1:29) {
 y <- x[Chr==ch]
 n_hit <- sum(y$p<1e-5)
 counts[[ch]] <- data.table(chr=ch,n=nrow(y),n_hit=n_hit)
 if(!n_hit)next
 fwrite(y[,.(SNP,A1,A2,freq=Freq,b,se,p,N=m$n_samples)],
        file.path(dest,paste0('chr',ch,'.ma')),sep='\t')
}
fwrite(rbindlist(counts),file.path(dest,'chromosomes.tsv'),sep='\t')
write_json(list(complete=TRUE,trait=tr,N=m$n_samples,n=nrow(x),
 source=m$source,source_bytes=file.info(m$source)$size,
 source_mtime=as.numeric(file.info(m$source)$mtime),
 n_hits=sum(x$p<1e-5),n_chr_with_hits=sum(vapply(counts,function(z)z$n_hit>0,logical(1)))),
 done,pretty=TRUE,auto_unbox=TRUE)
