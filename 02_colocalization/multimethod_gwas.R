# GWAS summary loader for multi-trait colocalization

common_candidates <- c('02_colocalization/multimethod_common.R', 'multimethod_common.R')
common_file <- common_candidates[file.exists(common_candidates)][1]
stopifnot(!is.na(common_file))
source(common_file)
tr<-commandArgs(TRUE)[1];dest<-file.path(D,'gwas_prepare',tr);dir.create(dest,recursive=TRUE,showWarnings=FALSE)
done<-file.path(dest,'COMPLETED.json');if(file.exists(done))quit(status=0)
m<-manifest[trait==tr];stopifnot(nrow(m)==1L)
x<-fread(m$source);stopifnot(nrow(x)==m$n_tested,!anyDuplicated(x$SNP))
x[,`:=`(variant=paste(Chr,bp,pmin(A1,A2),pmax(A1,A2),sep=':'),BETA=ifelse(A1==pmax(A1,A2),b,-b),SE=se,MAF=pmin(Freq,1-Freq),N=m$n_samples)]
stopifnot(all(is.finite(x$BETA)),all(is.finite(x$SE)&x$SE>0),all(x$p>0&x$p<=1),all(x$MAF>0))
rr<-regions[Trait==tr]
for(i in seq_len(nrow(rr))) {
 r<-rr[i];d<-x[Chr==r$Chr&bp>=r$Window_start&bp<=r$Window_end,.(SNP,variant,pos=bp,PVAL=p,BETA,SE,MAF,N)]
 stopifnot(r$Lead%in%d$SNP,abs(d[SNP==r$Lead,PVAL]/r$GWAS_P-1)<1e-12,!anyDuplicated(d$variant))
 atomic_rds(list(region_id=r$region_id,identity=as.list(r),data=d),file.path(D,'gwas',paste0(r$region_id,'.rds')))
}
atomic_json(list(complete=TRUE,trait=tr,n_regions=nrow(rr),N=m$n_samples,full_region=TRUE),done)
