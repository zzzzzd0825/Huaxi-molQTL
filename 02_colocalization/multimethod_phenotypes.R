# Molecular phenotype feature index builder for multi-trait colocalization

common_candidates <- c('02_colocalization/multimethod_common.R', 'multimethod_common.R')
common_file <- common_candidates[file.exists(common_candidates)][1]
stopifnot(!is.na(common_file))
source(common_file)
a<-commandArgs(TRUE);tissue_value<-a[1];qtl_value<-a[2]
dest<-file.path(D,'phenotypes',paste(tissue_value,qtl_value,sep='_'));dir.create(dest,recursive=TRUE,showWarnings=FALSE)
done<-file.path(dest,'COMPLETED.json');if(file.exists(done))quit(status=0)
m<-fm[tissue==tissue_value&qtl==qtl_value]
bed<-file.path(C,tissue_value,qtl_value,'phenotypes.bgzip.bed.gz')
b<-fread(cmd=paste('gzip -dc --',shQuote(bed)));cv<-fread(file.path(C,tissue_value,qtl_value,'covariates.tsv'))
gs<-system2(bc,c('query','-l',shQuote(file.path('/path/to/molecular_qtl',tissue_value,paste0(tissue_value,'.vcf.gz')))),stdout=TRUE)
stopifnot(is.null(attr(gs,'status')),!anyDuplicated(gs))
ids<-names(b)[-(1:6)];ids<-ids[ids%in%names(cv)&ids%in%gs]
stopifnot(length(ids)==unique(m$N),!anyDuplicated(ids),!anyDuplicated(b[[4]]))
b<-b[as.character(b[[4]])%in%m$phe_id]
cvmat<-t(as.matrix(cv[,..ids]));storage.mode(cvmat)<-'double';stopifnot(all(is.finite(cvmat)))
qc<-qr(cbind(1,cvmat))
float32<-function(x)readBin(writeBin(as.numeric(x),raw(),size=4),'numeric',n=length(x),size=4)
Y<-t(as.matrix(b[,..ids]));storage.mode(Y)<-'double'
Y[]<-float32(Y)
for(i in seq_len(ncol(Y))) {
 bad<-!is.finite(Y[,i]);if(any(bad))Y[bad,i]<-float32(mean(Y[!bad,i]))
}
stopifnot(all(is.finite(Y)))
yr<-qr.resid(qc,Y);yr[]<-float32(yr)
for(i in seq_len(ncol(yr))) {
 ranks<-rank(yr[,i],ties.method='average');u<-float32((ranks-.5)/max(ranks))
 yr[,i]<-float32(qnorm(u))
}
rownames(yr)<-ids;colnames(yr)<-m$feature_id[match(as.character(b[[4]]),m$phe_id)]
stopifnot(!anyNA(colnames(yr)),all(is.finite(yr)))
atomic_rds(list(Y=yr,ids=ids,covariate_rank=qc$rank,source_bed=bed,
 transform='QTLtools: impute, covariate residualize, float32 rank inverse-normal'),file.path(dest,'normalized.rds'))
atomic_json(list(complete=TRUE,n=length(ids),n_features=ncol(yr),covariate_rank=qc$rank),done)
