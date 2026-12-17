# Nominal cis-molQTL matrix builder for multi-trait colocalization

common_candidates <- c('02_colocalization/multimethod_common.R', 'multimethod_common.R')
common_file <- common_candidates[file.exists(common_candidates)][1]
stopifnot(!is.na(common_file))
source(common_file)
a<-commandArgs(TRUE);tissue_value<-a[1];qtl_value<-a[2];ch<-as.integer(a[3])
dest<-file.path(D,'qtl_prepare',tissue_value,qtl_value,paste0('chr',ch));dir.create(dest,recursive=TRUE,showWarnings=FALSE)
done<-file.path(dest,'COMPLETED.json');if(file.exists(done))quit(status=0)
m<-fm[tissue==tissue_value&qtl==qtl_value&chr==ch];stopifnot(nrow(m)>0L)
n<-unique(m$N);stopifnot(length(n)==1)
sel<-fread(file.path(O,'thresholds',tissue_value,qtl_value,'selected.tsv'))[chr==ch]
native<-file.path(F,'nominal',tissue_value,qtl_value,paste0('chr',ch),'full.nominal.txt.gz')
read_nominal<-function(path) {
 x<-fread(cmd=paste('gzip -dc --',shQuote(path)),header=FALSE,sep=' ',select=c(1,8,9,10,12,13,14))
 setnames(x,c('phe_id','SNP','chr','pos','p','r2','beta'));x
}
x<-if(file.exists(native))read_nominal(native) else data.table()
if(nrow(sel)) {
 stopifnot(nrow(x)==sum(sel$nvar),setequal(unique(x$phe_id),sel$phe_id))
 counts<-x[,.N,by=phe_id];stopifnot(all(counts$N==sel[match(counts$phe_id,phe_id),nvar]))
}
extra<-m[!phe_id%in%sel$phe_id]
if(nrow(extra)) {
 stopifnot(qtl_value=='eQTL',all(!extra$selected))
 bed<-file.path(C,tissue_value,qtl_value,'phenotypes.bgzip.bed.gz')
 b<-fread(cmd=paste('gzip -dc --',shQuote(bed)),select=1:4)
 available<-as.character(b[[4]]);missing<-extra[!phe_id%in%available]
 if(nrow(missing))for(id in missing$feature_id)atomic_rds(list(feature_id=id,status='expression_not_measured'),file.path(D,'qtl',paste0(id,'.rds')))
 extra<-extra[phe_id%in%available]
 if(nrow(extra)) {
  ids<-file.path(dest,'extra_expression_ids.txt');writeLines(extra$phe_id,ids)
  output<-file.path(dest,'extra_expression.nominal.txt.gz')
  cmd<-c('cis','--vcf',file.path('/path/to/molecular_qtl',tissue_value,paste0(tissue_value,'.vcf.gz')),
         '--bed',bed,'--cov',file.path(C,tissue_value,qtl_value,'covariates.tsv'),'--normal',
         '--window','1000000','--seed','20260916','--region',as.character(ch),'--include-phenotypes',ids,'--nominal','1','--out',output)
  rc<-system2(file.path(P,'tools/qtltools/bin/QTLtools'),shQuote(cmd),stdout=file.path(dest,'extra_mapping.log'),stderr=file.path(dest,'extra_mapping.stderr'))
  stopifnot(rc==0,file.exists(output));xx<-read_nominal(output)
  stopifnot(setequal(unique(xx$phe_id),extra$phe_id));x<-rbind(x,xx)
 }
}
x<-x[phe_id%in%m$phe_id];stopifnot(!anyDuplicated(x[,.(phe_id,SNP)]),all(x$chr==ch))
vcf<-file.path('/path/to/molecular_qtl',tissue_value,paste0(tissue_value,'.vcf.gz'))
cmd<-paste(shQuote(bc),'query -r',shQuote(as.character(ch)),'-f',shQuote('%CHROM\t%POS\t%REF\t%ALT\n'),shQuote(vcf))
v<-fread(cmd=cmd,header=FALSE,col.names=c('chr','pos','ref','alt'));stopifnot(!anyDuplicated(v$pos),!any(grepl(',',v$alt)))
v[,`:=`(code=as.numeric(chr)*1e9+pos,variant=paste(chr,pos,pmin(ref,alt),pmax(ref,alt),sep=':'),sign=ifelse(alt==pmax(ref,alt),1,-1))]
fq<-as.data.table(readRDS(file.path(P,'colocalization/intermodal/frequencies',paste0(tissue_value,'_chr',ch,'.rds'))))
v<-merge(v,fq,by='code');stopifnot(all(v$alleles==paste(pmin(v$ref,v$alt),pmax(v$ref,v$alt),sep='/')))
x<-merge(x,v[,.(pos,variant,sign,MAF)],by='pos',all.x=TRUE,sort=FALSE)
stopifnot(!anyNA(x$variant),!anyNA(x$MAF));setkey(x,phe_id)
audit<-list()
for(i in seq_len(nrow(m))) {
 z<-m[i];d<-x[.(z$phe_id),nomatch=0]
 if(!nrow(d)) {
  stopifnot(!z$selected,file.exists(file.path(D,'qtl',paste0(z$feature_id,'.rds'))));next
 }
 valid<-is.finite(d$p)&d$p>=0&d$p<=1&is.finite(d$r2)&d$r2>0&d$r2<1&is.finite(d$beta)&d$beta!=0&d$MAF>0&d$MAF<=.5
 invalid<-sum(!valid);d<-d[valid]
 stopifnot(nrow(d)>0)
 pr<-pf((n-2)*d$r2/(1-d$r2),1,n-2,lower.tail=FALSE)
 delta<-abs(log(pmax(d$p,.Machine$double.xmin))-log(pmax(pr,.Machine$double.xmin)))
 stopifnot(median(delta)<1e-4,max(delta)<.005)
 d[,`:=`(SE=abs(beta)*sqrt((1-r2)/(r2*(n-2))),BETA=beta*sign,N=n)]
 d<-d[,.(SNP,variant,pos,PVAL=p,BETA,SE,MAF,N)]
 stopifnot(all(is.finite(d$SE)&d$SE>0),!anyDuplicated(d$variant));setorder(d,pos)
 out<-list(feature_id=z$feature_id,identity=as.list(z),status='ready',data=d,n_invalid=invalid,
           p_reconstruction_max_log_error=max(delta),source='verified QTLtools nominal=1, normal, 1 Mb cis')
 atomic_rds(out,file.path(D,'qtl',paste0(z$feature_id,'.rds')))
 audit[[length(audit)+1L]]<-data.table(feature_id=z$feature_id,n=nrow(d),n_invalid=invalid,max_p_error=max(delta))
}
fwrite(rbindlist(audit),file.path(dest,'feature_audit.tsv'),sep='\t')
atomic_json(list(complete=TRUE,tissue=tissue_value,qtl=qtl_value,chr=ch,n_features=nrow(m),n_ready=length(audit)),done)
