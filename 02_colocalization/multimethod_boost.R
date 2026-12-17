# ColocBoost multi-trait colocalization worker

common_candidates <- c('02_colocalization/multimethod_common.R', 'multimethod_common.R')
common_file <- common_candidates[file.exists(common_candidates)][1]
stopifnot(!is.na(common_file))
source(common_file)
suppressPackageStartupMessages(library(colocboost))
rid<-commandArgs(TRUE)[1]
dest<-file.path(D,'boost_package_default',rid);dir.create(dest,recursive=TRUE,showWarnings=FALSE)
done<-file.path(dest,'COMPLETED.json');if(file.exists(done))quit(status=0)
guard_candidates <- c('02_colocalization/colocboost_numeric_guard.R', 'colocboost_numeric_guard.R', file.path(P, 'scripts', 'colocboost_numeric_guard.R'))
guard_file <- guard_candidates[file.exists(guard_candidates)][1]
stopifnot(!is.na(guard_file))
source(guard_file);install_colocboost_numeric_guard(dest)
reg<-regions[region_id==rid];stopifnot(nrow(reg)==1)
rf<-fread(file.path(D,'region_features.tsv'))[region_id==rid]
mf<-fm[match(rf$feature_id,feature_id)];stopifnot(nrow(mf)>0,!anyNA(mf$feature_id),all(mf$selected))
g0<-read_gwas(rid)$data
co<-readRDS(file.path(P,'colocalization/colocboost/gwas_cohorts',paste0(reg$Trait,'.rds')))
stopifnot(co$n==unique(g0$N),!anyDuplicated(co$sample_keys))
gg<-fread(cmd=paste('gzip -dc --',shQuote(file.path(D,'boost_inputs',rid,'genotypes.tsv.gz'))))
stopifnot(all(co$sample_keys%in%names(gg)))
gg[,variant:=paste(chr,pos,pmin(a1,a2),pmax(a1,a2),sep=':')]
stopifnot(!anyDuplicated(gg$variant));gw<-g0[variant%in%gg$variant]
idx<-match(gw$variant,gg$variant);ids<-co$sample_keys
GX<-t(as.matrix(gg[idx,..ids]));storage.mode(GX)<-'double'
flip<-gg$a1[idx]!=pmax(gg$a1[idx],gg$a2[idx]);GX[,flip]<-2-GX[,flip,drop=FALSE]
af<-colMeans(GX,na.rm=TRUE)/2
keep<-is.finite(af)&pmin(af,1-af)>=.01&colMeans(is.na(GX))<=.1
GX<-GX[,keep,drop=FALSE];gw<-gw[keep]
for(j in seq_len(ncol(GX)))GX[is.na(GX[,j]),j]<-mean(GX[,j],na.rm=TRUE)
Xw<-forwardsolve(t(co$cholV),GX);aa<-forwardsolve(t(co$cholV),rep(1,co$n));Xw<-qr.resid(qr(matrix(aa,ncol=1)),Xw)
u<-aa/sqrt(sum(aa^2))-rep(1/sqrt(co$n),co$n)
if(sum(u^2)>1e-12){u<-u/sqrt(sum(u^2));Xw<-Xw-2*tcrossprod(u,as.numeric(crossprod(u,Xw)))}
keep<-colSums(Xw^2)>1e-8;Xw<-Xw[,keep,drop=FALSE];GX<-GX[,keep,drop=FALSE];gw<-gw[keep]
stopifnot(ncol(Xw)>=500,max(abs(colMeans(Xw)))<1e-7,reg$Lead%in%gw$SNP)
colnames(Xw)<-gw$variant;zG<-gw$BETA/gw$SE
zrep<-as.numeric(crossprod(GX,co$residual/co$ve))/sqrt(colSums(Xw^2))
gqa<-data.table(n=nrow(gw),z_correlation=cor(zG,zrep),median_relative_error=median(abs(zG-zrep)/pmax(abs(zG),.1)))
fwrite(gqa,file.path(dest,'GWAS_reproduction_QA.tsv'),sep='\t')
stopifnot(gqa$z_correlation>.999,gqa$median_relative_error<.01)
rm(gg,GX);gc()
XR<-list();SS<-list();dict<-integer();qa<-list();excluded<-list()
pheno_cache<-new.env(parent=emptyenv())
for(t in unique(mf$tissue)) {
 vcf<-file.path('/path/to/molecular_qtl',t,paste0(t,'.vcf.gz'))
 gs<-system2(bc,c('query','-l',shQuote(vcf)),stdout=TRUE);stopifnot(is.null(attr(gs,'status')))
 cmd<-paste(shQuote(bc),'query -r',shQuote(paste0(reg$Chr,':',reg$Window_start,'-',reg$Window_end)),'-f',shQuote('%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n'),shQuote(vcf))
 v<-fread(cmd=cmd,header=FALSE,sep='\t');stopifnot(ncol(v)==length(gs)+4)
 v<-v[!grepl(',',V4)];keys<-paste(v$V1,v$V2,pmin(v$V3,v$V4),pmax(v$V3,v$V4),sep=':');stopifnot(!anyDuplicated(keys))
 raw<-as.matrix(v[,-(1:4)]);lookup<-c('0/0'=0,'0|0'=0,'0/1'=1,'1/0'=1,'0|1'=1,'1|0'=1,'1/1'=2,'1|1'=2)
 X<-t(matrix(unname(lookup[raw]),nrow=nrow(raw),ncol=ncol(raw)));rownames(X)<-gs;colnames(X)<-keys
 flip<-v$V4!=pmax(v$V3,v$V4);X[,flip]<-2-X[,flip,drop=FALSE]
 af<-colMeans(X,na.rm=TRUE)/2;keep<-is.finite(af)&pmin(af,1-af)>=.01&colMeans(is.na(X))<=.1
 X<-X[,keep,drop=FALSE]
 for(j in seq_len(ncol(X)))X[is.na(X[,j]),j]<-mean(X[,j],na.rm=TRUE)
 X<-scale(X,center=TRUE,scale=FALSE);keep<-colSums(X^2)>1e-8;X<-X[,keep,drop=FALSE]
 XR[[t]]<-X;ld_index<-length(XR)
 for(i in which(mf$tissue==t)) {
  m<-mf[i];q<-read_feature(m$feature_id);stopifnot(q$status=='ready')
  d<-q$data[pos>=reg$Window_start&pos<=reg$Window_end&variant%in%gw$variant&variant%in%colnames(X)]
  if(nrow(d)<500) {excluded[[length(excluded)+1L]]<-data.table(feature_id=m$feature_id,reason='fewer_than_500_QTL_GWAS_LD_SNPs',n=nrow(d));next}
  label<-paste(m$tissue,m$qtl,m$phe_id,sep='|')
  pk<-paste(t,m$qtl,sep='_')
  if(!exists(pk,pheno_cache,inherits=FALSE))assign(pk,readRDS(file.path(D,'phenotypes',pk,'normalized.rds')),pheno_cache)
  py<-get(pk,pheno_cache,inherits=FALSE);stopifnot(m$feature_id%in%colnames(py$Y),setequal(py$ids,gs))
  y<-py$Y[match(gs,py$ids),m$feature_id];y<-y-mean(y)
  xx<-X[,d$variant,drop=FALSE];rho<-as.numeric(crossprod(y,xx))/sqrt(sum(y^2)*colSums(xx^2))
  zr<-rho*sqrt((m$N-2)/(1-rho^2));z<-d$BETA/d$SE
  check<-data.table(feature_id=m$feature_id,outcome=label,n=nrow(d),N=m$N,z_correlation=cor(z,zr),
   median_relative_error=median(abs(z-zr)/pmax(abs(z),.1)),max_absolute_z_error=max(abs(z-zr)),lead_in_common=reg$Lead%in%d$SNP)
  qa[[length(qa)+1L]]<-check
  fwrite(rbindlist(qa),file.path(dest,'QTL_reproduction_QA.tsv'),sep='\t')
  stopifnot(check$z_correlation>.999,check$median_relative_error<.01)
  SS[[label]]<-data.frame(z=z,n=m$N,variant=d$variant)
  dict<-c(dict,ld_index)
 }
}
if(length(excluded))fwrite(rbindlist(excluded),file.path(dest,'excluded_features.tsv'),sep='\t')
stopifnot(length(SS)>0)
SS[['GWAS']]<-data.frame(z=zG,n=co$n,variant=gw$variant);XR[['GWAS']]<-Xw;dict<-c(dict,length(XR))
sets<-lapply(SS[-length(SS)],`[[`,'variant');order_ids<-order(vapply(sets,function(s)max(as.integer(sub('^[^:]+:([^:]+):.*$','\\1',s))),numeric(1)),names(sets))
covered<-rep(FALSE,length(sets));groups<-list()
while(any(!covered)) {
 seed<-order_ids[!covered[order_ids]][1];members<-seed;common<-sets[[seed]]
 for(j in setdiff(order_ids,seed)) {
  shared<-intersect(common,sets[[j]])
  if(length(shared)>=500){members<-c(members,j);common<-shared}
 }
 groups[[length(groups)+1L]]<-sort(members);covered[members]<-TRUE
}
stopifnot(all(covered))
membership<-rbindlist(lapply(seq_along(groups),function(i)data.table(group_id=sprintf('B%03d',i),outcome=names(sets)[groups[[i]]])))
fwrite(membership,file.path(dest,'group_membership.tsv'),sep='\t')
results<-list()
for(k in seq_along(groups)) {
 group_id<-sprintf('B%03d',k);ix<-c(groups[[k]],length(SS));ss<-SS[ix]
 di<-dict[ix];used<-unique(di);xr<-XR[used];mapping<-cbind(seq_along(ix),match(di,used))
 gd<-file.path(dest,group_id);dir.create(gd,showWarnings=FALSE)
 for(mode in 'default') {
  marker<-file.path(gd,paste0(mode,'_COMPLETED.json'))
  if(file.exists(marker)){results[[length(results)+1L]]<-read_json(marker,simplifyVector=TRUE);next}
  set.seed(20260917);warnings<-character();started<-Sys.time()
  ans<-tryCatch(withCallingHandlers(colocboost(sumstat=ss,X_ref=xr,dict_sumstatLD=mapping,
   outcome_names=names(ss),focal_outcome_idx=length(ss)),
   warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
  if(inherits(ans,'error')||is.null(ans)) {
   failure<-list(complete=FALSE,region_id=rid,group_id=group_id,mode=mode,status='method_error',
    reason=if(is.null(ans))'colocboost_returned_NULL' else conditionMessage(ans),warnings=unique(warnings))
   atomic_json(failure,file.path(gd,paste0(mode,'_FAILED.json')));results[[length(results)+1L]]<-failure;next
  }
  saveRDS(ans,file.path(gd,paste0(mode,'.rds')))
  summary<-as.data.table(ans$cos_summary)
  if(nrow(summary))fwrite(summary,file.path(gd,paste0(mode,'_cos_summary.tsv')),sep='\t',sep2=c('',';',''))
  state<-list(complete=TRUE,region_id=rid,group_id=group_id,mode=mode,status='completed',n_outcomes=length(ss),
   n_common_SNPs=length(Reduce(intersect,lapply(ss,`[[`,'variant'))),n_cos=nrow(summary),
   elapsed_seconds=as.numeric(difftime(Sys.time(),started,units='secs')),warnings=unique(warnings),
   version=as.character(packageVersion('colocboost')),QTL_input='native nominal beta/SE, raw-genotype LD',
   overlap_mode='package default residual_correlation=NULL; no custom overlap correction',sensitivity_runs=0)
  atomic_json(state,marker);results[[length(results)+1L]]<-state
 }
}
state<-list(complete=all(vapply(results,function(x)isTRUE(x$complete),logical(1))),region_id=rid,
 n_selected=nrow(mf),n_evaluable=length(sets),n_groups=length(groups),fits=results)
atomic_json(state,file.path(dest,if(state$complete)'COMPLETED.json' else 'REQUIRES_REVIEW.json'))
if(!state$complete)stop('One or more ColocBoost fits failed; inspect per-group failures')
