# Separate-modality coloc.abf within +/-1 Mb of GCTA-COJO lead variants

suppressPackageStartupMessages({library(data.table);library(coloc);library(jsonlite)})
setDTthreads(1)
P <- '/path/to/huaxi-molqtl'
O <- file.path(P,'colocalization');F <- file.path(O,'full_nominal')
D <- file.path(O,'gwas_lead_1Mb_p1e5')
a <- commandArgs(TRUE);tissue<-a[1];modality<-a[2];ch<-as.integer(a[3])
dest <- file.path(D,'coloc',tissue,modality,paste0('chr',ch))
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
done <- file.path(dest,'COMPLETED.json')
if(file.exists(done))quit(status=0)
leads <- fread(file.path(D,'independent_leads.tsv'))[Chr==ch]
stopifnot(fromJSON(file.path(D,'LEADS_VERIFIED.json'))$cojo_wind_kb==1000)
selected <- fread(file.path(O,'thresholds',tissue,modality,'selected.tsv'))[chr==ch]
res <- list();excluded<-list();n_posterior_records<-0;n_matching_full<-0;max_full_error<-0
warnings <- list()
if(nrow(leads)&&nrow(selected)) {
 native <- file.path(F,'nominal',tissue,modality,paste0('chr',ch),'full.nominal.txt.gz')
 stopifnot(file.exists(file.path(dirname(native),'COMPLETED.json')))
 x <- fread(cmd=paste('gzip -dc',shQuote(native)),header=FALSE,sep=' ',select=c(1,8,9,10,12))
 setnames(x,c('Gene','SNP','chr','pos','P_value'))
 stopifnot(nrow(x)==sum(selected$nvar),all(x$chr==ch),setequal(x$Gene,selected$phe_id),
           !anyDuplicated(x[,.(Gene,SNP)]))
 x[,code:=as.numeric(chr)*1e9+pos]
 fq <- as.data.table(readRDS(file.path(P,'colocalization/intermodal/frequencies',paste0(tissue,'_chr',ch,'.rds'))))
 q <- merge(x,fq[,.(code,MAF,qtl_alleles=alleles)],by='code',all.x=TRUE,sort=FALSE)
 stopifnot(nrow(q)==nrow(x),!anyNA(q$MAF),!anyNA(q$qtl_alleles))
 rm(x,fq);gc()
 qn <- if(tissue=='liver')302L else 430L
 manifest <- fread(file.path(O,'coloc/trait_manifest.tsv'))
 old <- fread(file.path(F,'all43_14contexts_full_nominal_coloc.tsv.gz'))[Tissue==tissue&Modality==modality&Chr==ch]
 ppnames <- paste0('PP.H',0:4,'.abf')
 for(tr in unique(leads$Trait)) {
   gwas <- as.data.table(readRDS(file.path(F,'gwas',tr,paste0('chr',ch,'.rds'))))
   gwas[,code:=as.numeric(ch)*1e9+pos]
   gl <- leads[Trait==tr];gn<-manifest[trait==tr,n_samples]
   stopifnot(length(gn)==1L)
   chunks<-list()
   for(k in seq_len(nrow(gl))) {
     lead<-gl[k];start<-lead$Window_start;end<-lead$Window_end
     z<-merge(q[pos>=start&pos<=end],gwas[pos>=start&pos<=end,.(code,Freq,pvalue,alleles)],by='code',sort=FALSE)
     if(!nrow(z))next
     stopifnot(all(z$qtl_alleles==z$alleles),all(z$pos>=start&z$pos<=end))
     ns<-z[,.N,by=Gene]
     small<-ns[N<500]
     if(nrow(small))excluded[[length(excluded)+1L]]<-small[,.(Tissue=tissue,Modality=modality,Trait=tr,
                        Lead=lead$Lead,Gene,Chr=ch,nsnps=N,reason='fewer_than_500_shared_SNPs')]
     setkey(z,Gene)
     for(gene in ns[N>=500,Gene]) {
       input<-z[.(gene)]
       stopifnot(!anyDuplicated(input$SNP),nrow(input)==ns[Gene==gene,N])
       result<-withCallingHandlers(coloc.abf(
         dataset1=list(pvalues=pmax(input$P_value,.Machine$double.xmin),type='quant',N=qn,MAF=input$MAF,snp=input$SNP),
         dataset2=list(pvalues=input$pvalue,type='quant',N=gn,MAF=input$Freq,snp=input$SNP),
         p1=1e-4,p2=1e-4,p12=1e-5),warning=function(w){
           msg<-conditionMessage(w);warnings[[msg]]<<-if(is.null(warnings[[msg]]))1L else warnings[[msg]]+1L
           invokeRestart('muffleWarning')
         })
       pp<-result$summary
       stopifnot(all(is.finite(pp)),abs(sum(pp[-1])-1)<1e-10,all(pp[-1]>=0&pp[-1]<=1))
       snps<-as.data.table(result$results)[,.(SNP=snp,SNP.PP.H4)]
       stopifnot(setequal(input$SNP,snps$SNP),abs(sum(snps$SNP.PP.H4)-1)<1e-10)
       r<-as.data.table(c(list(Tissue=tissue,Modality=modality,Trait=tr,Gene=gene,Lead=lead$Lead,Chr=ch,
                        Lead_pos=lead$Lead_pos,Window_start=start,Window_end=end,
                        Lead_GWAS_P=lead$GWAS_P,Lead_COJO_P=lead$COJO_P),as.list(pp)))
       r[,`:=`(SNP_min=min(input$pos),SNP_max=max(input$pos),QTL_N=qn,GWAS_N=gn,
               lead_in_common_SNPs=lead$Lead%in%input$SNP,
               n_GWAS_P_ge1e5=sum(input$pvalue>=1e-5),
               n_QTL_above_threshold=sum(input$P_value>selected[match(gene,phe_id),nominal_threshold]))]
       prev<-old[Trait==tr&Gene==gene]
       if(nrow(prev)&&nrow(input)==prev$nsnps) {
         err<-max(abs(unlist(r[,..ppnames])-unlist(prev[,..ppnames])))
         stopifnot(err<1e-10);n_matching_full<-n_matching_full+1L;max_full_error<-max(max_full_error,err)
       }
       res[[length(res)+1L]]<-r
       post<-merge(input[,.(Gene,SNP,pos,P_value,MAF,pvalue,Freq)],snps,by='SNP',sort=FALSE)
       post[,Lead:=lead$Lead]
       chunks[[length(chunks)+1L]]<-post
       n_posterior_records<-n_posterior_records+nrow(post)
     }
   }
   if(length(chunks))fwrite(rbindlist(chunks),file.path(dest,paste0(tr,'.snps.tsv.gz')),sep='\t')
   rm(gwas,chunks);gc()
 }
}
if(length(res))fwrite(rbindlist(res),file.path(dest,'coloc.tsv'),sep='\t')
if(length(excluded))fwrite(rbindlist(excluded),file.path(dest,'excluded.tsv'),sep='\t')
write_json(list(complete=TRUE,tissue=tissue,modality=modality,chr=ch,n_tests=length(res),
 n_excluded=if(length(excluded))nrow(rbindlist(excluded)) else 0,
 n_posterior_records=n_posterior_records,n_identical_full_inputs=n_matching_full,max_full_input_error=max_full_error,
 warnings=warnings,coloc_version=as.character(packageVersion('coloc')),
 method='QTLtools selected phenotypes; complete nominal intersect complete GWAS in each independent lead +/-1 Mb; p/MAF/N ABF',
 COJO_LD_window_kb=1000,min_shared_SNPs=500,priors=list(p1=1e-4,p2=1e-4,p12=1e-5)),done,auto_unbox=TRUE,pretty=TRUE)
