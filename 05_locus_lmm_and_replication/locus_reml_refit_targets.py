"""Locus-level sequential GRM-REML conditional mixed models for GHITM, GID4, and MPRIP."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='2',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',NUMEXPR_NUM_THREADS='2')
from pathlib import Path
import json,gc
import numpy as np,pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import norm
from tensorqtl import genotypeio
P=Path('/path/to/huaxi-molqtl')
J=P/'joint_mapping'
targets=[('C0017','GHITM','liver','exonQTL','ENSBTAE00000263332_ENSBTAG00000032829','ENSBTAG00000032829'),('C0044','GID4','muscle','isoQTL','ENSBTAT00000011595','ENSBTAG00000008802'),('C0045','MPRIP','muscle','sQTL','ENSBTAG00000010534__19_34984743_34985821_clu_16244_-','ENSBTAG00000010534'),('C0046','MPRIP','muscle','sQTL','ENSBTAG00000010534__19_34986034_34989647_clu_16244_-','ENSBTAG00000010534')]
def basis(x):
 u,s,v=np.linalg.svd(x,full_matrices=False)
 return u[:,s>s.max()*1e-9]
def fit(y,g,nui,K):
 B=basis(nui);gres=g-B@(B.T@g)
 if np.var(gres)<1e-8:return {'status':'collinear'}
 ev,U=np.linalg.eigh(K);ev=np.maximum(ev,0)
 X=np.column_stack([g,B]);xr=U.T@X;yr=U.T@y;n,p=X.shape
 def f(h,details=False):
  v=1-h+h*ev;w=1/v;A=xr.T@(w[:,None]*xr);b=np.linalg.solve(A,xr.T@(w*yr));r=yr-xr@b;s2=float(r@(w*r))/(n-p);sg,ld=np.linalg.slogdet(A)
  if sg<=0:return np.inf
  obj=(n-p)*np.log(s2)+np.log(v).sum()+ld
  return (b,s2*np.linalg.inv(A),obj) if details else obj
 opt=minimize_scalar(f,bounds=(0,.9999),method='bounded',options={'xatol':1e-5});h=min([0.,float(opt.x),.9999],key=f);b,V,obj=f(h,True);se=float(np.sqrt(V[0,0]));be=float(b[0])
 return dict(status='estimated',beta=be,se=se,p=float(2*norm.sf(abs(be/se))),h2_residual=h,n=n,nuisance_rank=B.shape[1],optimizer_success=bool(opt.success),ci_low=be-1.95996398454*se,ci_high=be+1.95996398454*se)
out={'models':[],'qc':[],'ld':[],'phenotype_correlations':[],'method':'Existing REML GRM method; exact joint-mapping normalized phenotypes; two CPU threads; no remote writes; selected same-cohort nominal sensitivity.'}
for tissue in ['liver','muscle']:
 ts=[z for z in targets if z[2]==tissue]
 ph=pd.read_pickle(J/tissue/'phenotypes.pkl');cov=pd.read_pickle(J/tissue/'covariates.pkl').loc[ph.columns];C=np.column_stack([np.ones(len(cov)),cov.values]).astype(float)
 assert ph.columns.is_unique and cov.index.equals(ph.columns) and np.isfinite(C).all()
 joint=pd.read_csv(P/f'locus_lmm/signals/{tissue}_joint_signals.tsv',sep='\t');eq=pd.read_csv(P/f'locus_lmm/signals/{tissue}_separate_signals.tsv',sep='\t');eq=eq[eq.qtl=='eQTL']
 genes={z[5] for z in ts};ids=set(joint.loc[joint.gene_id.isin(genes),'variant_id'])|set(eq.loc[eq.gene_id.isin(genes),'variant_id']);leads={}
 for cid,symbol,t,q,phe,gene in ts:
  nd=P/'colocalization/nominal/nominal'/f'{t}__{q}';mf=pd.read_csv(nd/'feature_files.tsv',sep='\t');r=mf[mf.phe_id==phe];assert len(r)==1
  nominal=pd.read_csv(nd/r.iloc[0]['file'],sep='\t');b=nominal.loc[nominal.p.idxmin()];v=f"chr{str(b['chr']).removeprefix('chr')}:{int(b.pos)}";leads[cid]=v;ids.add(v)
 if tissue=='muscle':ids.update(['chr19:35015390','chr19:34996026','chr19:34086140'])
 else:ids.update(['chr28:39215315','chr28:39121866'])
 pre=Path(f'/path/to/molecular_qtl/{tissue}/{tissue}');gids=pd.read_csv(str(pre)+'.grm.id',sep=r'\s+',header=None,dtype=str);n=len(gids);tri=np.tril_indices(n);kv=np.fromfile(str(pre)+'.grm.bin','<f4');assert len(kv)==len(tri[0]);K=np.zeros((n,n));K[tri]=kv;K[(tri[1],tri[0])]=kv
 col=[c for c in gids.columns if set(ph.columns)<=set(gids[c])][-1];assert gids[col].is_unique;ix=pd.Index(gids[col]).get_indexer(ph.columns);assert (ix>=0).all();K=K[np.ix_(ix,ix)];K/=np.diag(K).mean()
 reader=genotypeio.PlinkReader(str(pre),select_samples=ph.columns.tolist());x,v=reader.get_genotypes(sorted(ids),sample_ids=ph.columns.tolist());assert set(v.index)==ids
 x=x.astype(float);missing=x<0;x[missing]=np.nan;assert np.isfinite(np.nanmean(x,axis=1)).all();raw=x.copy();x=np.where(np.isnan(x),np.nanmean(x,axis=1)[:,None],x);gd=dict(zip(v.index,x));rd=dict(zip(v.index,raw));del reader;gc.collect()
 for i,va in enumerate(v.index):
  for vb in v.index[i+1:]:out['ld'].append(dict(tissue=tissue,variant1=va,variant2=vb,r2=float(np.corrcoef(gd[va],gd[vb])[0,1]**2)))
 for cid,symbol,t,q,phe,gene in ts:
  y=ph.loc[q+'|'+phe].values.astype(float);e=ph.loc['eQTL|'+gene].values.astype(float);assert np.isfinite(y).all() and np.isfinite(e).all()
  B=basis(C);yr=y-B@(B.T@y);er=e-B@(B.T@e)
  out['phenotype_correlations'].append(dict(comparison_id=cid,raw_r=float(np.corrcoef(y,e)[0,1]),covariate_adjusted_r=float(np.corrcoef(yr,er)[0,1])))
  tested={leads[cid]}
  if symbol=='MPRIP':tested.update(['chr19:35015390','chr19:34996026','chr19:34086140'])
  for var in sorted(tested):
   g=gd[var];rg=rd[var];valid=rg[np.isfinite(rg)];others=sorted((set(joint.loc[joint.gene_id==gene,'variant_id'])|set(eq.loc[eq.gene_id==gene,'variant_id']))-{var});nui=np.column_stack([C]+[gd[k] for k in others])
   out['qc'].append(dict(comparison_id=cid,tissue=t,gene=symbol,variant=var,nominal_lead=leads[cid],n=len(y),missing_genotypes=int(np.isnan(rg).sum()),genotype_counts={str(int(z)):int((valid==z).sum()) for z in [0,1,2]},minor_allele_frequency=float(min(valid.mean()/2,1-valid.mean()/2)),other_conditioning_variants=others,grm_min_eigenvalue=float(np.linalg.eigvalsh(K).min())))
   modes={'baseline_GRM':C,'expression_GRM':np.column_stack([C,e]),'genetic_conditioning_GRM':nui,'expression_genetic_conditioning_GRM':np.column_stack([nui,e])}
   if symbol=='GHITM':modes['expression_two_susie_eQTL_GRM']=np.column_stack([C,e]+[gd[k] for k in ['chr28:39215315','chr28:39121866'] if k!=var])
   if symbol=='MPRIP':modes['own_and_GID4_expression_GRM']=np.column_stack([C,e,ph.loc['eQTL|ENSBTAG00000008802'].values])
   for mode,nu in modes.items():out['models'].append(dict(comparison_id=cid,gene=symbol,tissue=t,phenotype=phe,variant=var,is_nominal_lead=var==leads[cid],model=mode,**fit(y,g,nu,K)))
   X=np.column_stack([C,g]);res=y-X@np.linalg.lstsq(X,y,rcond=None)[0];keep=np.abs(res)<=3*res.std(ddof=np.linalg.matrix_rank(X))
   for mode,nu in [('trim3sd_baseline_GRM',C),('trim3sd_expression_GRM',np.column_stack([C,e]))]:out['models'].append(dict(comparison_id=cid,gene=symbol,tissue=t,phenotype=phe,variant=var,is_nominal_lead=var==leads[cid],model=mode,removed=int((~keep).sum()),**fit(y[keep],g[keep],nu[keep],K[np.ix_(keep,keep)])))
 del ph,x,gd,K;gc.collect()
print('RESULT_JSON '+json.dumps(out,allow_nan=False),flush=True)
