# Numerical guard for ColocBoost covariance and log-sum-exp weights

install_colocboost_numeric_guard<-function(audit_dir){
 ns<-asNamespace('colocboost');original<-get('get_integrated_weight',ns)
 src<-paste(deparse(original),collapse='\n')
 stopifnot(grepl('RE_inv <- solve',src,fixed=TRUE),grepl('return(av/sum(av))',src,fixed=TRUE))
 fixed<-original
 txt<-src
 txt<-sub('RE_inv <- solve(residual_correlation[idx, idx, drop = FALSE])',
 "Rsub <- residual_correlation[idx, idx, drop = FALSE]\n        ev <- eigen(Rsub, symmetric=TRUE)\n        stopifnot(min(ev$values)>-1e-8)\n        keep <- ev$values > max(ev$values)*1e-10\n        RE_inv <- if(all(keep)) solve(Rsub) else ev$vectors[,keep,drop=FALSE] %*% diag(1/ev$values[keep],sum(keep)) %*% t(ev$vectors[,keep,drop=FALSE])",txt,fixed=TRUE)
 txt<-sub('alpha <- as.numeric(RE_inv %*% v)',
 "alpha <- as.numeric(RE_inv %*% v)\n        if(max(abs(Rsub %*% alpha-v))>1e-6)stop('QC_UNDEFINED_SINGULAR_GLS_WEIGHTS')\n        if(!all(keep))cat('Singular covariance: consistent minimum-norm GLS solution used\\n',file=file.path(audit_dir,'numerical_repairs.log'),append=TRUE)",txt,fixed=TRUE)
 a<-regexpr('    av <- apply(weights',txt,fixed=TRUE)[1];stopifnot(a>0)
 txt<-paste0(substr(txt,1,a-1),"    stopifnot(all(is.finite(weights)),all(weights>=0),all(is.finite(alpha)))\n    lw<-log(weights)\n    if(any(alpha==0))lw[,alpha==0]<-0\n    lp<-as.numeric(lw %*% (weight_fudge_factor*alpha))\n    if(any(is.nan(lp)) || any(lp==Inf) || !any(is.finite(lp))){\n      saveRDS(list(alpha=alpha,weights=weights,residual_correlation=residual_correlation),file.path(audit_dir,'undefined_weights.rds'))\n      stop('QC_UNDEFINED_INTEGRATED_WEIGHTS: zero weights and negative GLS coefficients, or disjoint support')\n    }\n    av<-exp(lp-max(lp));ans<-av/sum(av)\n    stopifnot(all(is.finite(ans)),all(ans>=0),abs(sum(ans)-1)<1e-10)\n    return(ans)\n}")
 fixed<-eval(parse(text=txt),envir=environment());environment(fixed)<-environment()
 parent.env(environment(fixed))<-ns
 unlockBinding('get_integrated_weight',ns);assign('get_integrated_weight',fixed,ns);lockBinding('get_integrated_weight',ns)
 invisible(original)
}
