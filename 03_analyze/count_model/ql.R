a<-commandArgs(TRUE);stopifnot(length(a)>=3L);sources<-a[1];pr<-a[2];out<-a[3]
if(length(a)>3).libPaths(c(a[-(1:3)],.libPaths()))
dir.create(out,recursive=TRUE,showWarnings=FALSE);diags<-list()
ver<-c(edgeR="4.4.2",limma="3.62.2",locfit="1.5.9.12",statmod="1.5.1")
stopifnot(as.character(getRversion())=="4.4.2",all(vapply(names(ver),function(n)as.character(packageVersion(n)),character(1))==ver))
suppressPackageStartupMessages(library(edgeR))
read<-function(d,f)read.csv(file.path(d,f),check.names=FALSE)
lane<-read(pr,"analyzed_lanes.csv");den<-read(pr,"denominators.csv")
raw<-read.delim(file.path(sources,"GSE112087_counts-matrix-EnsembIDs-GRCh37.p10.txt.gz"),check.names=FALSE)
g<-raw[[1]];stopifnot(!anyDuplicated(g),!anyDuplicated(lane$lane),all(table(lane$donor_id)==2),!("SLE_21"%in%lane$donor_id))
Y<-t(rowsum(t(as.matrix(raw[lane$lane])),lane$donor_id,reorder=FALSE));rownames(Y)<-g
Y<-Y[,den$sample_id,drop=FALSE];stopifnot(all(colSums(Y)==den$raw_library),all(Y>=0),all(Y==round(Y)));rm(raw)
tot<-native_tot<-list()
for(set in c("all59","shared_flowcell47")){
  here<-file.path(pr,set);s<-read(here,"samples.csv"); f<-lapply(c("fractions_a.csv","fractions_b.csv"),function(n)read(here,n))
  obs<-read(here,"expression.csv.gz");ids<-obs[[1]]
  eff<-den$TMM_effective_library[match(s$sample_id,den$sample_id)]
  y<-Y[ids,s$sample_id,drop=FALSE];stopifnot(!anyNA(y),all(rowSums(y)>0),!anyDuplicated(ids),length(ids)==14522)
  stopifnot(identical(obs[[1]],ids),identical(names(obs)[-1],s$sample_id))
  stopifnot(max(abs(log2(1+1e6*sweep(y,2,eff,"/"))-as.matrix(obs[-1])))<1e-8)
  base<-edgeR::DGEList(counts=y,lib.size=eff,norm.factors=rep(1,length(eff)))
  fits<-lapply(seq_along(f),function(arm){frac<-f[[arm]]
    stopifnot(identical(frac$sample_id,s$sample_id),max(abs(rowSums(frac[-1])-1))<1e-8)
    F<-as.matrix(frac[,2:(ncol(frac)-1)])
    D<-cbind(intercept=1,exposure=s$exposure,as.matrix(s[startsWith(names(s),"cov_")]),F)
    stopifnot(qr(D)$rank==ncol(D));yd<-estimateDisp(base,D,robust=FALSE)
    fit<-glmQLFit(yd,D,robust=FALSE);test<-glmQLFTest(fit,coef=2)
    i<-match('ENSG00000137267',ids);alpha<-as.numeric(fit$dispersion/fit$average.ql.dispersion);stopifnot(length(alpha)==1L,!is.na(i))
    # Separate GLM implementation on an orthonormal basis, at edgeR's fitted dispersion.
    fixed_nb<-function(X,j=i){
       Q<-qr.Q(qr(X));yy<-as.numeric(y[j,]);off<-log(eff)+log(alpha)
       soft<-function(t)pmax(t,0)+log1p(exp(-abs(t)))
       loss<-function(b){v<-drop(Q%*%b)+off;sum(yy*soft(-v)+soft(v)/alpha)}
       b<-drop(crossprod(Q,log((yy+0.5)/eff)))
       for(it in 1:100){v<-drop(Q%*%b)+off;p<-plogis(v);h<-(yy+1/alpha)*p*plogis(-v)
          grad<-drop(crossprod(Q,p/alpha-yy*plogis(-v)));if(max(abs(grad))<2e-7)break
          step<-drop(solve(crossprod(Q,Q*h),grad));t<-1;old<-loss(b)
          while(loss(b-t*step)>old+4e-13*(1+abs(old)) && t>2^-30)t<-t/2
          b<-b-t*step
       }
       if(max(abs(grad))>=2e-5)stop(sprintf('Independent NB gradient %g in %s arm %s',max(abs(grad)),set,arm));-loss(b)
    }
    lr<-2*(fixed_nb(D)-fixed_nb(D[,-2,drop=FALSE])); pr<-pf(max(0,lr)/fit$s2.post[i],1,test$df.total[i],lower.tail=FALSE)
    gn<-glmFit(y,design=D[,-2,drop=FALSE],offset=fit$offset,weights=fit$weights,dispersion=alpha,prior.count=0)
    ll<-function(mu)rowSums(matrix(dnbinom(as.vector(y),size=1/alpha,mu=as.vector(mu),log=TRUE),nrow(y)))
    l1<-ll(fit$fitted.values);l0<-ll(gn$fitted.values);observed<-2*(l1-l0);reported<-test$table$F*fit$s2.post
    # Retain the edgeR QL moderation and df. Do not pass an inconsistent stored deviance to BH.
    polish<-!is.finite(observed)|abs(observed-reported)>1e-4|observed < -1e-6|fit$failed|gn$failed|fit$iter>=250|gn$iter>=250
    for(j in which(polish))observed[j]<-2*(fixed_nb(D,j)-fixed_nb(D[,-2,drop=FALSE],j))
    stopifnot(all(is.finite(observed)),min(observed)>-1e-5);fstat<-pmax(0,observed)/fit$s2.post
    checked<-pf(fstat,1,test$df.total,lower.tail=FALSE)
    {
       info<-data.frame(gene=ids,ll_full=l1,ll_null=l0,dev_full=fit$deviance,dev_null=gn$deviance,native_LR=test$table$F*fit$s2.post,scale=fit$s2.post,df=test$df.total,p=test$table$PValue,
                         phi=alpha,full_iter=fit$iter,null_iter=gn$iter,full_failed=fit$failed,null_failed=gn$failed)
       con<-gzfile(file.path(out,paste0('nb_',set,'_',arm,'.csv.gz')),'wt');write.csv(info,con,row.names=FALSE);close(con)
    }
    diags[[length(diags)+1L]]<<-data.frame(cohort=set,arm=arm,phi=alpha,kappa=kappa(D,exact=TRUE),
       count_min=min(y[i,]),count_max=max(y[i,]),nonzero=sum(y[i,]>0),full_failed=sum(fit$failed),
       gene_full_failed=as.logical(fit$failed[i]),gene_null_failed=as.logical(gn$failed[i]),
       gene_full_iter=fit$iter[i],gene_null_iter=gn$iter[i],ql_scale=fit$s2.post[i],df=test$df.total[i],native_p=test$table$PValue[i],independent_p=pr,n_refined=sum(polish))
    stopifnot(identical(rownames(test$table),ids),all(is.finite(test$table$PValue)),all(test$table$PValue>=0),all(test$table$PValue<=1))
    data.frame(lfc=test$table$logFC,p=checked,q=p.adjust(checked,'BH'),F=fstat,native_p=test$table$PValue,refined=polish)
  })
  t<-fits[[1]];m<-fits[[2]];old<-t$q<=.05;new<-m$q<=.05;sw<-which(old!=new)
  needs<-rep(FALSE,nrow(t))
  for(i in sw){v<-t$p;v[i]<-m$p[i];needs[i]<-((p.adjust(v,"BH")[i]<=.05)!=new[i])}
  write.csv(data.frame(gene=ids,beta0=t$lfc,p0=t$p,q0=t$q,F0=t$F,beta1=m$lfc,p1=m$p,q1=m$q,F1=m$F,peer=needs,native_p0=t$native_p,native_p1=m$native_p,refined0=t$refined,refined1=m$refined),
            file.path(out,paste0("ql_",set,"_genes.csv")),row.names=FALSE)
  tot[[set]]<-data.frame(cohort=set,n=ncol(y),genes=nrow(y),baseline=sum(old),alternative=sum(new),
                          gains=sum(!old&new),losses=sum(old&!new),peer_gains=sum(needs&new),peer_losses=sum(needs&old))
  h0<-p.adjust(t$native_p,'BH')<=.05;h1<-p.adjust(m$native_p,'BH')<=.05;changed<-which(h0!=h1)
  np<-vapply(changed,function(i){v<-t$native_p;v[i]<-m$native_p[i];(p.adjust(v,'BH')[i]<=.05)!=h1[i]},logical(1))
  native_tot[[set]]<-data.frame(cohort=set,baseline=sum(h0),alternative=sum(h1),gains=sum(!h0&h1),losses=sum(h0&!h1),peer_gains=sum(np&h1[changed]),peer_losses=sum(np&h0[changed]))
}
write.csv(do.call(rbind,native_tot),file.path(out,'ql_native_summary.csv'),row.names=FALSE)
write.csv(do.call(rbind,tot),file.path(out,"ql_summary.csv"),row.names=FALSE)
write.csv(do.call(rbind,diags),file.path(out,'ql_likelihood_check.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"ql_session.txt"));print(do.call(rbind,tot))
