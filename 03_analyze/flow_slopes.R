# R 4.4.2 and the fixed analysis kernels, no contributed packages.
args <- commandArgs(TRUE)
stopifnot(length(args)==4L, as.character(getRversion())=="4.4.2")
mode <- args[1]; prepared <- normalizePath(args[2]); rawdir <- normalizePath(args[3])
out <- args[4]; dir.create(out, recursive=TRUE, showWarnings=FALSE)
source("geometry.R")
RNGkind("Mersenne-Twister","Inversion","Rejection")
rd <- function(file,...) read.csv(file,check.names=FALSE,...)
put <- function(obj,file) write.csv(obj,file.path(out,paste0(file,".csv")),row.names=FALSE,na="")
closed <- function(a) {stopifnot(all(is.finite(a)),min(a)>=0,max(abs(rowSums(a)-1))<1e-8);a}
tight <- function(a,b,tol=1e-8) stopifnot(identical(dim(a),dim(b)),length(a)==length(b),max(abs(a-b))<tol)
agescore <- function(b) {
  ab<-abs(b[,1]-b[,2]); af<-abs(b[,1]-b[,3]); bf<-abs(b[,2]-b[,3])
  c(median_RNA_pair=median(ab),median_TMM_flow=median(af),median_MRN_flow=median(bf),
    paired_excess=median((af+bf)/2-ab))
}
external <- function() {
  loc<-prepared
  get<-function(n)rd(file.path(loc,paste0(n,".csv")))
  s<-get("samples");cl<-c("B-cells","CD4","CD8","NK","Monocytes")
  stopifnot(nrow(s)==141,!anyDuplicated(s$gsm),!anyDuplicated(s$count_column))
  getfrac<-function(n){d<-get(n);stopifnot(identical(d$gsm,s$gsm),identical(names(d)[-1],cl));closed(as.matrix(d[cl]))}
  qs<-list(EPIC=list(TMM=getfrac("cell_a"),MRN=getfrac("cell_b")),unit=list(TMM=getfrac("rna_a"),MRN=getfrac("rna_b")))
  F<-closed(as.matrix(s[cl])); den<-get("denominators"); stopifnot(identical(s$gsm,den$gsm))
  raw<-rd(file.path(rawdir,"GSE193141_counts.csv.gz"),colClasses=c("character","character",rep("integer",159)))
  counts<-as.matrix(raw[s$count_column]);rownames(counts)<-raw$Geneid
  stopifnot(!anyDuplicated(raw$Geneid),all(colSums(counts)==den$raw_library),all(den$eff_library>0))
  eligible<-rownames(counts)[rowSums(sweep(counts,2,den$raw_library/1e6,">="))>=ceiling(nrow(s)/2)&
    !rownames(counts)%in%get("marker_panel")$ensembl]
  stopifnot(length(eligible)==14335)
  set.seed(933741L); panel<-sort(sample(eligible,1000L),method="radix")
  ids<-c(panel,sort(setdiff(eligible,panel),method="radix"))
  Y<-t(log2(1+1e6*sweep(counts[ids,,drop=FALSE],2,den$eff_library,"/")))
  x<-(s$age-mean(s$age))/10; C<-cbind(intercept=1,sex=s$sex_male);Cb<-cbind(C,block=s$submission_block)
  fam<-list(original_1000=seq_len(1000),remaining_13335=1001:ncol(Y))
  sums<-list()
  for (scale in names(qs)) for (cov in c("sex","sex_block")) {
    ds<-lapply(c(qs[[scale]],list(flow=F)),function(q)design(x,if(cov=="sex")C else Cb,q))
    fs<-lapply(ds,prep_fit); beta<-vapply(fs,function(f) drop(crossprod(f$w,Y)),numeric(ncol(Y)))
    for (g in names(fam)) sums[[length(sums)+1L]]<-data.frame(scale=scale,covariates=cov,panel=g,
      genes=length(fam[[g]]),t(agescore(beta[fam[[g]],,drop=FALSE])))
    if (scale!="EPIC" || cov!="sex") next
    yy<-Y[,fam[[1]],drop=FALSE]
    fits<-lapply(fs,fit_many,Y=yy); b<-vapply(fits,`[[`,numeric(1000),"beta")
    p<-vapply(fits,`[[`,numeric(1000),"p");se<-vapply(fits,`[[`,numeric(1000),"se")
    qs5<-apply(p,2,p.adjust,method="BH"); hit<-qs5<=.05
    put(data.frame(ensembl=panel,beta_T=b[,1],beta_M=b[,2],beta_F=b[,3],
                   se_T=se[,1],se_M=se[,2],se_F=se[,3],q_T=qs5[,1],q_M=qs5[,2],q_F=qs5[,3]),"external_genes")
    put(data.frame(TMM=hit[,1],MRN=hit[,2],flow=hit[,3]) |> table() |> as.data.frame(),"external_call_patterns")
    # Repeated rows in a donor bootstrap are represented by integer case weights.
    set.seed(361203L);ss<-split(seq_len(nrow(s)),s$sex_male)
    N<-replicate(2000,tabulate(unlist(lapply(ss,function(v)sample(v,length(v),replace=TRUE))),nrow(s)))
    write.csv(data.frame(gsm=s$gsm,N),gzfile(file.path(out,"donor_counts.csv.gz")),row.names=FALSE)
    weights<-function(D) t(vapply(seq_len(ncol(N)),function(j){
      mult<-sqrt(N[,j]); Z<-qr(D[,-2,drop=FALSE]*mult); stopifnot(Z$rank==ncol(D)-1)
      z<-qr.resid(Z,mult*D[,2]);stopifnot(sum(z^2)>1e-12);mult*z/sum(z^2)
    },numeric(nrow(s))))
    W<-lapply(ds,weights)
    boot<-matrix(NA_real_,ncol(N),4,dimnames=list(NULL,names(agescore(b))))
    for (start in seq(1,ncol(N),by=100)){
      j<-start:min(start+99,ncol(N)); bs<-lapply(W,function(w)w[j,,drop=FALSE]%*%yy)
      for(k in seq_along(j)) boot[j[k],]<-agescore(cbind(bs[[1]][k,],bs[[2]][k,],bs[[3]][k,]))
    }
    put(data.frame(replicate=seq_len(nrow(boot)),boot),"external_bootstrap")
    put(data.frame(metric=colnames(boot),observed=agescore(b),lower=apply(boot,2,quantile,.025),
                   upper=apply(boot,2,quantile,.975),draws=nrow(boot)),"external_intervals")
  }
  put(do.call(rbind,sums),"external_contrasts")
}


stopifnot(mode=="external"); external()
