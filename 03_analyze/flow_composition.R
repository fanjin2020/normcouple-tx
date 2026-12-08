source("geometry.R")
a <- commandArgs(TRUE)
stopifnot(length(a)==2L,as.character(getRversion())=="4.4.2")
inp <- a[1]
out <- a[2]
stopifnot(dir.exists(inp),dir.exists(out))
RNGkind("Mersenne-Twister","Inversion","Rejection")
read_input <- function(name) read.csv(file.path(inp,name),check.names=FALSE)
save_tbl <- function(val,name) write.csv(val,file.path(out,paste0(name,".csv")),row.names=FALSE,na="")
s <- read_input("samples.csv")
classes <- c("B-cells","CD4","CD8","NK","Monocytes")
stopifnot(nrow(s)==141L,all(s$sex_male%in%0:1),!anyDuplicated(s$gsm))
P <- as.matrix(s[classes])
extract <- function(name) {
  v<-read_input(name)
  stopifnot(identical(v$gsm,s$gsm),identical(names(v)[-1],classes))
  q<-as.matrix(v[classes])
  stopifnot(min(q)>=0,max(abs(rowSums(q)-1))<1e-8)
  q
}
Qa<-extract("cell_a.csv"); Qb<-extract("cell_b.csv")
Ra<-extract("rna_a.csv"); Rb<-extract("rna_b.csv")
stopifnot(max(abs(rowSums(P)-1))<1e-8)
x<-(s$age-mean(s$age))/10
C<-cbind(intercept=1,sex=s$sex_male)
Cblock<-cbind(C,submission_block=s$submission_block)
n<-length(x)
Bboot<-2000L
set.seed(482012L)
strata<-split(seq_len(n),s$sex_male)
draws<-replicate(Bboot,unlist(lapply(strata,function(ii)sample(ii,length(ii),replace=TRUE)),use.names=FALSE))
proj <- function(E,x,C) {
  q<-qr(C)
  stopifnot(q$rank==ncol(C))
  z<-qr.resid(q,x)
  stopifnot(sum(z^2)>1e-8)
  drop(crossprod(z,E))/sum(z^2)
}

metrics<-function(E,xx,cc) {
  axis<-proj(E,xx,cc)
  c(rmse=sqrt(mean(E^2)),axis_norm=sqrt(sum(axis^2)),setNames(axis,classes))
}
comp<-list()
for (scale in c("EPIC_yields","unit_yields")) for (cov in c("sex","sex_and_accession_block")) {
  c0<-if(cov=="sex")C else Cblock
  pa<-if(scale=="EPIC_yields")Qa else Ra
  pb<-if(scale=="EPIC_yields")Qb else Rb
  arms<-list(TMM_minus_flow=pa-P,MRN_minus_flow=pb-P,MRN_minus_TMM=pb-pa)
  boot<-function(E) apply(draws,2,function(ii)metrics(E[ii,,drop=FALSE],x[ii],c0[ii,,drop=FALSE]))
  vals<-lapply(arms,function(e)metrics(e,x,c0))
  boots<-lapply(arms,boot)
  # The difference of error metrics is not the magnitude of the between-workflow composition change.
  vals$MRN_error_metric_minus_TMM<-vals$MRN_minus_flow-vals$TMM_minus_flow
  boots$MRN_error_metric_minus_TMM<-boots$MRN_minus_flow-boots$TMM_minus_flow
  for (contrast in names(vals)) {
    CI<-t(apply(boots[[contrast]],1,quantile,probs=c(.025,.975),names=FALSE))
    comp[[length(comp)+1L]]<-data.frame(scale=scale,covariates=cov,contrast=contrast,
      metric=names(vals[[contrast]]),estimate=as.numeric(vals[[contrast]]),
      lo=CI[,1],hi=CI[,2],donors=n,bootstrap=Bboot)
  }
}
save_tbl(do.call(rbind,comp),"external_composition")
