a<-commandArgs(TRUE);stopifnot(length(a)==2L,as.character(getRversion())=="4.4.2");source("geometry.R")
p<-a[1];rd<-function(f)read.csv(file.path(p,f),check.names=FALSE)
s<-rd("samples.csv");genes<-rd("genes.csv")$gene
C<-cbind(1,as.numeric(scale(s$age)),s$male);n<-nrow(s)
Y<-matrix(readBin(file.path(p,"y.bin"),"double",n*length(genes),size=8,endian="little"),n,byrow=TRUE)
labels<-c(A="All-gene TMM",B="MRN",unscaled="Unscaled complete exclusion",scaled="Reference-scaled complete exclusion")
out<-list()
for(ref in c("LIBD","SEAAD")){
  fits<-lapply(names(labels),function(k){
    P<-rd(file.path(ref,paste0(k,".csv")));stopifnot(identical(P$sample_id,s$sample_id))
    f<-prep_fit(design(s$exposure,C,as.matrix(P[-1])));v<-fit_many(f,Y);v$w<-f$w;v$hit<-qbh(v$p)<=.05;v
  });names(fits)<-names(labels)
  for(pair in list(c("A","unscaled"),c("A","B"),c("A","scaled"),c("unscaled","scaled"))){
    u<-fits[[pair[1]]];v<-fits[[pair[2]]];change<-v$beta-u$beta
    out[[length(out)+1L]]<-data.frame(reference=ref,baseline=unname(labels[pair[1]]),alternative=unname(labels[pair[2]]),samples=n,family_size=length(genes),baseline_called=sum(u$hit),alternative_called=sum(v$hit),called_in_both=sum(u$hit&v$hit),gained=sum(!u$hit&v$hit),lost=sum(u$hit&!v$hit),crossings=sum(u$hit!=v$hit),crossing_fraction=mean(u$hit!=v$hit),beta_rms=sqrt(mean(change^2)),se_ratio_median=median(v$se/u$se),weight_identity_error=max(abs(change-drop(crossprod(v$w-u$w,Y)))))
  }
}
write.csv(do.call(rbind,out),file.path(a[2],"TableS27A.csv"),row.names=FALSE)
