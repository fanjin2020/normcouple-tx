a<-commandArgs(TRUE);stopifnot(length(a)==3L,as.character(getRversion())=="4.4.2")
raw<-a[1];out<-a[2];sig<-a[3]
ids<-read.csv(file.path(out,"samples.csv"))$sample_id
bg<-read.csv(file.path(out,"background.csv"),colClasses="character")$gene
test<-read.csv(file.path(out,"genes.csv"),colClasses="character")$gene
X<-matrix(readBin(file.path(out,"counts.bin"),"integer",length(ids)*length(bg),endian="little",size=4),nrow=length(bg),dimnames=list(bg,ids))
source(file.path(raw,"calcNormFactors.R"))
den<-colSums(X)*calcNormFactors.default(X,method="TMM")
stopifnot(length(den)==288,all(is.finite(den)&den>0))
writeLines(sprintf("%.17g",den),file.path(out,"tmm.txt"))
outside<-X[!bg%in%test,,drop=FALSE]
without<-colSums(outside)*calcNormFactors.default(outside,method="TMM")
stopifnot(all(is.finite(without)&without>0))
m<-length(test);writeBin(qt(.05*seq_len(m)/(2*m),278,lower.tail=FALSE),file.path(out,"critical_t.bin"),size=8,endian="little")
stopifnot(dir.exists(sig))
files<-paste0("dtangle/R/",c("baseline_fn.R","combine_Y_refs.R","dtangle.R","get_gamma.R","marker_list.R","phats_fn.R","process_markers.R","sysdata.rda"))
tmp<-tempfile();dir.create(tmp)
untar(file.path(raw,"dtangle_2.0.9.tar.gz"),files=files,exdir=tmp,tar="internal")
for(f in head(files,-1))source(file.path(tmp,f))
load(file.path(tmp,tail(files,1)))
for(ref in c("LIBD","SEAAD")){
  s<-read.csv(file.path(sig,paste0(ref,"_signature.csv")),colClasses=c("character","integer",rep("numeric",7)),check.names=FALSE)
  P<-as.matrix(s[,-(1:2)]);M<-t(X[s$entrez,,drop=FALSE]); ix<-lapply(1:7,function(k)which(s$owner==k))
  param<-read.csv(file.path(sig,paste0(ref,"_scale.csv")),check.names=FALSE)
  stopifnot(identical(param$cell,colnames(P)),all(lengths(ix)>=10),all(param$yield>0),length(unique(param$anchor))==1L)
  for(arm in c("A","B","unscaled","scaled")){
    partial<-arm=="B";mass<-colSums(P)
    d<-switch(arm,A=den,B=rowSums(M),unscaled=without,scaled=without/param$non_test_share[1])
    a0<-if(partial)sweep(P,2,mass,"/") else P
    scale<-if(partial)1e6*param$anchor[1] else 1e6
    q<-dtangle(Y=log2(M/d*scale+1),references=log2(t(a0)*scale+1),markers=ix,n_markers=lengths(ix),data_type="rna-seq")$estimates
    y<-if(partial)param$yield*mass else param$yield
    p<-sweep(q,2,y,"/");p<-p/rowSums(p)
    stopifnot(identical(dim(p),c(288L,7L)),all(is.finite(p)),min(p)>0,max(abs(rowSums(p)-1))<1e-12)
    colnames(p)<-colnames(P);dir.create(file.path(out,ref),showWarnings=FALSE)
    write.csv(data.frame(sample_id=ids,p,check.names=FALSE),file.path(out,ref,paste0(arm,".csv")),row.names=FALSE)
  }
}
