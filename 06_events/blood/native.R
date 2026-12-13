# Independent reference: native dtangle, QR in R with a different dropped cell and p.adjust.
options(warn=1)
a=commandArgs(TRUE);raw=a[1]; kind=a[2]; files=a[3]
root='replica'
getm=function(n) read.csv(file.path(root,paste0(n,'.csv')),check.names=FALSE)
z=getm("all59/samples");den=getm("denominators");mr=getm("markers")
ln=getm("analyzed_lanes"); rr=getm('reference_libraries')
cols=unique(mr$cell_class)
refseq=getm('reference_scale')
y=read.csv(file.path(root,'all59/expression.csv.gz'),check.names=FALSE)
ids=y[,1];Y=t(as.matrix(y[,-1]));m=length(ids)
stopifnot(m==14522,identical(colnames(y)[-1],z$sample_id),identical(z$sample_id,den$sample_id))
if(kind=='refit'){
  mat=function(f) read.delim(file.path(raw,f),quote='',comment.char='',check.names=FALSE,row.names=1)
  B=mat('GSE112087_counts-matrix-EnsembIDs-GRCh37.p10.txt.gz')
  T0=t(as.matrix(B[mr$gene_id,ln$lane]))
  M=rowsum(T0,ln$donor_id)[z$sample_id,]
  stopifnot(all(rowSums(M)==den$marker_reads))
  L=mat('GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz')[,rr$library]
  L=sweep(as.matrix(L),2,colSums(L),'/')
  R=sapply(cols,function(cell) rowMeans(L[mr$gene_id,rr$cell==cell]))
  mass=colSums(R)
  marks=setNames(lapply(cols,function(k)which(mr$cell_class==k)),cols)
  libs=paste0('dtangle/R/',c('baseline_fn.R','combine_Y_refs.R','dtangle.R','get_gamma.R','marker_list.R','phats_fn.R','process_markers.R','sysdata.rda'))
  tmp=tempfile();dir.create(tmp)
  untar(file.path(raw,'dtangle_2.0.9.tar.gz'),files=libs,exdir=tmp,tar='internal')
  for(f in head(libs,-1))source(file.path(tmp,f))
  load(file.path(tmp,tail(libs,1)))
  prop=function(t){
    denom=exp((1-t)*log(den$TMM_effective_library)+t*log(den$marker_reads))
    s=1e6*mean(mass)^t
    p=dtangle(Y=log2(1+s*sweep(M,1,denom,'/')),references=log2(1+s*t(sweep(R,2,mass^t,'/'))),
      markers=marks,n_markers=lengths(marks),data_type='rna-seq')$estimates
    p=sweep(p,2,mass^t,'/');p/rowSums(p)
  }
} else {
  stopifnot(kind=='linear')
  A=as.matrix(getm('all59/fractions_a')[,-1]);B=as.matrix(getm('all59/fractions_b')[,-1])
  prop=function(t) A*(1-t)+B*t
}
calc=function(t){
  D=cbind(1,z$exposure,as.matrix(z[startsWith(names(z),'cov_')]),prop(t)[,-6])
  qrD=qr(D)
  stopifnot(qrD$rank==10)
  w=qr.coef(qrD,diag(59))[2,]
  Q=qr.Q(qrD)
  e=Y-Q%*%crossprod(Q,Y)
  se=sqrt(drop(crossprod((w/(1-rowSums(Q^2)))^2,e*e)))
  stopifnot(all(is.finite(se)),all(se>0))
  2*pt(-abs(drop(crossprod(w,Y))/se),49)
}
select=function(p)p.adjust(p,method='BH')<=.05
v=read.csv(files)
result=list()
for(j in seq_len(nrow(v))){
  l=calc(v$left[j]);r=calc(v$right[j]);a0=select(l);a1=select(r)
  i=match(v$trigger[j],ids)
  got=which(a0!=a1);k=max(sum(a0),sum(a1))
  forward=l;forward[i]=r[i];back=r;back[i]=l[i]
  expect=sort(strsplit(v$members[j],';',fixed=TRUE)[[1]])
  ok=identical(sort(ids[got]),expect)&&all(select(forward)==a1)&&all(select(back)==a0)&&
    sum(a0)==v$old[j]&&sum(a1)==v$new[j]&&i%in%got&&
    (l[i]<=.05*k/m)!=(r[i]<=.05*k/m)
  result[[j]]=data.frame(event=j,trigger=ids[i],actual_old=sum(a0),actual_new=sum(a1),
    n=length(got),left_margin=l[i]-.05*k/m,right_margin=r[i]-.05*k/m,ok=ok)
  if(j%%50==0) {cat(kind,j,'\n');flush.console()}
}
out=do.call(rbind,result)
write.csv(out,sub('.csv$','_native.csv',files),row.names=FALSE)
print(table(out$ok));stopifnot(all(out$ok))
