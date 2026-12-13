# Raw uncentered response, QR, a different omitted cell class and native p.adjust.
a=commandArgs(TRUE);stopifnot(length(a)==2)
readp=function(x)read.csv(file.path(a[1],x),check.names=FALSE,colClasses="character")
sam=readp("samples.csv");id=sam$sample_id
genes=readp("genes.csv")$gene
fracs=function(x){
  tab=readp(paste0("LIBD/",x,".csv"))
  stopifnot(identical(tab$sample_id,id))
  as.matrix(data.frame(lapply(tab[-1],as.numeric)))
}
A=fracs("A");B=fracs("B")
m=length(genes);n=length(id)
stopifnot(m==16161,n==288,all(A>0),all(B>0),sum(as.numeric(sam$exposure))==218)
Y=t(matrix(readBin(file.path(a[1],"y.bin"),"double",m*n,size=8,endian="little"),m,n))
S=cbind(1,as.numeric(sam$exposure),scale(as.numeric(sam$age)),as.numeric(sam$male))
calc=function(t,kind){
  f=if(kind=="linear") A+t*(B-A) else exp((1-t)*log(A)+t*log(B))
  if(kind=="logratio")f=f/rowSums(f)
  X=cbind(S,f[,-3]);Q=qr(X);stopifnot(Q$rank==10)
  w=qr.coef(Q,diag(n))[2,]
  u=qr.Q(Q);w2=(w/(1-rowSums(u*u)))^2
  T=numeric(m)
  for(j in seq(1,m,by=2000)){
    ix=j:min(j+1999,m);y=Y[,ix,drop=FALSE]
    err=y-u%*%crossprod(u,y)
    T[ix]=drop(crossprod(w,y))/sqrt(drop(crossprod(w2,err*err)))
  }
  stopifnot(all(is.finite(T)))
  p=2*pt(-abs(T),n-Q$rank)
  list(p=p,q=p.adjust(p,"BH"))
}
for(kind in c("linear","logratio")){
  d=read.csv(file.path(a[2],paste0(kind,"_roundtrips.csv")),colClasses="character")
  rec=list();pos=c("before","inside","after")
  masks=file(file.path(a[2],paste0(kind,"_R_masks.bin")),open="wb")
  for(i in seq_len(nrow(d))){
    ix=match(strsplit(d$members[i],";",fixed=TRUE)[[1]],genes)
    stopifnot(length(ix)==as.integer(d$n[i]),!anyNA(ix))
    ss=list()
    for(j in 1:3){
      t=as.numeric(d[[pos[j]]][i]);z=calc(t,kind)
      hit=z$q<=0.05;ss[[j]]=hit
      writeBin(packBits(c(hit,rep(FALSE,(-length(hit))%%8L)),type="raw"),masks)
      rec[[length(rec)+1]]=data.frame(first=d$first[i],position=pos[j],t=t,
         gene=genes[ix],p=z$p[ix],q=z$q[ix],rank=sum(hit),selected=as.integer(hit[ix]))
    }
    stopifnot(all(ss[[1]]==ss[[3]]),identical(which(ss[[1]]!=ss[[2]]),sort(ix)))
    if(i%%4==0){cat(kind,i,"\n");flush.console()}
  }
  close(masks)
  write.csv(do.call(rbind,rec),file.path(a[2],paste0(kind,"_native_R.csv")),row.names=FALSE)
}
