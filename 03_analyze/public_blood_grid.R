# Primary full-family refits: each t has a new regression and a new BH correction.
stopifnot(as.character(getRversion())=='4.4.2')
a<-commandArgs(TRUE);prep<-a[1];dest<-a[2];sets<-a[-(1:2)];rd<-function(p)read.csv(p,check.names=FALSE,stringsAsFactors=FALSE)
for(st in sets){
 loc<-file.path(prep,st);out<-file.path(dest,st);dir.create(out,recursive=TRUE,showWarnings=FALSE)
 s<-rd(file.path(loc,'samples.csv'));g<-as.character(rd(file.path(loc,'genes.csv'))$gene);n<-nrow(s);m<-length(g);id<-s$sample_id
 stopifnot(!anyDuplicated(id),!anyDuplicated(s$subject),!anyDuplicated(g),setequal(s$exposure,0:1))
 f<-lapply(c('A','B'),function(k){v<-rd(file.path(loc,paste0(k,'.csv')));stopifnot(identical(v$sample_id,id));as.matrix(v[-1])})
 stopifnot(identical(colnames(f[[1]]),colnames(f[[2]])),all(vapply(f,function(P)max(abs(rowSums(P)-1))<1e-8&&min(P)>=0,logical(1))))
 Y<-matrix(readBin(file.path(loc,'y.bin'),double(),n=n*m,size=8,endian='little'),n,byrow=TRUE);stopifnot(file.info(file.path(loc,'y.bin'))$size==8*n*m,all(is.finite(Y)))
 nuis<-as.matrix(s[setdiff(names(s),c('sample_id','subject','exposure'))]);C<-cbind(1,s$exposure,nuis);colnames(C)[1:2]<-c('intercept','exposure')
 if('age'%in%colnames(C))C[,'age']<-as.numeric(scale(C[,'age']))
 flat<-apply(Y,2,function(v)all(v==v[1]));ts<-seq(0,1,length.out=101L);stored<-list()
 fit<-function(t){
  P<-(1-t)*f[[1]]+t*f[[2]];D<-cbind(C,P[,-ncol(P),drop=FALSE]);u<-qr(D);h<-rowSums(qr.Q(u)^2);df<-n-u$rank;stopifnot(u$rank==ncol(D),df>1,all(1-h>1e-9))
  e<-qr.resid(u,Y);coef<-qr.coef(u,Y)[2,];wt<-qr.coef(u,diag(n))[2,]
  se<-sqrt(colSums((e*(wt/(1-h)))^2));ok<-se>.Machine$double.eps&!flat;stopifnot(all(is.finite(se)),all(is.finite(coef)),all(ok|flat))
  pv<-rep(1,m);pv[ok]<-2*pt(-abs(coef[ok]/se[ok]),df);q<-p.adjust(pv,'BH');stopifnot(all(is.finite(q)))
  if(t%in%c(0,1))stored[[if(t==0)'A' else 'B']]<<-list(beta=coef,se=se,q=q)
  q
 }
 invisible(fit(0));invisible(fit(1))
 write.csv(data.frame(gene=g,beta=stored$A$beta,se=stored$A$se,q=stored$A$q),file.path(out,'endpoint_A.csv'),row.names=FALSE)
 cat('Endpoints verified:',st,n,m,'\n');flush.console();t0<-proc.time()[['elapsed']];Q<-vapply(ts,fit,numeric(m));time<-proc.time()[['elapsed']]-t0
 hit<-Q<=.05;endpoint<-hit[,1]!=hit[,101];both<-hit[,1]&hit[,101];neither<-!hit[,1]&!hit[,101]
 ladder<-do.call(rbind,lapply(c(2L,5L,21L,101L),function(k){
  ix<-round(seq(1,101,length.out=k));hh<-hit[,ix,drop=FALSE];up<-neither&rowSums(hh)>0;dn<-both&rowSums(!hh)>0
  data.frame(study=st,n=n,cases=sum(s$exposure),genes=m,grid=k,baseline=sum(hit[,1]),alternative=sum(hit[,101]),both_selected=sum(both),neither_selected=sum(neither),disagree=sum(endpoint),hidden_exit=sum(dn),hidden_entry=sum(up),hidden=sum(dn|up),all_switches=sum(endpoint|dn|up))
 }))
 ix<-which(!endpoint&(rowSums(hit)>0&rowSums(!hit)>0));j<-vapply(ix,function(i)which(hit[i,]!=hit[i,1])[1],integer(1))
 h<-data.frame(study=rep(st,length(ix)),gene=g[ix],direction=ifelse(both[ix],'exit','entry'),q_A=Q[ix,1],q_B=Q[ix,101],t_witness=ts[j],q_witness=Q[cbind(ix,j)],min_q=apply(Q[ix,,drop=FALSE],1,min),max_q=apply(Q[ix,,drop=FALSE],1,max))
 write.csv(ladder,file.path(out,'grids.csv'),row.names=FALSE);write.csv(h,file.path(out,'witness.csv'),row.names=FALSE);write.csv(data.frame(study=st,grid101_elapsed_sec=time,df=n-ncol(C)-(ncol(f[[1]])-1),flat=sum(flat)),file.path(out,'timing.csv'),row.names=FALSE)
 print(ladder);flush.console()
}
