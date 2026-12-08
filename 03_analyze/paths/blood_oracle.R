args<-commandArgs(TRUE);root<-normalizePath(args[1]);out<-normalizePath(args[2]);rd<-function(p)read.csv(p,check.names=FALSE)
for(set in c('all59','shared_flowcell47')){
 loc<-file.path(root,set);s<-rd(file.path(loc,'samples.csv'));y<-rd(file.path(loc,'expression.csv.gz'));Y<-t(as.matrix(y[-1]));fr<-lapply(c('a','b'),function(x){a<-rd(file.path(loc,paste0('fractions_',x,'.csv')));stopifnot(identical(a$sample_id,s$sample_id));as.matrix(a[-1])});
 # Different cell reference from the Python certificate. Irregular points are not fit in its dyadic checks.
 stopifnot(identical(rownames(Y),s$sample_id),!anyDuplicated(y[[1]]),all(is.finite(Y)))
 flat<-apply(Y,2,function(v)all(v==v[1]))
 ts<-c(0,sort(((seq_len(41)*sqrt(7))%%1)),1);obs<-sapply(ts,function(t){f<-fr[[1]]+t*(fr[[2]]-fr[[1]]);D<-cbind(1,s$exposure,as.matrix(s[startsWith(names(s),'cov_')]),f[,-1]);u<-qr(D);h<-rowSums(qr.Q(u)^2);stopifnot(u$rank==ncol(D),all(h<1-1e-10));e<-qr.resid(u,Y);w<-qr.coef(u,diag(nrow(D)))[2,];se<-sqrt(colSums((e*(w/(1-h)))^2));stopifnot(all(se[!flat]>.Machine$double.eps));tt<-numeric(length(flat));tt[!flat]<-abs(qr.coef(u,Y)[2,!flat]/se[!flat]);tt});
 df<-nrow(Y)-2-sum(startsWith(names(s),'cov_'))-(ncol(fr[[1]])-1);m<-ncol(Y);write.csv(data.frame(t=ts),file.path(out,paste0(set,'_oracle_grid.csv')),row.names=FALSE);writeBin(as.double(obs),file.path(out,paste0(set,'_oracle_t.bin')),size=8,endian='little');writeBin(qt(.05*(1:m)/(2*m),df,lower.tail=FALSE),file.path(out,paste0(set,'_bh_critical.bin')),size=8,endian='little')
}
