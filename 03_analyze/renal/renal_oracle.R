w <- commandArgs(TRUE)[1]
y <- read.csv(file.path(w,"renal_paired_expression.csv.gz"),check.names=FALSE);Y <- t(as.matrix(y[-1]))
s <- read.csv(file.path(w,"renal_pair_compositions.csv")); A <- as.matrix(s[c('A_L','A_M')]); B <- as.matrix(s[c('B_L','B_M')])
g <- read.csv(file.path(w,"renal_gene_endpoints.csv.gz")); stopifnot(identical(g$entrez,y$entrez))
ts <- c(0,sort((seq_len(41)*sqrt(7))%%1),1)
obs <- sapply(ts,function(t) {
    D<-cbind(1,A+t*(B-A));u<-qr(D);h<-rowSums(qr.Q(u)^2)
    stopifnot(u$rank==3,all(h<1-1e-10));v<-qr.coef(u,diag(nrow(D)))[1,]
    e<-qr.resid(u,Y);se<-sqrt(colSums((e*(v/(1-h)))^2));b<-qr.coef(u,Y)[1,]
    zero<-colSums(abs(Y))==0;stopifnot(all(se[!zero]>.Machine$double.eps));tt<-numeric(length(se));tt[!zero]<-abs(b[!zero]/se[!zero]);tt
})
df<-nrow(Y)-3;m<-ncol(Y)
for (i in c(1L,length(ts))) stopifnot(max(abs(p.adjust(2*pt(-obs[,i],df),'BH')-if(i==1L)g$qA else g$qB))<1e-10)
write.csv(data.frame(t=ts),file.path(w,'renal16_oracle_grid.csv'),row.names=FALSE)
writeBin(as.double(obs),file.path(w,'renal16_oracle_t.bin'),size=8,endian='little')
writeBin(qt(.05*(1:m)/(2*m),df,lower.tail=FALSE),file.path(w,'renal16_bh_critical.bin'),size=8,endian='little')
