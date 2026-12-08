a<-commandArgs(TRUE);out<-a[1];s<-read.csv(file.path(out,"GSE72509","endpoint_A.csv"));g<-s$gene;q<-s$q;pan<-read.csv(file.path(out,"locked_candidates.csv"))
ans<-lapply(split(pan,interaction(pan$k,pan$rule)),function(z){
   j<-match(z$gene,g);aligned<-sign(s$beta[j])==z$direction;hit<-q[j]<=.05&aligned
   data.frame(k=z$k[1],rule=z$rule[1],assayed=sum(!is.na(j)),same_direction=sum(aligned,na.rm=TRUE),
              confirmed=sum(hit,na.rm=TRUE),yield=sum(hit,na.rm=TRUE)/nrow(z),assayed_yield=sum(hit,na.rm=TRUE)/sum(!is.na(j)))
})
write.csv(do.call(rbind,ans),file.path(out,"validation_yield.csv"),row.names=FALSE);print(do.call(rbind,ans))
