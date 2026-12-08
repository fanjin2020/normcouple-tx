# Direct QR fits on both independent quantifications with separately rebuilt training masks.
a<-commandArgs(TRUE);raw<-a[1];prep<-a[2];out<-a[3];stopifnot(as.character(getRversion())=='4.4.2')
sm<-read.csv(file.path(prep,'mixture_samples.csv'),check.names=FALSE)
d<-sm[['mixture cell line nci-h1975']]; dat<-read.delim(file.path(raw,'GSE64098_counts.gz'),check.names=FALSE)
tar<-file.path(raw,'GSE64098_RAW.tar'); entries<-untar(tar,list=TRUE,tar='internal'); tmp<-tempfile();dir.create(tmp)
stopifnot(length(entries)==40L,all(grepl('^GSM[0-9]+_R[123]D?_[0-9]{3}_(mRNA|TotalRNA)\\.txt\\.gz$',entries)))
untar(tar,files=entries,exdir=tmp,tar='internal');o<-list()
for(src in c('ncbi','submitter')){
 pref<-if(src=='ncbi')'mixture' else 'author_mixture';est<-read.csv(file.path(out,paste0(pref,'_predictions.csv')));ref<-rep(NA_real_,nrow(est))
 for(prot in c('mRNA','TotalRNA')){
    if(src=='ncbi'){ids<-as.character(dat[[1]]);m<-as.matrix(dat[,-1])}else{
       e<-entries[endsWith(entries,paste0('_',prot,'.txt.gz'))];tabs<-lapply(file.path(tmp,e),read.delim)
       ids<-as.character(tabs[[1]]$EntrezID);stopifnot(all(vapply(tabs,function(x)identical(as.character(x$EntrezID),ids),logical(1))))
       m<-sapply(tabs,'[[','Count');colnames(m)<-sub('_.*','',e)
    }
    m<-sweep(m,2,colSums(m),'/')*1e6
    for(i in which(est$library==prot)){
       s<-match(est$gsm[i],sm$gsm);ok<-sm$library==prot & sm$good==1 & sm$replicate!=sm$replicate[s]
       stopifnot(sum(ok&d==0)==2,sum(ok&d==100)==2,d[s]%in%c(25,50,75),est$truth[i]==d[s]/100)
       a<-rowMeans(m[,sm$gsm[ok&d==0],drop=FALSE]);v<-rowMeans(m[,sm$gsm[ok&d==100],drop=FALSE])-a
       ix<-seq_along(ids);if(est$rule[i]=='restricted'){k<-order(v,ids,method='radix');ix<-c(head(k,50),tail(k,50))}
       ref[i]<-min(1,max(0,qr.solve(matrix(v[ix],ncol=1),(m[,est$gsm[i]]-a)[ix])))
    }
 }
 delta<-max(abs(est$estimate-ref));sums<-read.csv(file.path(out,paste0(pref,'_summary.csv')))
 for(j in seq_len(nrow(sums))){k<-est$library==sums$library[j]&est$rule==sums$rule[j];stopifnot(sum(k)==9,abs(sqrt(mean((ref[k]-est$truth[k])^2))-sums$rmse[j])<1e-11)}
 stopifnot(nrow(est)==36,delta<1e-10);o[[src]]<-data.frame(source=src,predictions=length(ref),unique_intermediate_libraries=length(unique(est$gsm)),max_abs_delta=delta)
}
write.csv(do.call(rbind,o),file.path(out,'mixture_independent_check.csv'),row.names=FALSE);print(do.call(rbind,o))
