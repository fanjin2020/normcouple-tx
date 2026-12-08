w<-commandArgs(TRUE)[1];out<-w;s<-list(); diag<-list()
for (st in c('all59','shared_flowcell47')){
 arms<-lapply(1:2,function(k){a<-read.csv(file.path(out,paste0('nb_',st,'_',k,'.csv.gz')));a$ind_p<-pf(a$LR/a$scale,1,a$df,lower.tail=FALSE)
   stopifnot(all(is.finite(a$ind_p)));a})
 stopifnot(identical(arms[[1]]$gene,arms[[2]]$gene));
 for(k in 1:2){a<-arms[[k]];d<-abs(a$ind_p-a$native_p);bad<-which(d>1e-4);fd<-abs(a$native_dev_full-a$full_deviance);nd<-abs(a$native_dev_null-a$null_deviance);diag[[length(diag)+1]]<-data.frame(cohort=st,arm=k,n=nrow(a),p_error_gt_1e4=sum(d>1e-4),p_error_gt_001=sum(d>.01),max_p_error=max(d),genes=paste(a$gene[bad],collapse=';'),max_full_dev_error=max(fd),max_null_dev_error=max(nd),n_full_gt001=sum(fd>.01),n_null_gt001=sum(nd>.01),max_score=max(a$NB_score_max_batch));}
 for(m in c('native_p','ind_p')){p<-arms[[1]][[m]];q<-arms[[2]][[m]];h0<-p.adjust(p,'BH')<=.05;h1<-p.adjust(q,'BH')<=.05;g<-which(h0!=h1);peer<-sapply(g,function(i){v<-p;v[i]<-q[i];(p.adjust(v,'BH')[i]<=.05)!=h1[i]});
   s[[length(s)+1]]<-data.frame(cohort=st,likelihood=m,baseline=sum(h0),alternative=sum(h1),gains=sum(!h0&h1),losses=sum(h0&!h1),peer_gains=sum(peer&h1[g]),peer_losses=sum(peer&h0[g]))}
}
write.csv(do.call(rbind,diag),file.path(out,'nb_diagnostics.csv'),row.names=FALSE);write.csv(do.call(rbind,s),file.path(out,'nb_summary.csv'),row.names=FALSE);print(do.call(rbind,s))
