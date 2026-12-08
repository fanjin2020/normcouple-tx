# Refit all published witnesses and one non-midpoint position in every leaf.
stopifnot(as.character(getRversion())=="4.4.2")
args<-commandArgs(TRUE);src<-args[1];base<-args[2];out<-file.path(base,"paths/logratio")
rd<-function(f)read.csv(f,stringsAsFactors=FALSE,check.names=FALSE,na.strings=c("","NA"))
s<-rd(file.path(src,"samples.csv"));ids<-as.character(rd(file.path(src,"genes.csv"))$gene)
n<-nrow(s);m<-length(ids);df<-278L;w<-ceiling(m/8)
stopifnot(n==288L,m==16161L,!anyDuplicated(s$subject),!anyDuplicated(ids))
readbits<-function(f,k){
  a<-readBin(f,"raw",n=k*w);stopifnot(length(a)==k*w)
  matrix(as.logical(rawToBits(a)),nrow=k,byrow=TRUE)[,seq_len(m),drop=FALSE]
}
tab<-rd(file.path(out,"leaves.csv"));k<-nrow(tab)
stopifnot(tab$left[1]==0,tail(tab$right,1)==1,all(head(tab$right,-1)==tail(tab$left,-1)),all(tab$left<tab$right))
must<-readbits(file.path(out,"local_must.bits"),k);may<-readbits(file.path(out,"local_possible.bits"),k)
py<-rd(file.path(out,"gene_classes.csv.gz"));joint<-rd(file.path(out,"both_paths.csv.gz"))
lin<-rd(file.path(base,"paths/linear/gene_classes.csv.gz"));orig<-rd(file.path(base,"hc3/estimates.csv"));orig$gene_id<-orig$gene;v<-rd(file.path(base,"hc3/decisions.csv.gz"));stopifnot(identical(orig$gene,v$gene));orig$tmm_beta<-orig$beta0;orig$tmm_se<-orig$se0;orig$tmm_q<-v$q0;orig$mrn_beta<-orig$beta1;orig$mrn_se<-orig$se1;orig$mrn_q<-v$q1
stopifnot(identical(ids,as.character(py$gene)),identical(ids,as.character(joint$gene)),identical(ids,as.character(lin$gene)),
          identical(ids,as.character(orig$gene_id)),all(must<=may))
probe<-rd(file.path(out,"probes.csv"));sel<-probe$index_r;stopifnot(identical(ids[sel],as.character(probe$gene)))
bound<-function(name){a<-readBin(file.path(out,name),"double",k*length(sel),size=8,endian="little")
   stopifnot(length(a)==k*length(sel));matrix(a,nrow=k,byrow=TRUE)}
low<-bound("probe_low.bin");high<-bound("probe_high.bin")
gr<-seq(0,200)/200; grid<-readbits(file.path(base,"paths/logratio_grid201.bits"),length(gr))
fits<-rd(file.path(out,"continuous_fit_times.csv"))$t
tt<-sort(unique(c(gr,fits,tab$left+(tab$right-tab$left)*(sqrt(5)-1)/2)))
ord<-rev(seq_len(n));Y<-matrix(readBin(file.path(src,"y.bin"),double(),n*m,size=8,endian="little"),nrow=n,byrow=TRUE)[ord,]
parts<-lapply(c("A","B"),function(nm){a<-rd(file.path(src,"LIBD",paste0(nm,".csv")));stopifnot(identical(a$sample_id,s$sample_id));as.matrix(a[ord,-1])})
A<-parts[[1]];B<-parts[[2]];C<-cbind(1,s$exposure[ord],as.numeric(scale(s$age[ord])),s$male[ord])
La<-log(A/A[,1]);Lb<-log(B/B[,1])
maxend<-numeric(3);boundchecks<-0;statchecks<-0;labels<-0;violation<-0;seen<-integer(k)
yes<-no<-rep(FALSE,m);sy<-!is.na(py$selected_t);sn<-!is.na(py$unselected_t)
stopifnot(all(sy|sn),all(py$selected_t[sy]%in%fits),all(py$unselected_t[sn]%in%fits))
for(t in tt){
   v<-exp((1-t)*La+t*Lb);F<-v/rowSums(v)
   D<-cbind(C,F[,-1,drop=FALSE]);qq<-qr(D);stopifnot(qq$rank==ncol(D),n-qq$rank==df)
   Q<-qr.Q(qq);lev<-rowSums(Q*Q)
   a<-qr.coef(qq,diag(n))[2,];beta<-qr.coef(qq,Y)[2,]
   se<-sqrt(colSums((qr.resid(qq,Y)*(a/(1-lev)))^2));stopifnot(min(se)>0,max(lev)<1)
   stat<-abs(beta/se);q<-p.adjust(2*pt(-stat,df),"BH");call<-q<=.05
   if(t%in%gr){j<-which(gr==t);stopifnot(all(call==grid[j,]))}
   if(t%in%fits){yes<-yes|call;no<-no|!call}
   left<-which(sy & abs(py$selected_t-t)<1e-13);right<-which(sn & abs(py$unselected_t-t)<1e-13)
   stopifnot(all(call[left]),all(!call[right]));labels<-labels+length(left)+length(right)
   for(j in which(tab$left<=t & t<=tab$right)){
       stopifnot(!any(must[j,]&!call),!any(!may[j,]&call))
       err<-max(0,low[j,]-stat[sel],stat[sel]-high[j,]);violation<-max(err,violation);stopifnot(err<1e-9)
       seen[j]<-seen[j]+1L;boundchecks<-boundchecks+m;statchecks<-statchecks+length(sel)
   }
   if(t==0||t==1){
       pref<-if(t==0)"tmm" else "mrn"
       dd<-c(max(abs(beta-orig[[paste0(pref,"_beta")]])),max(abs(se-orig[[paste0(pref,"_se")]])),
             max(abs(q-orig[[paste0(pref,"_q")]])));maxend<-pmax(maxend,dd)
       stopifnot(all(call==(if(t==0)py$endpoint_A else py$endpoint_B)),max(maxend)<1e-9)
   }
}
checksel<-colSums(must)==k;checkno<-colSums(may)==0;switch<-yes&no
stopifnot(all(seen>0),labels==sum(sy)+sum(sn),all(checksel==(py$class=="always_selected")),
          all(checkno==(py$class=="never_selected")),all(switch==(py$class=="witnessed")))
jointstable<-(checksel & lin$class=="always_selected")|(checkno & lin$class=="never_selected")
jointswitch<-switch | lin$class=="witnessed"
stopifnot(!any(jointstable&jointswitch),all(jointstable==(joint$two_paths=="stable_on_both")),
          all(jointswitch==(joint$two_paths=="witnessed_on_either")))
result<-data.frame(positions=length(tt),leaf_count=k,point_gene_decisions=length(tt)*m,
   leaf_decision_enclosures=boundchecks,probe_statistic_enclosures=statchecks,witness_labels=labels,
   maximum_probe_violation=violation,max_endpoint_beta_error=maxend[1],max_endpoint_se_error=maxend[2],
   max_endpoint_q_error=maxend[3],stable_on_both=sum(jointstable),switching_on_either=sum(jointswitch),
   joint_unresolved=sum(!jointstable & !jointswitch))
write.csv(result,file.path(out,"independent_R.csv"),row.names=FALSE)
print(result)
