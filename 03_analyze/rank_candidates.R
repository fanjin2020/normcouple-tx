stopifnot(as.character(getRversion())=="4.4.2")
argv<-commandArgs(TRUE); prep<-argv[1]; fit<-argv[2]; out<-argv[3]
dir.create(out,showWarnings=FALSE,recursive=TRUE)

get<-function(f)read.csv(f,check.names=FALSE)
g<-get(file.path(fit,"all59/genes.csv")); s<-get(file.path(prep,"all59/samples.csv"))
a<-get(file.path(prep,"all59/fractions_a.csv"))
stopifnot(identical(a$sample_id,s$sample_id),nrow(g)==14522,!anyDuplicated(g$gene))
df<-nrow(s)-qr(cbind(1,s$exposure,as.matrix(s[startsWith(names(s),"cov_")]),as.matrix(a[,2:(ncol(a)-1)])))$rank
p<-lapply(c(0,1),function(i)2*pt(-abs(g[[paste0("beta",i)]]/g[[paste0("se",i)]]),df))
q<-lapply(p,p.adjust,"BH")
stopifnot(max(abs(q[[1]]-g$q0),abs(q[[2]]-g$q1))<1e-8)
oa<-order(g$q0,p[[1]],g$gene,method="radix");ob<-order(pmax(g$q0,g$q1),pmax(p[[1]],p[[2]]),g$gene,method="radix")
move<-abs(g$beta1-g$beta0)/sqrt((g$se0^2+g$se1^2)/2);prec<-abs(log(g$se1/g$se0))
same<-sign(g$beta1)==sign(g$beta0)&g$beta0!=0
peer<-logical(nrow(g))
for(i in which((g$q0<=.05)!=(g$q1<=.05))){v<-p[[1]];v[i]<-p[[2]][i];peer[i]<-(p.adjust(v,"BH")[i]<=.05)!=(g$q1[i]<=.05)}
panels<-do.call(rbind,lapply(c(50,100,200),function(k){
   pool<-head(ob,2*k); h<-2*seq_along(pool)+rank(move[pool])+rank(prec[pool])
   cc<-pool[order(!same[pool],peer[pool],h,seq_along(pool),method="radix")]
   do.call(rbind,lapply(c("A","B","C"),function(rule){
     i<-head(switch(rule,A=oa,B=ob,C=cc),k)
     data.frame(k=k,rule=rule,rank=seq_len(k),gene=g$gene[i],direction=sign(g$beta0[i]))}))
}))
write.csv(panels,file.path(out,"locked_candidates.csv"),row.names=FALSE)
write.csv(data.frame(gene=g$gene,direction=sign(g$beta0),A=match(seq_len(nrow(g)),oa),B=match(seq_len(nrow(g)),ob),peers=peer,
                     standardized_shift=move,abs_log_se_ratio=prec),file.path(out,"discovery_scores.csv"),row.names=FALSE)
cat("Locked ranks before external results:",nrow(panels),"entries for 3 rules / 3 budgets; df",df,"\n")
