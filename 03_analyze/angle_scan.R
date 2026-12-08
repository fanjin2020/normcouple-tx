# Five fixed orientations at equal RNA-fraction RMSE; same simulated response in each arm.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L,as.character(getRversion())=="4.4.2")
source(args[3])
RNGkind("Mersenne-Twister","Inversion","Rejection")
input <- args[1]; out <- args[2]
rd <- function(name)read.csv(file.path(input,name),check.names=FALSE)
save_tbl <- function(x,name)write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE,na="")
s <- rd("samples.csv")
p <- rd("fractions_a.csv")
stopifnot(nrow(s)==47L,sum(s$exposure)==18,identical(p$sample_id,s$sample_id),!"SLE_21"%in%s$sample_id)
P <- as.matrix(p[-1])
X0 <- cbind(1,s$exposure,s$cov_age,s$cov_sex_male,P[,-ncol(P)])
C <- X0[,c(1,3,4)]
z <- qr.resid(qr(C),s$exposure)
set.seed(504021L)
u <- qr.resid(qr(X0),rnorm(nrow(P))); u<-u/sqrt(sum(u^2))
eta <- as.numeric(colnames(P)=="Neutrophils")-as.numeric(colnames(P)=="CD4")
eta <- eta/sqrt(sum(eta^2))
angles<-c(0,22.5,45,67.5,90)
doses<-c(.05,.10,.25)
rotation<-lapply(angles,function(a)outer(cos(a*pi/180)*z/sqrt(sum(z^2))+sin(a*pi/180)*u,eta))
limit<-min(vapply(rotation,function(q)min(P[q!=0]/abs(q[q!=0])),numeric(1)))
cat("Shared feasible amplitude:",limit,"\n")
stopifnot(is.finite(limit),limit>0)
fit<-list(baseline=prep_fit(X0))
meta<-list(data.frame(arm="baseline",dose=0,angle="",sign=0,rmse=0,aligned_norm=0))
matrix_rows<-list(data.frame(arm="baseline",row=seq_len(nrow(P)),X0,P,check.names=FALSE))
for(a in seq_along(angles)) for(d in doses) for(sign in c(-1,1)) {
  delta<-sign*d*limit*rotation[[a]]
  Q<-P+delta
  X<-cbind(X0[,1:4],Q[,-ncol(Q)])
  key<-sprintf("angle%04.1f_dose%.2f_%+d",angles[a],d,sign)
  axis<-sqrt(sum((drop(crossprod(z,delta))/sum(z^2))^2))
  stopifnot(min(Q)>=0,max(abs(rowSums(Q)-1))<1e-10,
            abs(sqrt(sum(delta^2))-d*limit)<1e-12,
            abs(axis-d*limit*cos(angles[a]*pi/180)/sqrt(sum(z^2)))<1e-12)
  fit[[key]]<-prep_fit(X)
  meta[[length(meta)+1L]]<-data.frame(arm=key,dose=d,angle=as.character(angles[a]),sign=sign,
                                      rmse=sqrt(mean(delta^2)),aligned_norm=axis)
  matrix_rows[[length(matrix_rows)+1L]]<-data.frame(arm=key,row=seq_len(nrow(P)),X,Q,check.names=FALSE)
}
meta<-do.call(rbind,meta)
B<-500L; m<-240L; n<-nrow(P)
set.seed(842153L)
loading<-matrix(rnorm((ncol(P)-1L)*m,sd=4),ncol(P)-1L,m)
nulls<-sparse<-list()
witness_y<-witness_fit<-list()
for(scenario in c("null","sparse")) {
  beta<-if(scenario=="null")rep(0,m) else c(rep(.45,24),rep(-.45,24),rep(0,m-48L))
  mu<-X0%*%rbind(0,beta,0,0,loading)
  set.seed(701030L)
  fdr<-tp<-matrix(NA_real_,B,length(fit),dimnames=list(NULL,names(fit)))
  pred_bias<-vapply(fit,function(f)mean(abs((drop(crossprod(f$w,mu))-beta)[beta==0])),numeric(1))
  for(i in seq_len(B)) {
    Y<-mu+matrix(rnorm(n*m,sd=.40),n,m)
    for(j in seq_along(fit)) {
      f<-fit_many(fit[[j]],Y,hc3=FALSE)
      q<-qbh(f$p)<=.05
      fdr[i,j]<-sum(q&beta==0)/max(1,sum(q))
      tp[i,j]<-sum(q&beta!=0)
      if(i%in%c(1L,500L)) {
        g<-c(1:4,49:52)
        witness_fit[[length(witness_fit)+1L]]<-data.frame(scenario=scenario,rep=i,arm=names(fit)[j],
            gene=g,beta=f$beta[g],se=f$se[g],p=f$p[g])
      }
    }
    if(i%in%c(1L,500L)) witness_y[[length(witness_y)+1L]]<-data.frame(scenario=scenario,rep=i,
         gene=rep(c(1:4,49:52),each=n),row=rep(seq_len(n),8),y=as.vector(Y[,c(1:4,49:52)]))
  }
  if(scenario=="null") nulls<-list(fdr=fdr,tp=tp,pred_bias=pred_bias) else
    sparse<-list(fdr=fdr,tp=tp,pred_bias=pred_bias)
}
sumrows<-rep_rows<-list()
for (truth in c("null","sparse")) {
  val<-if(truth=="null")nulls else sparse
  for(a in c("baseline",as.character(angles))) for(d in if(a=="baseline")0 else doses) {
    take<-if(a=="baseline")1L else which(meta$dose==d&meta$angle==a)
    stopifnot(length(take)==if(a=="baseline")1L else 2L)
    f<-rowMeans(val$fdr[,take,drop=FALSE]); p<-rowMeans(val$tp[,take,drop=FALSE])/48
    f_se<-sd(f)/sqrt(B)
    sumrows[[length(sumrows)+1L]]<-data.frame(scenario=truth,dose=d,angle=if(a=="baseline")"" else a,
         rmse=mean(meta$rmse[take]),aligned_norm=mean(meta$aligned_norm[take]),fdr=mean(f),
         fdr_mcse=f_se,power=if(truth=="sparse")mean(p) else NA_real_,
         expected_abs_null_bias=mean(val$pred_bias[take]),replicates=B)
    rep_rows[[length(rep_rows)+1L]]<-data.frame(scenario=truth,dose=d,angle=if(a=="baseline")"" else a,
                                          replicate=seq_len(B),fdp=f,power=if(truth=="sparse")p else NA_real_)
  }
}
save_tbl(do.call(rbind,sumrows),"angle_summary")
save_tbl(do.call(rbind,rep_rows),"angle_replicates")
save_tbl(meta,"angle_geometry")
mx<-do.call(rbind,matrix_rows)
names(mx)<-c("arm","row",paste0("x",seq_len(ncol(X0))),paste0("p",seq_len(ncol(P))))
save_tbl(mx,"angle_designs")
save_tbl(do.call(rbind,witness_fit),"angle_fit_fixtures")
save_tbl(do.call(rbind,witness_y),"angle_y_fixtures")
