valid_ids <- function(s) !is.null(s) && length(s)>0L && !anyNA(s) && all(nzchar(s)) && !anyDuplicated(s)
nmatrix <- function(a,id,tag) {
  a<-as.matrix(a)
  if(!is.numeric(a)||any(!is.finite(a))||!identical(rownames(a),id)) stop("Invalid/misaligned ",tag)
  a
}
planned_q <- function(p) {
  q<-p.adjust(ifelse(is.finite(p),p,1),"BH");q[!is.finite(p)]<-NA_real_;q
}
space <- function(A) {
  s<-svd(A,nu=min(dim(A)),nv=0)
  s$u[,s$d>max(1e-12,max(s$d)*1e-10),drop=FALSE]
}
one_fit <- function(Y,x,P,C) {
  n<-nrow(Y);g<-ncol(Y)
  fail<-function(r,why)list(beta=rep(NA_real_,g),se=rep(NA_real_,g),q=rep(NA_real_,g),
    df=n-r-1L,rank=r,w=setNames(rep(NA_real_,n),rownames(Y)),reason=why)
  Q<-space(cbind(1,C,P));r<-ncol(Q);df<-n-r-1L
  z<-as.vector(x-Q%*%crossprod(Q,x));ss<-sum(z*z)
  if(df<2L||ss<=max(1e-12,sum((x-mean(x))^2)*1e-10))return(fail(r,"exposure_or_df"))
  w<-z/ss;h<-rowSums(Q^2)+z*z/ss
  if(any(h>=1-1e-9))return(fail(r,"extreme_leverage"))
  b<-as.vector(crossprod(w,Y));e<-Y-Q%*%crossprod(Q,Y)-z%o%b
  se<-sqrt(colSums((e*(w/(1-h)))^2))
  ok<-is.finite(se)&se>1e-12
  p<-rep(NA_real_,g);p[ok]<-2*pt(-abs(b[ok]/se[ok]),df)
  list(beta=b,se=ifelse(ok,se,NA_real_),q=planned_q(p),df=df,rank=r,w=setNames(w,rownames(Y)),reason="estimable")
}
probe <- function(y,exposure,nuisance0,nuisance1,covariates=NULL,alpha=.05) {
  Y<-as.matrix(y);id<-rownames(Y);genes<-colnames(Y)
  if(!valid_ids(id)||!valid_ids(genes)||!is.numeric(Y)||any(!is.finite(Y))||
     !is.numeric(exposure)||!identical(names(exposure),id)||any(!is.finite(exposure))||
     length(alpha)!=1L||!is.finite(alpha)||alpha<=0||alpha>=1)stop("Invalid outcomes, named exposure or threshold")
  C<-if(is.null(covariates))matrix(numeric(0),length(id),0L) else nmatrix(covariates,id,"covariates")
  a<-one_fit(Y,exposure,nmatrix(nuisance0,id,"baseline design"),C)
  b<-one_fit(Y,exposure,nmatrix(nuisance1,id,"alternative design"),C)
  delta<-b$beta-a$beta
  if(all(is.finite(c(a$w,b$w))) && !isTRUE(all.equal(as.numeric(crossprod(b$w-a$w,Y)),delta,tolerance=1e-8)))stop("Fixed-response identity failed")
  ok<-is.finite(a$q)&is.finite(b$q);h0<-a$q<=alpha;h1<-b$q<=alpha
  status<-ifelse(!ok,"unavailable",ifelse(h0==h1,"unchanged",ifelse(h1,"gain","loss")))
  list(records=data.frame(gene=genes,beta0=a$beta,se0=a$se,q0=a$q,beta1=b$beta,se1=b$se,q1=b$q,delta=delta,se_ratio=b$se/a$se,status=status),
       weights=cbind(baseline=a$w,alternative=b$w),rank=c(a$rank,b$rank),df=c(a$df,b$df),reason=c(a$reason,b$reason),alpha=alpha)
}
recombine <- function(result) {
  z<-result$records;df<-result$df;alpha<-result$alpha
  if(!is.data.frame(z)||!valid_ids(z$gene)||length(df)!=2L||df[1]!=df[2]||df[1]<1L)stop("Recombination requires a complete planned family with common positive residual df")
  q<-function(b,s){p<-2*pt(-abs(b/s),df[1]);p[!is.finite(s)|s<=0|!is.finite(b)]<-NA_real_;planned_q(p)}
  Q<-cbind(base=q(z$beta0,z$se0),beta_only=q(z$beta1,z$se0),se_only=q(z$beta0,z$se1),both=q(z$beta1,z$se1))
  if(!isTRUE(all.equal(unname(Q[,1]),unname(z$q0),tolerance=1e-7))||!isTRUE(all.equal(unname(Q[,4]),unname(z$q1),tolerance=1e-7)))stop("Endpoints disagree. Do not apply fixed-df recombination to moderated t tests.")
  on<-Q<=alpha;ok<-rowSums(is.finite(Q))==4
  d<-ifelse(!ok,"unavailable",ifelse(on[,1]==on[,4],"unchanged",ifelse(on[,4],"gain","loss")))
  a<-on[,2]!=on[,1];b<-on[,3]!=on[,1]
  kind<-ifelse(d%in%c("unchanged","unavailable"),d,ifelse(a&b,"either_alone",ifelse(a,"beta_only",ifelse(b,"se_only","only_jointly"))))
  data.frame(gene=z$gene,Q,direction=d,class=kind)
}
fragility <- function(result,composition0,loadings) {
  W<-result$weights;id<-rownames(W);P<-nmatrix(composition0,id,"baseline coordinates")
  L<-as.matrix(loadings)
  if(!valid_ids(colnames(P))||!identical(colnames(P),rownames(L))||
     !identical(colnames(L),result$records$gene)||!is.numeric(L)||any(!is.finite(L)))stop("Loadings must match the named coordinate basis and target genes")
  # Coefficients should be estimated from independent data, or the training fold only.
  A<-as.vector(crossprod(W[,2]-W[,1],P)%*%L);se<-result$records$se0
  data.frame(gene=result$records$gene,signed_proxy=A,absolute_standardized=abs(A)/se)
}
