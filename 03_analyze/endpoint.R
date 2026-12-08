# Measured external cohort: one fixed response, two supplied composition workflows.
external_audit <- function(input, out, kernel) {
  source(kernel, local=environment())
  tab <- function(name) read.csv(file.path(input,name), check.names=FALSE, colClasses="character",
                                  na.strings=c("","NA"), strip.white=FALSE)
  matrix_from <- function(name,id) {
    t <- tab(name)
    stopifnot(identical(names(t)[1],id),valid_ids(names(t)),valid_ids(t[[1]]),ncol(t)>1)
    m <- as.matrix(t[-1]); storage.mode(m) <- "double"; rownames(m) <- t[[1]]
    stopifnot(all(is.finite(m)))
    m
  }
  m <- tab("samples.csv")
  id <- m$sample_id; stopifnot(valid_ids(id),valid_ids(m$donor_id),valid_ids(names(m)))
  stopifnot(all(c("sample_id","donor_id","exposure") %in% names(m)))
  x <- setNames(as.numeric(m$exposure),id); stopifnot(setequal(x,c(0,1)))
  cn <- grep("^cov_",names(m),value=TRUE)
  C <- matrix(numeric(0),length(id),0,dimnames=list(id,NULL))
  if(length(cn)) { C<-as.matrix(m[cn]); storage.mode(C)<-"double"; rownames(C)<-id }
  stopifnot(all(is.finite(C)))
  p <- matrix_from("fractions_a.csv","sample_id")
  q <- matrix_from("fractions_b.csv","sample_id")
  Y <- t(matrix_from("expression.csv.gz","gene_id"))
  for(a in list(p,q,Y)) stopifnot(setequal(rownames(a),id))
  stopifnot(setequal(colnames(p),colnames(q)),ncol(p)>=2)
  p<-p[id,,drop=FALSE]; q<-q[id,colnames(p),drop=FALSE]; Y<-Y[id,,drop=FALSE]
  for(a in list(p,q)) stopifnot(min(a)>=0,max(abs(rowSums(a)-1))<1e-6)
  design<-cbind(matrix(1,length(id),1),C)
  stopifnot(qr(design)$rank==ncol(design))
  z<-qr.resid(qr(design),x); stopifnot(sum(z^2)>1e-10*length(id))
  shift<-drop(crossprod(z,q-p))/sum(z^2)
  result<-probe(Y,x,p,q,C)
  v<-result$records
  stopifnot(all(result$reason=="estimable"),any(v$status!="unavailable"))
  write.csv(v,file.path(out,"genes.csv"),row.names=FALSE)
  write.csv(data.frame(cell=colnames(p),delta=as.numeric(shift)),
            file.path(out,"exposure_projection.csv"),row.names=FALSE)
  hybrid<-result$df[1]==result$df[2]
  if(hybrid) write.csv(recombine(result),file.path(out,"four_arms.csv"),row.names=FALSE)
  write.csv(data.frame(donors=length(id),family=ncol(Y),df_a=result$df[1],df_b=result$df[2],
    available_a=sum(is.finite(v$q0)),available_b=sum(is.finite(v$q1)),
    gains=sum(v$status=="gain"),losses=sum(v$status=="loss"),unavailable=sum(v$status=="unavailable"),
    discoveries_a=sum(v$q0<=.05,na.rm=TRUE),discoveries_b=sum(v$q1<=.05,na.rm=TRUE),
    aligned_norm=sqrt(sum(shift^2)),four_arms=if(hybrid)"common_df" else "omitted_unequal_df"),
    file.path(out,"summary.csv"),row.names=FALSE)
}


a<-commandArgs(TRUE); stopifnot(length(a)==3L);external_audit(a[1],a[2],a[3])
