clinical_voom <- function(z) {
  stopifnot(requireNamespace("limma",quietly=TRUE),
    all(c("counts","sample_info","fractions_tmm","fractions_mrn","test_genes") %in% names(z)))
  counts<-as.matrix(z$counts); m<-z$sample_info; p0<-as.matrix(z$fractions_tmm); p1<-as.matrix(z$fractions_mrn)
  genes<-as.character(z$test_genes); ids<-colnames(counts)
  if (!all(c("sample_id","exposure","effective_library") %in% names(m)) ||
      is.null(ids) || is.null(rownames(counts)) || anyDuplicated(ids) || anyDuplicated(rownames(counts)) ||
      !identical(ids,as.character(m$sample_id)) || !identical(rownames(p0),ids) ||
      !identical(rownames(p1),ids) || is.null(colnames(p0)) || anyDuplicated(colnames(p0)) ||
      !identical(colnames(p0),colnames(p1)) || ncol(p0)<2L || anyDuplicated(genes) || !length(genes) ||
      any(!genes %in% rownames(counts))) stop("Mismatched sample, cell-type or gene IDs; no silent intersections.")
  stopifnot(is.numeric(counts),all(is.finite(counts)),all(counts>=0 & counts==floor(counts)),all(colSums(counts)>0),
            is.numeric(m$effective_library), all(is.finite(m$effective_library) & m$effective_library>0),
            is.numeric(m$exposure),setequal(m$exposure,0:1))
  for (p in list(p0,p1)) if(any(!is.finite(p)) || any(p<0) || max(abs(rowSums(p)-1))>1e-5)
    stop("Expected complete nonnegative, unit-sum composition inputs (same units and cell classes).")
  cn<-grep("^cov_",names(m),value=TRUE)
  if (any(!vapply(m[cn],is.numeric,logical(1)))) stop("Dummy-code categorical covariates identically before analysis.")
  base<-cbind(intercept=1,exposure=m$exposure)
  if (length(cn)) base<-cbind(base,as.matrix(m[cn]))
  full<-function(p)cbind(base,p[,-ncol(p),drop=FALSE])
  for (X in list(base,full(p0),full(p1))) if(any(!is.finite(X)) || qr(X)$rank!=ncol(X) || nrow(X)-ncol(X)<2)
    stop("Non-estimable design.")
  # Freeze voom ONCE, using the common clinical design and the study's common TMM effective library.
  v<-limma::voom(counts,design=base,lib.size=m$effective_library,normalize.method="none",plot=FALSE)
  fit<-function(P) {
    x<-full(P); ff<-limma::eBayes(limma::lmFit(v,x))
    j<-match(genes,rownames(ff$coefficients))
    b<-ff$coefficients[j,2]; se<-ff$stdev.unscaled[j,2]*sqrt(ff$s2.post[j]); pv<-ff$p.value[j,2]
    ok<-is.finite(b) & is.finite(se) & se>0 & is.finite(pv)
    q<-p.adjust(ifelse(ok,pv,1),"BH");q[!ok]<-NA_real_
    data.frame(beta=b,se=se,p=pv,q=q,df=rep_len(ff$df.total,nrow(ff$coefficients))[j],available=ok,hit=ok & q<=.05)
  }
  a<-fit(p0); b<-fit(p1); both<-a$available & b$available
  # Don't silently relabel hypotheses unavailable in one arm as gained/lost.
  g<-both & !a$hit & b$hit; l<-both & a$hit & !b$hit
  list(summary=data.frame(samples=nrow(m),background=nrow(counts),family=length(genes),matched=sum(both),
          unavailable_tmm=sum(!a$available),unavailable_mrn=sum(!b$available),tmm=sum(a$hit),mrn=sum(b$hit),
          gains=sum(g),losses=sum(l),crossings=sum(g|l),
          median_abs_beta_change=if(any(both))median(abs(b$beta[both]-a$beta[both])) else NA_real_,
          median_se_ratio=if(any(both))median(b$se[both]/a$se[both]) else NA_real_),
       records=data.frame(gene=genes,tmm=a,mrn=b,change=ifelse(!both,"unavailable",
          ifelse(g,"gain",ifelse(l,"loss","unchanged")))))
}
