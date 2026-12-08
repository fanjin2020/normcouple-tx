# Fixed study analyses. All ranks, BH families and resampling units are explicit.
csv <- function(root, file) read.csv(file.path(root, file), stringsAsFactors=FALSE)
save_csv <- function(out, file, x) write.csv(x, file.path(out,file), row.names=FALSE, na="")
dirs <- c("Astro","Micro")
probes <- c("baseline","measured_test")
refs <- c("LIBD","SEAAD")
eq <- function(x,y,tol=1e-9) isTRUE(all.equal(unname(x),unname(y),tolerance=tol,check.attributes=FALSE))
bind <- function(x) do.call(rbind,x)

scenarios <- function(root,out) {
  metrics <- c("common_axis_error_norm","rmse","fdp")
  methods <- list(alignment=c("count_broad","count_fixed"),exclusion=c("tmm","mrn","complete"))
  matrices <- points <- list()
  for (bench in names(methods)) {
    x <- csv(root,sprintf("%s/donors.csv",bench))
    x <- subset(x,outcome=="null" & probe %in% probes)
    for (method in methods[[bench]]) for (dir in dirs) {
      states <- lapply(probes,function(s) {
        y <- x[x$method==method & x$direction==dir & x$probe==s,]
        stopifnot(nrow(y)==12L,!anyDuplicated(y$donor))
        m <- as.matrix(y[order(y$donor),metrics]); rownames(m)<-sort(y$donor)
        stopifnot(all(is.finite(m)),all(m>=0),all(m[,3]<=1)); m
      })
      labels <- probes
      if (method %in% c("count_fixed","mrn","complete")) {
        stopifnot(identical(rownames(states[[1]]),rownames(states[[2]])),
                  eq(states[[1]],states[[2]],1e-12))
        states <- states[1]; labels <- "both"
      }
      for (i in seq_along(states)) {
        m <- states[[i]]; mu <- colMeans(m); ci <- qt(.975,11)*sd(m[,3])/sqrt(12)
        matrices[[length(matrices)+1L]] <- m
        points[[length(points)+1L]] <- data.frame(benchmark=bench,direction=dir,method=method,
          probe=labels[i],donors=12,axis_norm=mu[1],rmse=mu[2],fdr=mu[3],
          fdr_lo=mu[3]-ci,fdr_hi=mu[3]+ci,row.names=NULL)
      }
    }
  }
  f <- bind(points)
  stopifnot(nrow(f)==14L, all(vapply(matrices,function(m)
    identical(rownames(m),rownames(matrices[[1]])),logical(1))))
  oracle <- lapply(names(methods),function(b) {
    x <- csv(root,paste0(b,"/donors.csv"))
    bind(lapply(dirs,function(d) {
      y <- x[x$method=="oracle" & x$direction==d & x$outcome=="null" & x$probe=="truth",]
      stopifnot(nrow(y)==12L,!anyDuplicated(y$donor),all(y$rmse==0))
      v<-mean(y$fdp);w<-qt(.975,nrow(y)-1)*sd(y$fdp)/sqrt(nrow(y))
      data.frame(benchmark=b,direction=d,method="oracle",probe="both",donors=nrow(y),axis_norm=0,rmse=mean(y$rmse),fdr=v,fdr_lo=v-w,fdr_hi=v+w)
    }))
  })
  save_csv(out,"scenario_points.csv",rbind(f,bind(oracle)))
  # The same resampled donors and the same scenario set are used for BOTH correlations.
  set.seed(20261202)
  W <- t(rmultinom(5000,12,rep(1/12,12)))/12
  means <- lapply(seq_len(3),function(j) W %*% vapply(matrices,function(m)m[,j],numeric(12)))
  rho <- function(x,y) cor(round(x,12),round(y,12),method="spearman")
  scopes <- list(all=seq_len(nrow(f)),alignment=which(f$benchmark=="alignment"),
                 exclusion=which(f$benchmark=="exclusion"),Astro=which(f$direction=="Astro"),
                 Micro=which(f$direction=="Micro"))
  rows <- lapply(names(scopes),function(k){
    j <- scopes[[k]]
    r <- c(rho(f$axis_norm[j],f$fdr[j]),rho(f$rmse[j],f$fdr[j]))
    b <- vapply(seq_len(nrow(W)),function(i)c(rho(means[[1]][i,j],means[[3]][i,j]),
                       rho(means[[2]][i,j],means[[3]][i,j])),numeric(2))
    vals <- rbind(b,b[1,]-b[2,]); stopifnot(all(is.finite(vals)))
    data.frame(scope=k,n_settings=length(j),metric=c("axis_fdr","rmse_fdr","difference"),
               estimate=c(r,r[1]-r[2]),lo=apply(vals,1,quantile,.025),hi=apply(vals,1,quantile,.975))
  })
  save_csv(out,"scenario_correlations.csv",bind(rows))
}

a<-commandArgs(TRUE);stopifnot(length(a)==1L,as.character(getRversion())=="4.4.2");scenarios(a[1],a[1])
al<-csv(a[1],"alignment/summary.csv");ap<-csv(a[1],"alignment/paired.csv")
ex<-csv(a[1],"exclusion/summary.csv")
stats<-c(rmse="RNA-fraction RMSE",common_axis_error_norm="Common exposure-axis error norm",delta_norm="Fitted-model partial projection norm",fdp="Global-null FDR (%)",power="Sparse-effect power (%)")
t28<-t30<-list()
for(d in dirs){
  for(k in names(stats)){
    o<-if(k=="power")"sparse" else "null"; f<-if(k%in%c("fdp","power"))100 else 1
    sub<-function(x)x[x$direction==d & x$probe=="measured_test" & x$outcome==o & x$metric==k,]
    u<-sub(al);v<-sub(ap);stopifnot(nrow(u)==2L,nrow(v)==1L)
    t28[[length(t28)+1L]]<-data.frame(direction=d,stat=k,metric=unname(stats[k]),broad=f*u$mean[u$method=="count_broad"],fixed=f*u$mean[u$method=="count_fixed"],delta=f*v$mean,lo=f*v$donor_low,hi=f*v$donor_high)
  }
  for(m in c("tmm","complete","mrn")){
    val<-function(o,k){v<-ex$mean[ex$direction==d & ex$probe=="measured_test" & ex$outcome==o & ex$metric==k & ex$method==m];stopifnot(length(v)==1L);v}
    t30[[length(t30)+1L]]<-data.frame(direction=d,method=m,fdr=100*val("null","fdp"),power=100*val("sparse","power"),null_crossings=val("null","crossings"),sparse_crossings=val("sparse","crossings"))
  }
}
save_csv(a[1],"TableS28.csv",bind(t28));save_csv(a[1],"TableS30.csv",bind(t30))
