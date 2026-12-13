# Independent panel check: full-family BH and the two focal substitutions.
options(warn=2)
a <- commandArgs(TRUE)
d <- a[1]; figs <- a[2]
readin <- function(name)read.csv(file.path(d,name),check.names=FALSE,stringsAsFactors=FALSE)
g <- readin('genes.csv')
s <- readin('samples.csv')
A <- readin('LIBD/A.csv')
B <- readin('LIBD/B.csv')
z <- read.csv(file.path(figs,'example.csv'))
n <- nrow(s); m <- nrow(g)
stopifnot(n==288,m==16161,sum(s$exposure)==218,sum(1-s$exposure)==70,
          !anyDuplicated(s$subject),!anyDuplicated(g$gene),identical(A$sample_id,s$sample_id),identical(B$sample_id,s$sample_id))
Y <- matrix(readBin(file.path(d,'y.bin'),what='double',n=n*m,size=8,endian='little'),nrow=n,byrow=TRUE)
target <- match(c(3735,64145,7171),g$gene)
stopifnot(!anyNA(target),nrow(z)==155)
previous <- NULL
flips <- 0; worst <- 0
for (i in seq_len(nrow(z))) {
    t <- z$t[i]
    Z <- (1-t)*as.matrix(A[,3:8])+t*as.matrix(B[,3:8])
    # An intercept makes either dropped cell class equivalent.
    X <- cbind(1,s$exposure,scale(s$age),s$male,Z)
    stopifnot(ncol(X)==10)
    U <- solve(crossprod(X),t(X))
    coef <- U %*% Y
    h <- rowSums(t(U)*X)
    err <- Y-X %*% coef
    se <- sqrt(colSums((err*(U[2,]/(1-h)))^2))
    p <- 2*pt(-abs(coef[2,]/se),df=n-ncol(X))
    keep <- p.adjust(p,method='BH')<=0.05
    worst <- max(worst,abs(p[target]-unlist(z[i,c('p3735','p64145','p7171')])))
    stopifnot(sum(keep)==z$rank[i],all(keep[target]==z$selected[i]))
    if (!is.null(previous) && any(keep!=previous)) {
        flips <- flips+1
        stopifnot(setequal(which(keep!=previous),target))
        ix <- target[flips]
        test <- lastp
        test[ix] <- p[ix]
        stopifnot(all((p.adjust(test,'BH')<=.05)==keep))
        test <- p
        test[ix] <- lastp[ix]
        stopifnot(all((p.adjust(test,'BH')<=.05)==previous))
        cat('trigger',g$gene[ix],z$mark[i],format(t,digits=13),sum(previous),sum(keep),'\n')
    }
    if (i==1) first <- keep
    lastp <- p
    previous <- keep
}
stopifnot(flips==2,all(first==keep),worst<1e-10)
cat('Independent fits',i,'max p error',worst,'\n')
write.csv(data.frame(fits=i,n=n,family=m,changes=flips,maxabs=worst),a[3],row.names=FALSE)

