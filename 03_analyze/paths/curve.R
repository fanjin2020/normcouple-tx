# Full-family refits for Fig. 1B and Table S18A,D.
# Rscript curve.R cortex_benchmark_dir curve.csv also writes entrant_ranks.csv beside the curve.
stopifnot(as.character(getRversion()) == "4.4.2")
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
src <- args[1]
rd <- function(f) read.csv(file.path(src, f), check.names=FALSE, stringsAsFactors=FALSE)
s <- rd("samples.csv")
genes <- as.character(rd("genes.csv")$gene)
parts <- lapply(c("A.csv", "B.csv"), function(f) {
  p <- rd(file.path("LIBD", f))
  stopifnot(identical(p[[1]], s$sample_id))
  as.matrix(p[-1])
})
n <- nrow(s); m <- length(genes)
stopifnot(n == 288L, m == 16161L, !anyDuplicated(genes))
ord <- rev(seq_len(n))
y <- matrix(readBin(file.path(src, "y.bin"), double(), n*m, size=8, endian="little"), n, byrow=TRUE)[ord,]
s <- s[ord,]; a <- parts[[1]][ord,]; b <- parts[[2]][ord,]
base <- cbind(1, s$exposure, as.numeric(scale(s$age)), s$male)
j <- match("4201", genes)
stopifnot(!is.na(j))
fits <- lapply(0:100, function(k) {
  t <- k/100
  x <- cbind(base, ((1-t)*a+t*b)[,-1L])
  fit <- qr(x); Q <- qr.Q(fit); w <- qr.coef(fit, diag(n))[2,]
  df <- n-fit$rank; stopifnot(df == 278L)
  beta <- drop(crossprod(w,y))
  se <- sqrt(drop(crossprod((w/(1-rowSums(Q^2)))^2, (y-Q%*%crossprod(Q,y))^2)))
  p <- 2*pt(abs(beta/se), df, lower.tail=FALSE); q <- p.adjust(p, "BH")
  stopifnot(all(is.finite(q)))
  list(q=q, focal=data.frame(step=k, t=t, gene_id=genes[j], beta=beta[j], se=se[j], p=p[j], q=q[j]))
})
curve <- do.call(rbind, lapply(fits, function(z) z$focal))
qmat <- vapply(fits, function(z) z$q, numeric(m))
# Rank only genes excluded at both endpoints but selected on the interior grid.
idx <- which(qmat[,1] > 0.05 & qmat[,101] > 0.05 & rowSums(qmat[,2:100] <= 0.05) > 0L)
k <- apply(qmat[idx,,drop=FALSE], 1, which.min)
qmin <- qmat[cbind(idx,k)]
o <- order(qmin, as.integer(genes[idx]))
ranked <- data.frame(rank=seq_along(idx), gene_id=genes[idx[o]], min_q=qmin[o],
                     first_min_t=(k[o]-1L)/100, tmm_q=qmat[idx[o],1],
                     mrn_q=qmat[idx[o],101], selected_points=rowSums(qmat[idx[o],,drop=FALSE] <= 0.05))
write.csv(ranked, file.path(dirname(args[2]), "entrant_ranks.csv"), row.names=FALSE)
write.csv(curve, args[2], row.names=FALSE)
