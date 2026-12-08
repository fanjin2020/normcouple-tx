# Full-family refits for Figure 2A. Usage: Rscript curve.R cortex_benchmark_dir output.csv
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
curve <- do.call(rbind, lapply(0:100, function(k) {
  t <- k/100
  x <- cbind(base, ((1-t)*a+t*b)[,-1L])
  fit <- qr(x); Q <- qr.Q(fit); w <- qr.coef(fit, diag(n))[2,]
  df <- n-fit$rank; stopifnot(df == 278L)
  beta <- drop(crossprod(w,y))
  se <- sqrt(drop(crossprod((w/(1-rowSums(Q^2)))^2, (y-Q%*%crossprod(Q,y))^2)))
  p <- 2*pt(abs(beta/se), df, lower.tail=FALSE); q <- p.adjust(p, "BH")
  stopifnot(all(is.finite(q)))
  data.frame(step=k, t=t, gene_id=genes[j], beta=beta[j], se=se[j], p=p[j], q=q[j])
}))
write.csv(curve, args[2], row.names=FALSE)
