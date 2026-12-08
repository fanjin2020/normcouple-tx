t2 <- function(beta, se, df) 2 * pt(-abs(beta / se), df)
qbh <- function(p) p.adjust(p, method = "BH")

assert_close <- function(x, y, tol) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            max(abs(x - y)) <= tol)
}

design <- function(x, cov, fractions) {
  cbind(intercept = 1, target = x, cov[, -1, drop = FALSE],
        fractions[, -ncol(fractions), drop = FALSE])
}

prep_fit <- function(X, target = 2L) {
  d <- qr(X)
  stopifnot(d$rank == ncol(X), nrow(X) > ncol(X))
  Q <- qr.Q(d)
  h <- rowSums(Q^2)
  z <- qr.resid(qr(X[, -target, drop = FALSE]), X[, target])
  stopifnot(max(h) < 1 - 1e-8, sum(z^2) > 1e-12)
  list(Q = Q, w = drop(z / sum(z^2)), h = h, df = nrow(X) - ncol(X))
}

fit_many <- function(f, Y, hc3 = TRUE) {
  E <- Y - f$Q %*% crossprod(f$Q, Y)
  b <- drop(crossprod(f$w, Y))
  s <- if (hc3) sqrt(drop(crossprod((f$w / (1 - f$h))^2, E^2))) else
    sqrt(sum(f$w^2) * colSums(E^2) / f$df)
  stopifnot(all(is.finite(s) & s > 0), all(is.finite(b)))
  list(beta = b, se = s, p = t2(b, s, f$df), df = f$df)
}

gate <- function(p, alpha = .05) {
  m <- length(p); k <- seq_len(m); c <- alpha * k / m
  i <- order(p); s <- p[i]
  fixed <- max(c(0, k[s <= c]))
  prefix <- cummax(ifelse(c(0, head(s, -1)) <= c, k, 0))
  out <- numeric(m)
  out[i] <- c[pmax(fixed, prefix)]
  out
}
