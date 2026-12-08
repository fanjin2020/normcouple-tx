source("geometry.R")
a<-commandArgs(TRUE);input<-a[1];out<-a[2]
RNGkind("Mersenne-Twister","Inversion","Rejection")
c<-list(save=function(x,name) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE,na=""))
read_blood <- function(c, set) {
  pre <- paste0("cohorts/measured_blood/prepared/", set, "/")
  s <- c$read(4, paste0(pre, "samples.csv"))
  fa <- c$read(4, paste0(pre, "fractions_a.csv"))
  fb <- c$read(4, paste0(pre, "fractions_b.csv"))
  y <- c$read(4, paste0(pre, "expression.csv.gz"))
  stopifnot(!anyDuplicated(s$donor_id), identical(s$sample_id, fa$sample_id),
            identical(s$sample_id, fb$sample_id), identical(s$sample_id, colnames(y)[-1]),
            identical(colnames(fa), colnames(fb)), !anyDuplicated(y[[1]]))
  a <- as.matrix(fa[-1]); b <- as.matrix(fb[-1])
  assert_close(rowSums(a), rep(1, nrow(a)), 1e-8)
  assert_close(rowSums(b), rep(1, nrow(b)), 1e-8)
  stopifnot(min(a, b) >= 0, all(s$exposure %in% 0:1))
  list(samples = s, gene = y[[1]], y = t(as.matrix(y[-1])), a = a, b = b,
       c = cbind(intercept = 1, as.matrix(s[grepl("^cov_", names(s))])))
}

c$read <- function(number, member) {
  stopifnot(number == 4L)
  read.csv(file.path(input,basename(member)),check.names=FALSE,stringsAsFactors=FALSE)
}
b <- read_blood(c, "shared_flowcell47")
stopifnot(nrow(b$samples)==47L, sum(b$samples$exposure)==18L, !"SLE_21"%in%b$samples$sample_id)
n <- nrow(b$samples); m <- 240L; B <- 500L
levels <- colnames(b$a)
eta <- rep(0, length(levels))
swap <- order(apply(rbind(b$a, b$b), 2, min), decreasing = TRUE)[1:2]
eta[swap] <- c(1, -1) / sqrt(2)
stopifnot(all(apply(rbind(b$a, b$b), 2, min)[swap] > 0))
set.seed(842153L)
loading <- matrix(rnorm((length(eta) - 1L) * m, sd = 4), length(eta) - 1L, m)
sparse <- c(rep(.45, 24), rep(-.45, 24), rep(0, m - 48L))
scale_noise <- .40
geom <- drows <- reps <- expected <- contrasts <- fxY <- fxfit <- list()
picked <- c(1:8, 49:56)

for (profile in c("TMM", "MRN")) for (mode in c("binary", "orthogonalized")) {
  P <- if (profile == "TMM") b$a else b$b
  gen <- paste(profile, mode, sep = "_")
  raw <- b$samples$exposure
  ar <- qr.resid(qr(b$c), raw)
  x <- raw
  if (mode == "orthogonalized") {
    z <- qr.resid(qr(cbind(b$c, P[, -ncol(P), drop = FALSE])), raw)
    x <- z * sqrt(sum(ar^2) / sum(z^2))
  }
  X <- design(x, b$c, P)
  f0 <- prep_fit(X)
  z <- qr.resid(qr(b$c), x)
  normz <- sqrt(sum(z^2))
  set.seed(504021L)
  u <- qr.resid(qr(X), rnorm(n))
  u <- u / sqrt(sum(u^2))
  aligned <- outer(z / normz, eta)
  orth <- outer(u, eta)
  feasible <- function(U) min(P[U != 0] / abs(U[U != 0]))
  limit <- min(feasible(aligned), feasible(orth))
  stopifnot(is.finite(limit), limit > 0)
  arms <- list(baseline = list(P = P, X = X, kind = "baseline", dose = 0, direction = 0))
  for (dose in c(.25, .75)) for (kind in c("aligned", "orth")) for (sgn in c(1L, -1L)) {
    dp <- sgn * limit * dose * if (kind == "aligned") aligned else orth
    PP <- P + dp
    stopifnot(min(PP) >= 0)
    arm <- paste(kind, if (sgn > 0) "plus" else "minus", if (dose == .25) "low" else "high", sep = "_")
    arms[[arm]] <- list(P = PP, X = design(x, b$c, PP),
                        kind = kind, dose = dose, direction = sgn)
  }
  # Exact predicted influence change: modifying the nuisance column space by a multiple of x.
  gamma_weight <- drop(X %*% solve(crossprod(X), c(rep(0, ncol(b$c) + 1L), head(eta, -1))))
  fitted <- lapply(arms, function(a) prep_fit(a$X))
  for (name in names(arms)) {
    a <- arms[[name]]
    dP <- a$P - P
    f <- fitted[[name]]
    eps <- a$direction * limit * a$dose
    if (a$kind == "aligned") {
      assert_close(f$w, f0$w - eps * gamma_weight / normz, 1e-9)
      assert_close(tcrossprod(f$Q), tcrossprod(f0$Q), 1e-9)
    } else if (a$kind == "orth") {
      stopifnot(max(abs(crossprod(X, dP))) < 1e-10)
      if (mode == "orthogonalized") assert_close(f$w, f0$w, 1e-9)
    }
    rmse <- sqrt(mean(dP^2))
    ax <- sqrt(sum((crossprod(z, dP) / sum(z^2))^2))
    stopifnot(abs(rmse - abs(eps)/sqrt(length(dP))) < 1e-12,
              abs(ax - if (a$kind == "aligned") abs(eps)/normz else 0) < 1e-12)
    geom[[length(geom) + 1L]] <- data.frame(geometry = gen, arm = name, type = a$kind,
                                           dose = a$dose, direction = a$direction, rmse = rmse,
                                           aligned_error = ax, feasible_norm = limit,
                                           swapped_classes = paste(levels[swap], collapse = "|"))
    frac <- a$P
    colnames(frac) <- paste0("fraction_", colnames(frac))
    drows[[length(drows) + 1L]] <- data.frame(geometry = gen, arm = name, sample_row = seq_len(n),
                                            a$X, frac, check.names = FALSE)
  }

  for (scenario in c("null", "sparse")) {
    delta <- if (scenario == "null") rep(0, m) else sparse
    coeff <- rbind(0, delta, matrix(0, ncol(b$c) - 1L, m), loading)
    y0 <- X %*% coeff
    ka <- length(arms)
    key <- names(arms)
    nb <- tp <- matrix(0L, B, ka)
    for (j in seq_len(ka)) {
      mu <- qr.coef(qr(arms[[j]]$X), y0)[2, ]
      expected[[length(expected) + 1L]] <- data.frame(
        geometry = gen, scenario = scenario, arm = key[j],
        expected_mean_abs_null_bias = mean(abs((mu - delta)[delta == 0])),
        expected_rms_null_bias = sqrt(mean(((mu - delta)[delta == 0])^2)))
    }
    set.seed(701030L)
    for (i in seq_len(B)) {
      Y <- y0 + matrix(rnorm(n*m, sd = scale_noise), n, m)
      for (j in seq_len(ka)) {
        r <- fit_many(fitted[[j]], Y, hc3 = FALSE)
        h <- qbh(r$p) <= .05
        nb[i,j] <- sum(h)
        tp[i,j] <- sum(h & delta != 0)
        if (i %in% c(1L, 239L, 500L)) {
          fxfit[[length(fxfit) + 1L]] <- data.frame(geometry = gen, scenario = scenario, rep = i,
                  arm = key[j], gene = picked, beta = r$beta[picked], se = r$se[picked], p = r$p[picked])
        }
      }
      if (i %in% c(1L, 239L, 500L)) {
        fxY[[length(fxY) + 1L]] <- data.frame(
          geometry = gen, scenario = scenario, rep = i, gene = rep(picked, each = n),
          sample_row = rep(seq_len(n), length(picked)), y = as.vector(Y[, picked]))
      }
    }
    truth <- sum(delta != 0)
    err <- (nb - tp) / pmax(1L, nb)
    reps[[length(reps) + 1L]] <- data.frame(geometry = gen, scenario = scenario,
        rep = rep(seq_len(B), ka), arm = rep(key, each = B),
        discoveries = as.vector(nb), true_calls = as.vector(tp), eligible = truth)
    for (d in c("low", "high")) {
      Ai <- grepl(paste0("^aligned_.*_", d, "$"), key)
      Oi <- grepl(paste0("^orth_.*_", d, "$"), key)
      z <- rowMeans(err[, Ai, drop = FALSE]) - rowMeans(err[, Oi, drop = FALSE])
      se <- sd(z) / sqrt(B)
      contrasts[[length(contrasts) + 1L]] <- data.frame(
        geometry = gen, scenario = scenario, dose = d, aligned_fdr = mean(err[, Ai]),
        orth_fdr = mean(err[, Oi]), difference = mean(z), mcse = se,
        lo = mean(z) - 1.96 * se, hi = mean(z) + 1.96 * se)
    }
  }
}
G <- do.call(rbind, geom)
R <- do.call(rbind, reps)
Q <- do.call(rbind, expected)
S <- lapply(split(R, list(R$geometry, R$scenario, R$arm), drop = TRUE), function(a) {
  f <- (a$discoveries - a$true_calls) / pmax(1, a$discoveries)
  z <- if (a$eligible[1] > 0) a$true_calls / a$eligible[1] else rep(NA_real_, nrow(a))
  data.frame(geometry = a$geometry[1], scenario = a$scenario[1], arm = a$arm[1], replicates = nrow(a),
             fdr = mean(f), fdr_mcse = sd(f) / sqrt(nrow(a)), power = mean(z),
             mean_discoveries = mean(a$discoveries))
})
c$save(G, "direction_geometry")
c$save(merge(do.call(rbind, S), Q, sort = FALSE), "direction_sim_summary")
c$save(do.call(rbind, contrasts), "direction_paired_contrasts")
c$save(R, "direction_sim_reps")
c$save(do.call(rbind, drows), "direction_designs")
c$save(do.call(rbind, fxY), "direction_outcome_fixtures")
c$save(do.call(rbind, fxfit), "direction_fit_fixtures")
