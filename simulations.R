# Monte Carlo studies for the MQL(mu, p) model.
# Study 1: ML vs MPS estimation, boundary frequency, coverage (profile LR for p and mu; Wald for mu).
# Study 2: size and power of the LRT of H0: p=0 (Gamma(2)) and empirical size at H0: p=1 (exponential).
# Study 3: censored MQL regression, log mu_i = x_i' gamma, constant p.
# Study 4: minimum-distance estimators (supplement).
# Usage: Rscript simulations.R {1|2|3|4} R
# Parallelism uses parallel::mclapply (forking; on Windows set NCORES <- 1).
library(jsonlite)
library(parallel)
mql <- new.env(); sys.source("mql.R", envir = mql)

NCORES <- 2
CRIT <- qchisq(0.95, 1)

# one seed per replicate, reproducible per scenario
make_seeds <- function(key, R) { set.seed(key); sample.int(.Machine$integer.max, R) }
run_par <- function(args, fun) {
  res <- mclapply(args, fun, mc.cores = NCORES, mc.preschedule = TRUE)
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) stop("replicate failed: ", res[[which(bad)[1]]])
  do.call(rbind, res)
}

# ------------------------------------------------------------------ study 1
one_rep1 <- function(a) {
  p0 <- a$p0; n <- a$n; set.seed(a$seed); mu0 <- 1.0
  x <- mql$rvs(n, mu0, p0)
  f <- mql$fit(x); m <- mql$fit_mps(x)
  lr_p <- 2 * (f$ll - mql$profile_ll_p(x, p0))
  r <- optimize(function(p) -mql$loglik(x, mu0, p), interval = c(0, 1))
  lr_mu <- 2 * (f$ll + r$objective)
  # Wald for log(mu): observed information; at a boundary p-hat use the 1-parameter model
  if (f$p > 1e-6 && f$p < 1 - 1e-6) {
    I <- mql$obs_info_mu_p(x, f$mu, f$p)
    se <- tryCatch(suppressWarnings(sqrt(solve(I)[1, 1])), error = function(e) NaN)
  } else {
    h <- 1e-5; g <- function(lm) mql$loglik(x, exp(lm), f$p); lm <- log(f$mu)
    se <- suppressWarnings(1 / sqrt(-(g(lm + h) - 2 * g(lm) + g(lm - h)) / h^2))
  }
  wald <- if (is.finite(se)) abs(log(f$mu) - log(mu0)) / se <= 1.959964 else FALSE
  as.numeric(c(f$p, f$mu, m$p, m$mu, lr_p <= CRIT, lr_mu <= CRIT, wald, f$p < 1e-6, f$p > 1 - 1e-6))
}

study1 <- function(R) {
  res <- list()
  for (p0 in c(0.1, 0.3, 0.5, 0.7, 0.9)) for (n in c(50, 100, 250, 500)) {
    seeds <- make_seeds(1e6 + round(p0 * 10) * 1e4 + n, R)
    a <- run_par(lapply(seeds, function(s) list(p0 = p0, n = n, seed = s)), one_rep1)
    row <- list(p = p0, n = n,
                ml_bias_p = mean(a[, 1] - p0), ml_rmse_p = sqrt(mean((a[, 1] - p0)^2)),
                ml_bias_mu = mean(a[, 2] - 1), ml_rmse_mu = sqrt(mean((a[, 2] - 1)^2)),
                mps_bias_p = mean(a[, 3] - p0), mps_rmse_p = sqrt(mean((a[, 3] - p0)^2)),
                mps_bias_mu = mean(a[, 4] - 1), mps_rmse_mu = sqrt(mean((a[, 4] - 1)^2)),
                cov_prof_p = mean(a[, 5]), cov_prof_mu = mean(a[, 6]), cov_wald_mu = mean(a[, 7]),
                freq_p0 = mean(a[, 8]), freq_p1 = mean(a[, 9]))
    cat(toJSON(row, auto_unbox = TRUE, digits = 5), "\n"); res[[length(res) + 1]] <- row
  }
  res
}

# ------------------------------------------------------------------ study 2
one_rep2 <- function(a) {
  set.seed(a$seed); x <- mql$rvs(a$n, 1.0, a$p0)
  f <- mql$fit(x)
  l0 <- mql$fit(x, p_fixed = 0.0)$ll; l1 <- sum(dexp(x, rate = 1 / mean(x), log = TRUE))
  c(max(2 * (f$ll - l0), 0), max(2 * (f$ll - l1), 0))
}

study2 <- function(R) {
  res <- list(); cb <- qchisq(0.90, 1)  # 1/2 chi2_0 + 1/2 chi2_1 at 5%
  for (p0 in c(0.0, 0.1, 0.2, 0.4, 0.6, 1.0)) for (n in c(50, 100, 250, 500)) {
    seeds <- make_seeds(2e6 + round(p0 * 10) * 1e4 + n, R)
    a <- run_par(lapply(seeds, function(s) list(p0 = p0, n = n, seed = s)), one_rep2)
    row <- list(p = p0, n = n,
                rej_p0_chibar = mean(a[, 1] > cb), rej_p0_chi1 = mean(a[, 1] > CRIT),
                rej_p1_chibar = mean(a[, 2] > cb), rej_p1_chi1 = mean(a[, 2] > CRIT))
    cat(toJSON(row, auto_unbox = TRUE, digits = 5), "\n"); res[[length(res) + 1]] <- row
  }
  res
}

# ------------------------------------------------------------------ study 3 (regression)
GAM <- c(0.5, 0.5, -0.4)

reg_nll <- function(par, y, d, X) {
  k <- ncol(X); mu <- exp(drop(X %*% par[1:k])); p <- par[k + 1]
  -mql$loglik(y, mu, p, d)
}

reg_fit <- function(y, d, X) {
  k <- ncol(X)
  b0 <- qr.solve(X, log(y)); b0[1] <- b0[1] + log(mean(y) / mean(exp(drop(X %*% b0))))
  best <- NULL
  for (p0 in c(0.1, 0.5, 0.9)) {
    r <- tryCatch(optim(c(b0, p0), reg_nll, y = y, d = d, X = X, method = "L-BFGS-B",
                        lower = c(rep(-Inf, k), 0), upper = c(rep(Inf, k), 1),
                        control = list(ndeps = rep(1e-6, k + 1))),
                  error = function(e) NULL)
    if (!is.null(r) && (is.null(best) || r$value < best$value)) best <- r
  }
  list(par = best$par, ll = -best$value)
}

num_hess <- function(fun, x, h = 1e-5) {
  k <- length(x); H <- matrix(0, k, k)
  for (i in 1:k) for (j in i:k) {
    ei <- numeric(k); ej <- numeric(k); ei[i] <- h; ej[j] <- h
    H[i, j] <- H[j, i] <- (fun(x + ei + ej) - fun(x + ei - ej) - fun(x - ei + ej) + fun(x - ei - ej)) / (4 * h * h)
  }
  H
}

gen_reg <- function(n, p0, rate_c) {
  X <- cbind(1, rnorm(n), rbinom(n, 1, 0.5))
  t <- mql$rvs(n, exp(drop(X %*% GAM)), p0)
  if (rate_c == 0) return(list(y = t, d = rep(1L, n), X = X))
  cc <- rexp(n, rate = rate_c)
  list(y = pmin(t, cc), d = as.integer(t <= cc), X = X)
}

# censoring rate giving the target censoring fraction (common random numbers in each evaluation)
calib_rate <- function(p0, target, seed = 33) {
  if (target == 0) return(0)
  f <- function(lr) { set.seed(seed); mean(gen_reg(200000, p0, exp(lr))$d == 0) - target }
  exp(uniroot(f, c(-8, 3), tol = 1e-3)$root)
}

one_rep3 <- function(a) {
  set.seed(a$seed); g <- gen_reg(a$n, a$p0, a$rate_c); y <- g$y; d <- g$d; X <- g$X
  ft <- reg_fit(y, d, X); est <- ft$par; k <- ncol(X)
  interior <- est[k + 1] > 1e-6 && est[k + 1] < 1 - 1e-6
  if (interior) {
    H <- num_hess(function(q) reg_nll(q, y, d, X), est)
  } else {
    H <- num_hess(function(q) reg_nll(c(q, est[k + 1]), y, d, X), est[1:k])
  }
  se <- tryCatch(suppressWarnings(sqrt(diag(solve(H)))[1:k]), error = function(e) rep(NaN, k))
  cov <- abs(est[1:k] - GAM) / se <= 1.959964
  cov[is.na(cov)] <- FALSE
  as.numeric(c(est, cov, est[k + 1] < 1e-6, est[k + 1] > 1 - 1e-6, 1 - mean(d)))
}

study3 <- function(R) {
  res <- list()
  for (p0 in c(0.3, 0.7)) for (cens in c(0.0, 0.1, 0.3)) for (n in c(100, 250, 500)) {
    rc <- calib_rate(p0, cens)
    seeds <- make_seeds(3e6 + round(p0 * 10) * 1e5 + round(cens * 10) * 1e4 + n, R)
    a <- run_par(lapply(seeds, function(s) list(p0 = p0, n = n, rate_c = rc, seed = s)), one_rep3)
    k <- 3; est <- a[, 1:(k + 1)]; true <- c(GAM, p0)
    row <- list(p = p0, cens = cens, n = n, obs_cens = mean(a[, ncol(a)]),
                bias = colMeans(est) - true, rmse = sqrt(colMeans(sweep(est, 2, true)^2)),
                cover = colMeans(a[, (k + 2):(2 * k + 1), drop = FALSE], na.rm = TRUE),
                freq_p0 = mean(a[, 2 * k + 2]), freq_p1 = mean(a[, 2 * k + 3]))
    cat(toJSON(row, auto_unbox = TRUE, digits = 5), "\n"); res[[length(res) + 1]] <- row
  }
  res
}

# ------------------------------------------------------------------ study 4 (minimum-distance estimators, supplement)
md_fit <- function(y, crit) {
  ys <- sort(y); n <- length(ys); i <- seq_len(n)
  obj <- function(t) {
    F <- pmin(pmax(mql$cdf(ys, exp(t[1]), t[2]), 1e-12), 1 - 1e-12)
    switch(crit,
      OLS = sum((F - i / (n + 1))^2),
      WLS = sum((n + 1)^2 * (n + 2) / (i * (n - i + 1)) * (F - i / (n + 1))^2),
      CvM = sum((F - (2 * i - 1) / (2 * n))^2),
      AD = -n - mean((2 * i - 1) * (log(F) + log1p(-rev(F)))),
      MSAD = { D <- diff(c(0, F)); sum(abs(D - 1 / (n + 1))) })
  }
  best <- NULL
  for (p0 in c(0.1, 0.5, 0.9)) {
    r <- tryCatch(optim(c(log(mean(ys)), p0), obj, method = "L-BFGS-B", lower = c(-Inf, 0), upper = c(Inf, 1),
                        control = list(ndeps = c(1e-6, 1e-6))),
                  error = function(e) NULL)
    if (!is.null(r) && (is.null(best) || r$value < best$value)) best <- r
  }
  c(exp(best$par[1]), best$par[2])
}

METHODS4 <- c("ML", "MPS", "OLS", "WLS", "CvM", "AD", "MSAD")
one_rep4 <- function(a) {
  set.seed(a$seed); x <- mql$rvs(a$n, 1.0, a$p0)
  f <- mql$fit(x); m <- mql$fit_mps(x)
  out <- c(f$mu, f$p, m$mu, m$p)
  for (cr in METHODS4[-(1:2)]) out <- c(out, md_fit(x, cr))
  out
}

study4 <- function(R) {
  res <- list()
  for (p0 in c(0.1, 0.5, 0.9)) for (n in c(50, 100, 250)) {
    seeds <- make_seeds(4e6 + round(p0 * 10) * 1e4 + n, R)
    a <- run_par(lapply(seeds, function(s) list(p0 = p0, n = n, seed = s)), one_rep4)
    row <- list(p = p0, n = n)
    for (j in seq_along(METHODS4)) {
      mu_ <- a[, 2 * j - 1]; pp <- a[, 2 * j]
      row[[METHODS4[j]]] <- list(bias_mu = mean(mu_ - 1), rmse_mu = sqrt(mean((mu_ - 1)^2)),
                                 bias_p = mean(pp - p0), rmse_p = sqrt(mean((pp - p0)^2)))
    }
    cat(toJSON(row, auto_unbox = TRUE, digits = 5), "\n"); res[[length(res) + 1]] <- row
  }
  res
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  which <- args[1]; R <- as.integer(args[2])
  res <- switch(which, "1" = study1(R), "2" = study2(R), "3" = study3(R), "4" = study4(R))
  dir.create("../../output", showWarnings = FALSE, recursive = TRUE)
  write_json(res, sprintf("../../output/sim%s_R%d.json", which, R), auto_unbox = TRUE, digits = NA, pretty = TRUE)
}
