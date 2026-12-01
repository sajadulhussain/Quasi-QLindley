# Core functions for the mean-parametrized quasi-Lindley distribution MQL(mu, p).
#
# f(y; mu, p) = eta [p + (1-p) eta y] exp(-eta y),  eta = (2-p)/mu,  0 <= p <= 1.
# Mixture: p * Exp(eta) + (1-p) * Gamma(2, eta).
#
# Usage (from the scripts directory):
#   mql <- new.env(); sys.source("mql.R", envir = mql)
#   mql$fit(y)

# ---------------------------------------------------------------- basic functions
eta_of <- function(mu, p) (2 - p) / mu

logpdf <- function(y, mu, p) {
  e <- eta_of(mu, p)
  log(e) - e * y + log(p + (1 - p) * e * y)
}

logsf <- function(y, mu, p) {
  e <- eta_of(mu, p)
  log1p((1 - p) * e * y) - e * y
}

cdf <- function(y, mu, p) -expm1(logsf(y, mu, p))

# Lambert W, lower branch W_{-1}, for z in [-1/e, 0) (Halley iterations).
lambertw_m1 <- function(z) {
  z <- as.numeric(z)
  w <- rep(-Inf, length(z))
  ok <- z < 0
  if (!any(ok)) return(w)
  zz <- pmax(z[ok], -exp(-1))
  # initial guess: branch-point series near -1/e, asymptotic expansion near 0
  pp <- -sqrt(pmax(2 * (1 + exp(1) * zz), 0))
  L1 <- log(-zz)
  w0 <- ifelse(zz < -0.25, -1 + pp - pp^2 / 3 + 11 / 72 * pp^3, L1 - log(-L1))
  w0 <- pmin(w0, -1)
  for (it in 1:100) {
    ew <- exp(w0); fw <- w0 * ew - zz
    d <- ew * (w0 + 1) - (w0 + 2) * fw / (2 * w0 + 2)
    step <- ifelse(abs(w0 + 1) < 1e-12 | !is.finite(d) | d == 0, 0, fw / d)
    w0 <- pmin(w0 - step, -1)
    if (all(abs(step) <= 1e-15 * abs(w0))) break
  }
  w[ok] <- w0
  w
}

# Closed-form quantile via the W_{-1} branch of Lambert W (p < 1).
quantile <- function(u, mu, p) {
  u <- as.numeric(u)
  p <- rep_len(as.numeric(p), length(u))
  e <- rep_len(eta_of(mu, p), length(u))
  out <- numeric(length(u))
  ex <- p >= 1 - 1e-12
  out[ex] <- -log1p(-u[ex]) / e[ex]
  m <- !ex
  if (any(m)) {
    ee <- e[m]
    a <- (1 - p[m]) * ee            # S(y) = (1 + a y) e^{-eta y}
    z <- -(ee / a) * (1 - u[m]) * exp(-ee / a)
    out[m] <- -1 / a - (1 / ee) * lambertw_m1(z)
  }
  out
}

# Random generation (uses R's global RNG; call set.seed() beforehand).
rvs <- function(n, mu, p) {
  mu <- rep_len(mu, n); p <- rep_len(p, n)
  e <- eta_of(mu, p)
  k <- ifelse(runif(n) < p, 1, 2)
  rgamma(n, shape = k, rate = e)
}

moments <- function(mu, p) {
  e <- eta_of(mu, p)
  # raw moments: E[X^r] = r!/eta^r * (p + (1-p)(r+1))
  raw <- sapply(1:4, function(k) factorial(k) / e^k * (p + (1 - p) * (k + 1)))
  m1 <- raw[1]; m2 <- raw[2]; m3 <- raw[3]; m4 <- raw[4]
  c2 <- m2 - m1^2
  c3 <- m3 - 3 * m1 * m2 + 2 * m1^3
  c4 <- m4 - 4 * m1 * m3 + 6 * m1^2 * m2 - 3 * m1^4
  list(mean = m1, var = c2, cv = sqrt(c2) / m1, skew = c3 / c2^1.5, kurt = c4 / c2^2)
}

# ---------------------------------------------------------------- likelihood (complete or right-censored)
loglik <- function(y, mu, p, delta = NULL) {
  if (is.null(delta)) return(sum(logpdf(y, mu, p)))
  sum(ifelse(delta == 1, logpdf(y, mu, p), logsf(y, mu, p)))
}

start_p <- function(y) {
  cv2 <- mean((y - mean(y))^2) / mean(y)^2
  # solve (2-p^2)/(2-p)^2 = cv2 on [0,1]
  g <- function(p) (2 - p^2) / (2 - p)^2 - cv2
  if (g(0) >= 0) return(0)
  if (g(1) <= 0) return(1)
  uniroot(g, c(0, 1), tol = 1e-12)$root
}

# MLE of (mu, p) with p in [0,1] (boundaries allowed). Returns list(mu, p, ll).
fit <- function(y, delta = NULL, p_fixed = NULL) {
  y <- as.numeric(y)
  if (!is.null(p_fixed)) {
    r <- optimize(function(lm) -loglik(y, exp(lm), p_fixed, delta),
                  interval = log(mean(y)) + c(-5, 5), tol = 1e-10)
    return(list(mu = exp(r$minimum), p = p_fixed, ll = -r$objective))
  }
  nll <- function(t) -loglik(y, exp(t[1]), t[2], delta)
  best <- NULL
  for (p0 in unique(c(start_p(y), 0.05, 0.5, 0.95))) {
    r <- tryCatch(
      optim(c(log(mean(y)), min(max(p0, 1e-3), 1 - 1e-3)), nll, method = "L-BFGS-B",
            lower = c(-Inf, 0), upper = c(Inf, 1),
            control = list(factr = 45, pgtol = 1e-10, maxit = 1000, ndeps = c(1e-6, 1e-6))),
      error = function(e) NULL)
    if (!is.null(r) && (is.null(best) || r$value < best$value)) best <- r
  }
  list(mu = exp(best$par[1]), p = best$par[2], ll = -best$value)
}

profile_ll_p <- function(y, p, delta = NULL) fit(y, delta, p_fixed = p)$ll

# T = xbar*mean(1/x)/2 (MLE p=0 is a KKT point iff T<=1) and biased sample CV.
boundary_stats <- function(y) {
  y <- as.numeric(y)
  T <- mean(y) * mean(1 / y) / 2
  cv <- sqrt(mean((y - mean(y))^2)) / mean(y)
  c(T = T, cv = cv)
}

# Observed information in (log mu, p) by finite differences (interior p).
obs_info_mu_p <- function(y, mu, p, h = 1e-5) {
  f <- function(t) loglik(y, exp(t[1]), t[2])
  t0 <- c(log(mu), p); H <- matrix(0, 2, 2); I2 <- diag(2)
  for (i in 1:2) for (j in 1:2) {
    ei <- I2[i, ] * h; ej <- I2[j, ] * h
    H[i, j] <- (f(t0 + ei + ej) - f(t0 + ei - ej) - f(t0 - ei + ej) + f(t0 - ei - ej)) / (4 * h * h)
  }
  -H
}

# ---------------------------------------------------------------- MPS
fit_mps <- function(y) {
  ys <- sort(as.numeric(y))
  obj <- function(t) {
    F <- cdf(ys, exp(t[1]), t[2])
    D <- diff(c(0, F, 1))
    -sum(log(pmax(D, 1e-300)))
  }
  best <- NULL
  for (p0 in unique(c(start_p(ys), 0.05, 0.5, 0.95))) {
    r <- tryCatch(
      optim(c(log(mean(ys)), min(max(p0, 1e-3), 1 - 1e-3)), obj, method = "L-BFGS-B",
            lower = c(-Inf, 0), upper = c(Inf, 1), control = list(ndeps = c(1e-6, 1e-6))),
      error = function(e) NULL)
    if (!is.null(r) && (is.null(best) || r$value < best$value)) best <- r
  }
  list(mu = exp(best$par[1]), p = best$par[2])
}
