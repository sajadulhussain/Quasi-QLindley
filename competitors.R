# Competing lifetime models: log-density, cdf, fitting and random generation.
#
# Usage (from the scripts directory):
#   mql <- new.env(); sys.source("mql.R", envir = mql)
#   C <- new.env(); sys.source("competitors.R", envir = C)
#   C$fit_summary(x, "Weibull")

if (!exists("mql", inherits = TRUE)) { mql <- new.env(); sys.source("mql.R", envir = mql) }

opt_ <- function(nll, x0) {
  best <- NULL
  for (meth in c("Nelder-Mead", "BFGS")) {
    ctrl <- if (meth == "Nelder-Mead") list(maxit = 20000, reltol = 1e-12) else list(maxit = 1000)
    r <- tryCatch(suppressWarnings(optim(x0, nll, method = meth, control = ctrl)), error = function(e) NULL)
    if (is.null(r)) next
    if (is.finite(r$value) && (is.null(best) || r$value < best$value)) best <- r
  }
  best
}

# Each model: list(k = #params, fit(x) -> theta, logpdf(x, theta), cdf(x, theta), rvs(n, theta), label)
lindley_logpdf <- function(x, th) 2 * log(th) - log1p(th) + log1p(x) - th * x
lindley_cdf <- function(x, th) 1 - (1 + th + th * x) / (1 + th) * exp(-th * x)
lindley_fit <- function(x) {
  m <- mean(x); (-(m - 1) + sqrt((m - 1)^2 + 8 * m)) / (2 * m)
}
mix_rvs <- function(n, pexp, rate) {
  k <- ifelse(runif(n) < pexp, 1, 2); rgamma(n, shape = k, rate = rate)
}

MODELS <- list()

MODELS$MQL <- list(k = 2, label = "MQL(mu,p)",
  fit = function(x) { f <- mql$fit(x); c(f$mu, f$p) },
  logpdf = function(x, t) mql$logpdf(x, t[1], t[2]),
  cdf = function(x, t) mql$cdf(x, t[1], t[2]),
  rvs = function(n, t) mql$rvs(n, t[1], t[2]))

MODELS$Exp <- list(k = 1, label = "Exponential",
  fit = function(x) 1 / mean(x),
  logpdf = function(x, t) log(t[1]) - t[1] * x,
  cdf = function(x, t) -expm1(-t[1] * x),
  rvs = function(n, t) rexp(n, rate = t[1]))

MODELS$Gamma2 <- list(k = 1, label = "Gamma(2)",
  fit = function(x) 2 / mean(x),
  logpdf = function(x, t) dgamma(x, shape = 2, rate = t[1], log = TRUE),
  cdf = function(x, t) pgamma(x, shape = 2, rate = t[1]),
  rvs = function(n, t) rgamma(n, shape = 2, rate = t[1]))

MODELS$Lindley <- list(k = 1, label = "Lindley",
  fit = lindley_fit,
  logpdf = function(x, t) lindley_logpdf(x, t[1]),
  cdf = function(x, t) lindley_cdf(x, t[1]),
  rvs = function(n, t) mix_rvs(n, t[1] / (1 + t[1]), t[1]))

# QLindley of Saaidia et al.: f = eta(1+eta^2 x)e^{-eta x}/(1+eta)  => p = 1/(1+eta)
ql_logpdf <- function(x, e) log(e) + log1p(e * e * x) - e * x - log1p(e)
ql_cdf <- function(x, e) 1 - (1 + e + e * e * x) / (1 + e) * exp(-e * x)
ql_fit <- function(x) {
  r <- optimize(function(le) -sum(ql_logpdf(x, exp(le))), interval = c(-15, 10), tol = 1e-12)
  exp(r$minimum)
}
MODELS$QLindley <- list(k = 1, label = "QLindley", fit = ql_fit,
  logpdf = function(x, t) ql_logpdf(x, t[1]),
  cdf = function(x, t) ql_cdf(x, t[1]),
  rvs = function(n, t) mix_rvs(n, 1 / (1 + t[1]), t[1]))

# Gamma MLE (location fixed at 0): log(a) - digamma(a) = log(mean x) - mean(log x)
gamma_fit <- function(x) {
  s <- log(mean(x)) - mean(log(x))
  a0 <- (3 - s + sqrt((s - 3)^2 + 24 * s)) / (12 * s)
  g <- function(la) la - digamma(exp(la)) - s
  la <- uniroot(g, log(a0) + c(-1, 1), extendInt = "downX", tol = 1e-12)$root
  a <- exp(la); c(a, a / mean(x))          # (shape, rate)
}
MODELS$Gamma <- list(k = 2, label = "Gamma", fit = gamma_fit,
  logpdf = function(x, t) dgamma(x, shape = t[1], rate = t[2], log = TRUE),
  cdf = function(x, t) pgamma(x, shape = t[1], rate = t[2]),
  rvs = function(n, t) rgamma(n, shape = t[1], rate = t[2]))

# Weibull MLE (location fixed at 0): profile equation in the shape c
weib_fit <- function(x) {
  lx <- log(x); z <- x / max(x)
  g <- function(lc) { cc <- exp(lc); w <- z^cc; sum(w * lx) / sum(w) - 1 / cc - mean(lx) }
  c0 <- 1.2 / sd(lx)
  lc <- uniroot(g, log(c0) + c(-1, 1), extendInt = "upX", tol = 1e-12)$root
  cc <- exp(lc); c(cc, max(x) * mean(z^cc)^(1 / cc))   # (shape, scale)
}
MODELS$Weibull <- list(k = 2, label = "Weibull", fit = weib_fit,
  logpdf = function(x, t) dweibull(x, shape = t[1], scale = t[2], log = TRUE),
  cdf = function(x, t) pweibull(x, shape = t[1], scale = t[2]),
  rvs = function(n, t) rweibull(n, shape = t[1], scale = t[2]))

MODELS$Lognormal <- list(k = 2, label = "Lognormal",
  fit = function(x) { lx <- log(x); c(mean(lx), sqrt(mean((lx - mean(lx))^2))) },
  logpdf = function(x, t) dlnorm(x, meanlog = t[1], sdlog = t[2], log = TRUE),
  cdf = function(x, t) plnorm(x, meanlog = t[1], sdlog = t[2]),
  rvs = function(n, t) rlnorm(n, meanlog = t[1], sdlog = t[2]))

# Generalized exponential (Gupta & Kundu): F = (1-e^{-l x})^a
ge_logpdf <- function(x, t) {
  a <- t[1]; l <- t[2]; log(a) + log(l) - l * x + (a - 1) * log(-expm1(-l * x))
}
ge_fit <- function(x) {
  r <- opt_(function(u) -sum(ge_logpdf(x, exp(u))), c(0, log(1 / mean(x)))); exp(r$par)
}
MODELS$GE <- list(k = 2, label = "Generalized exponential", fit = ge_fit, logpdf = ge_logpdf,
  cdf = function(x, t) (-expm1(-t[2] * x))^t[1],
  rvs = function(n, t) -log1p(-runif(n)^(1 / t[1])) / t[2])

# Power Lindley (Ghitany et al. 2013): f = a b^2/(b+1) (1+x^a) x^{a-1} e^{-b x^a}
pl_logpdf <- function(x, t) {
  a <- t[1]; b <- t[2]
  log(a) + 2 * log(b) - log1p(b) + log1p(x^a) + (a - 1) * log(x) - b * x^a
}
pl_fit <- function(x) {
  r <- opt_(function(u) -sum(pl_logpdf(x, exp(u))), c(0, log(lindley_fit(x)))); exp(r$par)
}
MODELS$PowerLindley <- list(k = 2, label = "Power Lindley", fit = pl_fit, logpdf = pl_logpdf,
  cdf = function(x, t) lindley_cdf(x^t[1], t[2]),
  rvs = function(n, t) mix_rvs(n, t[2] / (1 + t[2]), t[2])^(1 / t[1]))

# ---------------------------------------------------------------- GOF statistics
gof_stats <- function(x, Fx) {
  n <- length(x); u <- pmin(pmax(sort(Fx, na.last = TRUE), 1e-12), 1 - 1e-12); i <- seq_len(n)
  ks <- max(max(i / n - u), max(u - (i - 1) / n))
  cvm <- 1 / (12 * n) + sum((u - (2 * i - 1) / (2 * n))^2)
  ad <- -n - mean((2 * i - 1) * (log(u) + log1p(-rev(u))))
  c(ks, cvm, ad)
}

fit_summary <- function(x, name) {
  m <- MODELS[[name]]; t <- m$fit(x); ll <- sum(m$logpdf(x, t)); n <- length(x)
  list(theta = t, ll = ll, aic = -2 * ll + 2 * m$k, bic = -2 * ll + m$k * log(n),
       gof = gof_stats(x, m$cdf(x, t)))
}

# Parametric-bootstrap p-values of (KS, CvM, AD); uses R's global RNG.
boot_gof_pvalues <- function(x, name, B) {
  m <- MODELS[[name]]; s <- fit_summary(x, name); obs <- s$gof; cnt <- numeric(3); ok <- 0
  for (b in seq_len(B)) {
    xb <- pmax(m$rvs(length(x), s$theta), 1e-10)
    gb <- tryCatch(suppressWarnings({ tb <- m$fit(xb); gof_stats(xb, m$cdf(xb, tb)) }),
                   error = function(e) NULL)
    if (is.null(gb) || length(gb) != 3 || !all(is.finite(gb))) next
    cnt <- cnt + (gb >= obs); ok <- ok + 1
  }
  (cnt + 1) / (ok + 1)
}
