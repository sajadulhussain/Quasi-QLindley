## =============================================================================
##  Mean-parametrized quasi-Lindley distribution MQL(mu, p) and competing models
##  ----------------------------------------------------------------------------
##  f(y; mu, p) = eta * [p + (1 - p) * eta * y] * exp(-eta * y),
##  eta = (2 - p) / mu,  mu > 0,  0 <= p <= 1.
##  Mixture representation: p * Exp(eta) + (1 - p) * Gamma(2, eta).
##  p = 0 gives Gamma(2) (Erlang-2) and p = 1 gives the exponential distribution.
##
##  Only base R + 'survival' are required (survival is used for Kaplan-Meier).
## =============================================================================

## ---------------------------------------------------------------- distribution
dmql <- function(y, mu, p, log = FALSE) {
  eta <- (2 - p) / mu
  lf  <- log(eta) - eta * y + log(p + (1 - p) * eta * y)
  if (log) lf else exp(lf)
}

pmql <- function(y, mu, p, lower.tail = TRUE, log.p = FALSE) {
  eta <- (2 - p) / mu
  lS  <- log1p((1 - p) * eta * y) - eta * y          # log survival
  if (!lower.tail) return(if (log.p) lS else exp(lS))
  if (log.p) log(-expm1(lS)) else -expm1(lS)
}

## Lambert W, lower branch W_{-1}(z), z in [-1/e, 0)  (Halley iterations)
lambertWm1 <- function(z) {
  w <- numeric(length(z))
  near <- z < -0.25
  pp <- -sqrt(pmax(2 * (1 + exp(1) * z[near]), 0))
  w[near] <- -1 + pp - pp^2 / 3 + 11 / 72 * pp^3
  L1 <- log(-z[!near]); L2 <- log(-L1)
  w[!near] <- L1 - L2 + L2 / L1
  for (it in 1:100) {
    ew <- exp(w); fz <- w * ew - z
    wn <- w - fz / (ew * (w + 1) - (w + 2) * fz / (2 * w + 2))
    wn[!is.finite(wn)] <- w[!is.finite(wn)]
    done <- all(abs(wn - w) < 1e-14 * pmax(1, abs(w)))
    w <- wn
    if (done) break
  }
  w
}

## closed-form quantile function
qmql <- function(u, mu, p) {
  n   <- max(length(u), length(mu), length(p))
  u   <- rep_len(u, n); mu <- rep_len(mu, n); p <- rep_len(p, n)
  eta <- (2 - p) / mu
  out <- numeric(n)
  ex  <- p >= 1 - 1e-12
  out[ex] <- -log1p(-u[ex]) / eta[ex]
  if (any(!ex)) {
    e <- eta[!ex]; a <- (1 - p[!ex]) * e
    z <- -(e / a) * (1 - u[!ex]) * exp(-e / a)
    out[!ex] <- -1 / a - lambertWm1(z) / e
  }
  out
}

## random generation through the mixture representation
rmql <- function(n, mu, p) {
  mu  <- rep_len(mu, n); p <- rep_len(p, n)
  eta <- (2 - p) / mu
  k   <- ifelse(runif(n) < p, 1, 2)
  rgamma(n, shape = k, rate = eta)
}

## moments (mean, variance, CV, skewness, kurtosis)
mql_moments <- function(mu, p) {
  eta <- (2 - p) / mu
  raw <- sapply(1:4, function(r) factorial(r) * (1 + (1 - p) * r) / eta^r)
  m1 <- raw[1]; m2 <- raw[2]; m3 <- raw[3]; m4 <- raw[4]
  c2 <- m2 - m1^2; c3 <- m3 - 3 * m1 * m2 + 2 * m1^3
  c4 <- m4 - 4 * m1 * m3 + 6 * m1^2 * m2 - 3 * m1^4
  c(mean = m1, var = c2, cv = sqrt(c2) / m1, skew = c3 / c2^1.5, kurt = c4 / c2^2)
}

## boundary diagnostics (complete samples, see Propositions 3 and 4 of the paper)
##  T <= 1  : (p = 0, mu = mean(y)) is a KKT point -> MLE typically at Gamma(2)
##  cv_b < 1: the exponential point (p = 1) is a saddle point -> p_hat < 1
mql_boundary_stats <- function(y) {
  c(T = mean(y) * mean(1 / y) / 2, cv_biased = sqrt(mean((y - mean(y))^2)) / mean(y))
}

## ---------------------------------------------------------------- helpers
log1pexp <- function(z) ifelse(z > 35, z, log1p(exp(pmin(z, 35))))

lindley_theta_from_mean <- function(mu) (-(mu - 1) + sqrt((mu - 1)^2 + 8 * mu)) / (2 * mu)

## =============================================================================
##  Model catalogue.
##  Every model has a linear predictor  lp = X %*% gamma  (log link) and possibly
##  extra "shape" parameters. Each entry gives
##    k_sh        number of shape parameters
##    sh_names    their names (natural scale)
##    sh_lower/sh_upper  box constraints on the WORKING scale used by optim
##    sh_init(y)  starting values on the working scale
##    sh_nat(w)   working -> natural scale
##    logf(y, lp, w), logS(y, lp, w)
##    lp_meaning  what exp(lp) represents
## =============================================================================
MODELS <- list(

  MQL = list(label = "MQL", k_sh = 1, sh_names = "p",
    sh_lower = 0, sh_upper = 1, sh_init = function(y) 0.5, sh_nat = function(w) w,
    logf = function(y, lp, w) dmql(y, exp(lp), w[1], log = TRUE),
    logS = function(y, lp, w) pmql(y, exp(lp), w[1], lower.tail = FALSE, log.p = TRUE),
    lp_meaning = "log mean"),

  Gamma2 = list(label = "Gamma(2)  [MQL, p = 0]", k_sh = 0, sh_names = character(0),
    sh_lower = numeric(0), sh_upper = numeric(0), sh_init = function(y) numeric(0), sh_nat = function(w) w,
    logf = function(y, lp, w) dgamma(y, shape = 2, rate = 2 / exp(lp), log = TRUE),
    logS = function(y, lp, w) pgamma(y, shape = 2, rate = 2 / exp(lp), lower.tail = FALSE, log.p = TRUE),
    lp_meaning = "log mean"),

  Exp = list(label = "Exponential  [MQL, p = 1]", k_sh = 0, sh_names = character(0),
    sh_lower = numeric(0), sh_upper = numeric(0), sh_init = function(y) numeric(0), sh_nat = function(w) w,
    logf = function(y, lp, w) dexp(y, rate = exp(-lp), log = TRUE),
    logS = function(y, lp, w) pexp(y, rate = exp(-lp), lower.tail = FALSE, log.p = TRUE),
    lp_meaning = "log mean"),

  Gamma = list(label = "Gamma", k_sh = 1, sh_names = "shape",
    sh_lower = -Inf, sh_upper = Inf, sh_init = function(y) log(mean(y)^2 / var(y)), sh_nat = function(w) exp(w),
    logf = function(y, lp, w) dgamma(y, shape = exp(w[1]), rate = exp(w[1] - lp), log = TRUE),
    logS = function(y, lp, w) pgamma(y, shape = exp(w[1]), rate = exp(w[1] - lp), lower.tail = FALSE, log.p = TRUE),
    lp_meaning = "log mean"),

  Weibull = list(label = "Weibull", k_sh = 1, sh_names = "shape",
    sh_lower = -Inf, sh_upper = Inf, sh_init = function(y) log(1.2), sh_nat = function(w) exp(w),
    logf = function(y, lp, w) dweibull(y, shape = exp(w[1]), scale = exp(lp), log = TRUE),
    logS = function(y, lp, w) pweibull(y, shape = exp(w[1]), scale = exp(lp), lower.tail = FALSE, log.p = TRUE),
    lp_meaning = "log scale"),

  Lognormal = list(label = "Lognormal", k_sh = 1, sh_names = "sdlog",
    sh_lower = -Inf, sh_upper = Inf, sh_init = function(y) log(sd(log(y))), sh_nat = function(w) exp(w),
    logf = function(y, lp, w) dlnorm(y, meanlog = lp, sdlog = exp(w[1]), log = TRUE),
    logS = function(y, lp, w) plnorm(y, meanlog = lp, sdlog = exp(w[1]), lower.tail = FALSE, log.p = TRUE),
    lp_meaning = "meanlog (log median)"),

  LogLogistic = list(label = "Log-logistic", k_sh = 1, sh_names = "shape",
    sh_lower = -Inf, sh_upper = Inf, sh_init = function(y) log(2), sh_nat = function(w) exp(w),
    logf = function(y, lp, w) {
      k <- exp(w[1]); z <- k * (log(y) - lp)
      log(k) - log(y) + z - 2 * log1pexp(z)
    },
    logS = function(y, lp, w) { k <- exp(w[1]); -log1pexp(k * (log(y) - lp)) },
    lp_meaning = "log scale (log median)"),

  GE = list(label = "Generalized exponential", k_sh = 1, sh_names = "alpha",
    sh_lower = -Inf, sh_upper = Inf, sh_init = function(y) 0, sh_nat = function(w) exp(w),
    logf = function(y, lp, w) {
      a <- exp(w[1]); lam <- exp(-lp)
      log(a) + log(lam) - lam * y + (a - 1) * log(-expm1(-lam * y))
    },
    logS = function(y, lp, w) {
      a <- exp(w[1]); lam <- exp(-lp)
      log(-expm1(a * log(-expm1(-lam * y))))
    },
    lp_meaning = "log scale (1/lambda)"),

  Lindley = list(label = "Lindley (mean-parametrized)", k_sh = 0, sh_names = character(0),
    sh_lower = numeric(0), sh_upper = numeric(0), sh_init = function(y) numeric(0), sh_nat = function(w) w,
    logf = function(y, lp, w) {
      th <- lindley_theta_from_mean(exp(lp))
      2 * log(th) - log1p(th) + log1p(y) - th * y
    },
    logS = function(y, lp, w) {
      th <- lindley_theta_from_mean(exp(lp))
      log1p(th + th * y) - log1p(th) - th * y
    },
    lp_meaning = "log mean")
)

## Univariate-only competitors (no natural regression structure)
MODELS_UNI <- list(
  QLindley = list(label = "QLindley (Saaidia et al.)", k_sh = 0, sh_names = character(0),
    sh_lower = numeric(0), sh_upper = numeric(0), sh_init = function(y) numeric(0), sh_nat = function(w) w,
    ## lp = log(eta);  f = eta (1 + eta^2 y) e^{-eta y} / (1 + eta)
    logf = function(y, lp, w) { e <- exp(lp); log(e) + log1p(e^2 * y) - e * y - log1p(e) },
    logS = function(y, lp, w) { e <- exp(lp); log1p(e + e^2 * y) - log1p(e) - e * y },
    lp_meaning = "log eta", lp_init = function(y) log(1 / mean(y))),

  PowerLindley = list(label = "Power Lindley", k_sh = 1, sh_names = "alpha",
    sh_lower = -Inf, sh_upper = Inf, sh_init = function(y) 0, sh_nat = function(w) exp(w),
    ## lp = log(beta);  f = a b^2/(b+1) (1 + y^a) y^(a-1) exp(-b y^a)
    logf = function(y, lp, w) {
      a <- exp(w[1]); b <- exp(lp)
      log(a) + 2 * log(b) - log1p(b) + log1p(y^a) + (a - 1) * log(y) - b * y^a
    },
    logS = function(y, lp, w) {
      a <- exp(w[1]); b <- exp(lp)
      log1p(b * y^a / (1 + b)) - b * y^a
    },
    lp_meaning = "log beta",
    lp_init = function(y) log(lindley_theta_from_mean(mean(y))))
)

## Optional: MQL with a regression structure also on p:  logit p_i = Z delta
make_MQL_pz <- function(Z) {
  list(label = "MQL, logit(p) = Z delta", k_sh = ncol(Z), sh_names = paste0("delta_", colnames(Z)),
       sh_lower = rep(-Inf, ncol(Z)), sh_upper = rep(Inf, ncol(Z)),
       sh_init = function(y) c(0, rep(0, ncol(Z) - 1)), sh_nat = function(w) w,
       logf = function(y, lp, w) dmql(y, exp(lp), plogis(drop(Z %*% w)), log = TRUE),
       logS = function(y, lp, w) pmql(y, exp(lp), plogis(drop(Z %*% w)), lower.tail = FALSE, log.p = TRUE),
       lp_meaning = "log mean")
}

## =============================================================================
##  Generic censored maximum likelihood fitter
##  y: times (>0); delta: 1 = event, 0 = right censored; X: design matrix
## =============================================================================
model_nll <- function(par, m, y, delta, X) {
  k  <- ncol(X)
  lp <- drop(X %*% par[1:k])
  w  <- if (m$k_sh > 0) par[-(1:k)] else numeric(0)
  ll <- delta * m$logf(y, lp, w) + (1 - delta) * m$logS(y, lp, w)
  v  <- -sum(ll)
  if (!is.finite(v)) 1e100 else v
}

fit_model <- function(m, y, delta = rep(1, length(y)), X = matrix(1, length(y), 1,
                      dimnames = list(NULL, "(Intercept)")), sh_start = NULL, fixed_sh = NULL) {
  k <- ncol(X)
  ## starting values for gamma: OLS of log(y) on X, intercept adjusted
  g0 <- qr.coef(qr(X), log(y)); g0[is.na(g0)] <- 0
  if (!is.null(m$lp_init)) {
    g0 <- rep(0, k); g0[1] <- m$lp_init(y)
  } else {
    g0[1] <- g0[1] + log(mean(y) / mean(exp(drop(X %*% g0))))
  }
  if (!is.null(fixed_sh)) {                                  # profile: shape fixed
    nll <- function(g) model_nll(c(g, fixed_sh), m, y, delta, X)
    o <- optim(g0, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-12))
    return(list(par = c(o$par, fixed_sh), loglik = -o$value, convergence = o$convergence))
  }
  if (!is.null(sh_start)) {
    starts <- list(sh_start)
  } else if (identical(m$sh_names, "p")) {
    starts <- list(0.05, 0.5, 0.95)
  } else {
    starts <- list(m$sh_init(y))
  }
  best <- NULL
  for (s0 in starts) {
    par0  <- c(g0, s0)
    lower <- c(rep(-Inf, k), m$sh_lower); upper <- c(rep(Inf, k), m$sh_upper)
    o <- try(optim(par0, model_nll, m = m, y = y, delta = delta, X = X,
                   method = "L-BFGS-B", lower = lower, upper = upper,
                   control = list(maxit = 5000, factr = 1e5)), silent = TRUE)
    if (inherits(o, "try-error")) next
    ## polish unconstrained models with BFGS
    if (all(is.infinite(lower))) {
      o2 <- try(optim(o$par, model_nll, m = m, y = y, delta = delta, X = X, method = "BFGS",
                      control = list(maxit = 5000, reltol = 1e-12)), silent = TRUE)
      if (!inherits(o2, "try-error") && o2$value <= o$value) o <- o2
    }
    if (is.null(best) || o$value < best$value) best <- o
  }
  if (is.null(best)) stop("optimization failed for model ", m$label)
  ## MQL: the log-likelihood can have local maxima at both corners p = 0 and p = 1
  ## (remark after Proposition 6), so both boundary models are evaluated explicitly
  if (identical(m$sh_names, "p") && is.null(sh_start)) {
    for (pc in c(0, 1)) {
      fc <- fit_model(m, y, delta, X, fixed_sh = pc)
      if (-fc$loglik < best$value - 1e-10)
        best <- list(par = fc$par, value = -fc$loglik, convergence = fc$convergence)
    }
  }
  par <- best$par
  names(par) <- c(colnames(X), if (m$k_sh > 0) m$sh_names)
  ## observed information; parameters on the boundary are held fixed
  free <- rep(TRUE, length(par))
  if (m$k_sh > 0) {
    on_bd <- (par[-(1:k)] <= m$sh_lower + 1e-6) | (par[-(1:k)] >= m$sh_upper - 1e-6)
    free[-(1:k)] <- !on_bd
  }
  H <- try(optimHess(par[free], function(q) { pp <- par; pp[free] <- q; model_nll(pp, m, y, delta, X) }),
           silent = TRUE)
  V <- matrix(NA, length(par), length(par), dimnames = list(names(par), names(par)))
  if (!inherits(H, "try-error")) {
    Vi <- try(solve(H), silent = TRUE)
    if (!inherits(Vi, "try-error")) V[free, free] <- Vi
  }
  n <- length(y); npar <- length(par)
  list(model = m, par = par, vcov = V, loglik = -best$value, npar = npar, n = n,
       AIC = 2 * best$value + 2 * npar, BIC = 2 * best$value + log(n) * npar,
       AICc = 2 * best$value + 2 * npar + 2 * npar * (npar + 1) / max(n - npar - 1, 1),
       convergence = best$convergence, on_boundary = !all(free), X = X, y = y, delta = delta)
}

## coefficient table (working scale) + natural-scale shape parameters (delta method)
coef_table <- function(fit) {
  se <- sqrt(diag(fit$vcov)); z <- fit$par / se
  tab <- data.frame(estimate = fit$par, se = se, z = z, p.value = 2 * pnorm(-abs(z)))
  k <- ncol(fit$X); m <- fit$model
  if (m$k_sh > 0) {
    w <- fit$par[-(1:k)]; nat <- m$sh_nat(w)
    jac <- if (identical(m$sh_nat(1), 1)) rep(1, length(w)) else nat   # d exp(w)/dw = exp(w)
    tab$natural <- c(rep(NA, k), nat); tab$se_natural <- c(rep(NA, k), jac * se[-(1:k)])
  }
  tab
}

## multiplicative effects exp(gamma) with Wald 95% CI (for log-mean models)
effects_table <- function(fit, level = 0.95) {
  k <- ncol(fit$X); g <- fit$par[1:k]; se <- sqrt(diag(fit$vcov))[1:k]; z <- qnorm(1 - (1 - level) / 2)
  data.frame(term = names(g), exp_gamma = exp(g), lower = exp(g - z * se), upper = exp(g + z * se))
}

## fitted cdf (for residuals and GOF)
fitted_cdf <- function(fit) {
  k <- ncol(fit$X); lp <- drop(fit$X %*% fit$par[1:k])
  w <- if (fit$model$k_sh > 0) fit$par[-(1:k)] else numeric(0)
  -expm1(fit$model$logS(fit$y, lp, w))
}

## randomized quantile residuals (Dunn & Smyth 1996) and Cox-Snell residuals
quantile_residuals <- function(fit, seed = 1) {
  set.seed(seed); Fy <- fitted_cdf(fit)
  u <- ifelse(fit$delta == 1, Fy, runif(length(Fy), Fy, 1))
  qnorm(pmin(pmax(u, 1e-12), 1 - 1e-12))
}
coxsnell_residuals <- function(fit) -log1p(-pmin(fitted_cdf(fit), 1 - 1e-15))

## goodness-of-fit statistics (complete samples)
gof_stats <- function(u) {
  n <- length(u); u <- sort(pmin(pmax(u, 1e-12), 1 - 1e-12)); i <- 1:n
  c(KS  = max(i / n - u, u - (i - 1) / n),
    CvM = 1 / (12 * n) + sum((u - (2 * i - 1) / (2 * n))^2),
    AD  = -n - mean((2 * i - 1) * (log(u) + log1p(-rev(u)))))
}

## simulate from a fitted model (complete data) by numerical inversion of the cdf
simulate_fit <- function(fit) {
  k <- ncol(fit$X); lp <- drop(fit$X %*% fit$par[1:k]); n <- length(lp)
  w <- if (fit$model$k_sh > 0) fit$par[-(1:k)] else numeric(0)
  nm <- fit$model$label
  if (startsWith(nm, "MQL") && length(w) == 1) return(rmql(n, exp(lp), w))
  u <- runif(n)
  sapply(1:n, function(i) {
    g <- function(t) -expm1(fit$model$logS(t, lp[i], w)) - u[i]
    hi <- exp(lp[i]); while (g(hi) < 0) hi <- hi * 2
    uniroot(g, c(0, hi), tol = 1e-10)$root
  })
}

## censoring times drawn from the reverse Kaplan-Meier estimate (for bootstrap)
draw_censoring <- function(y, delta, n) {
  if (all(delta == 1)) return(rep(Inf, n))
  km <- survival::survfit(survival::Surv(y, 1 - delta) ~ 1)
  Fc <- 1 - km$surv; u <- runif(n)
  idx <- findInterval(u, Fc) + 1
  out <- rep(Inf, n); ok <- idx <= length(km$time); out[ok] <- km$time[idx[ok]]
  out
}

## likelihood ratio tests of the MQL model against its boundary sub-models
##  H0: p = 0 (Gamma(2))  -> 1/2 chi2_0 + 1/2 chi2_1
##  H0: p = 1 (exponential) -> singular information: parametric bootstrap
lrt_boundary <- function(fit_mql, fit_g2, fit_exp, B = 0, seed = 1) {
  s0 <- max(2 * (fit_mql$loglik - fit_g2$loglik), 0); if (s0 < 1e-8) s0 <- 0
  s1 <- max(2 * (fit_mql$loglik - fit_exp$loglik), 0)
  p0 <- if (s0 > 0) 0.5 * pchisq(s0, 1, lower.tail = FALSE) else 1
  p1 <- NA
  if (B > 0) {
    set.seed(seed); X <- fit_exp$X; y <- fit_exp$y; d <- fit_exp$delta; cnt <- 0; ok <- 0
    mu <- exp(drop(X %*% fit_exp$par[1:ncol(X)]))
    for (b in 1:B) {
      tb <- rexp(length(y), 1 / mu); cb <- draw_censoring(y, d, length(y))
      yb <- pmin(tb, cb); db <- as.numeric(tb <= cb)
      fb1 <- try(fit_model(MODELS$MQL, yb, db, X), silent = TRUE)
      fb0 <- try(fit_model(MODELS$Exp, yb, db, X), silent = TRUE)
      if (inherits(fb1, "try-error") || inherits(fb0, "try-error")) next
      ok <- ok + 1; cnt <- cnt + (2 * (fb1$loglik - fb0$loglik) >= s1)
    }
    p1 <- (cnt + 1) / (ok + 1)
  }
  data.frame(H0 = c("p = 0 (Gamma(2))", "p = 1 (exponential)"), LR = c(s0, s1),
             reference = c("1/2 chi2_0 + 1/2 chi2_1", if (B > 0) paste0("parametric bootstrap, B = ", B) else "not computed"),
             p.value = c(p0, p1))
}

## profile log-likelihood of p (MQL with constant p)
profile_p <- function(y, delta, X, grid = seq(0, 1, by = 0.01)) {
  pl <- sapply(grid, function(p) fit_model(MODELS$MQL, y, delta, X, fixed_sh = p)$loglik)
  data.frame(p = grid, profile_loglik = pl)
}
profile_ci <- function(prof, level = 0.95) {
  crit <- qchisq(level, 1); keep <- 2 * (max(prof$profile_loglik) - prof$profile_loglik) <= crit
  range(prof$p[keep])
}

## small LaTeX table writer (no extra packages)
write_latex_table <- function(df, file, caption, label, digits = 3) {
  esc <- function(s) gsub("_", "\\_", s, fixed = TRUE)
  fmt <- function(v) if (is.numeric(v)) formatC(v, digits = digits, format = "f") else esc(as.character(v))
  cells <- do.call(cbind, lapply(df, fmt))
  body <- apply(cells, 1, paste, collapse = " & ")
  lines <- c("\\begin{table}[ht]", "\\centering", "\\small", paste0("\\caption{", caption, "}"),
             paste0("\\label{", label, "}"), paste0("\\begin{tabular}{", paste(rep("l", ncol(df)), collapse = ""), "}"),
             "\\toprule", paste0(paste(esc(names(df)), collapse = " & "), " \\\\"), "\\midrule",
             paste0(body, " \\\\"), "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(gsub("NA", "--", lines), file)
}
