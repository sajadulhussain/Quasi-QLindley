## =============================================================================
##  MQL regression application: right-censored lung cancer survival data
##
##  Produces:
##    - fits of MQL and 8 competing censored regressions (AIC, BIC, AICc)
##    - MQL coefficients and multiplicative effects exp(gamma) on the mean
##    - profile likelihood and LR tests for the mixing weight p
##      (p = 0 : 0.5chi2_0 + 0.5chi2_1;  p = 1 : parametric bootstrap;
##       optional extension logit(p) = Z delta : chi2)
##    - quantile residuals (QQ plot with simulated envelope), Cox-Snell residuals
##    - fitted survival curves against Kaplan-Meier by sex
##
## =============================================================================
rm(list = ls())

## ----------------------------------------------------------------- 1. DATA
## NCCTG lung cancer data (survival::lung), complete cases: 227 of 228 patients
## (one ECOG score is missing).  status: 1 = death, 0 = right-censored.
time   <- c(
  306, 455, 1010, 210, 883, 1022, 310, 361, 218, 166, 170, 654, 728, 567, 144, 613, 707, 61,
  88, 301, 81, 624, 371, 394, 520, 574, 118, 390, 12, 473, 26, 533, 107, 53, 122, 814, 965,
  93, 731, 460, 153, 433, 145, 583, 95, 303, 519, 643, 765, 735, 189, 53, 246, 689, 65, 5,
  132, 687, 345, 444, 223, 175, 60, 163, 65, 208, 821, 428, 230, 840, 305, 11, 132, 226, 426,
  705, 363, 11, 176, 791, 95, 196, 167, 806, 284, 641, 147, 740, 163, 655, 239, 88, 245, 588,
  30, 179, 310, 477, 166, 559, 450, 364, 107, 177, 156, 529, 11, 429, 351, 15, 181, 283, 201,
  524, 13, 212, 524, 288, 363, 442, 199, 550, 54, 558, 207, 92, 60, 551, 543, 293, 202, 353,
  511, 267, 511, 371, 387, 457, 337, 201, 404, 222, 62, 458, 356, 353, 163, 31, 340, 229, 444,
  315, 182, 156, 329, 364, 291, 179, 376, 384, 268, 292, 142, 413, 266, 194, 320, 181, 285,
  301, 348, 197, 382, 303, 296, 180, 186, 145, 269, 300, 284, 350, 272, 292, 332, 285, 259,
  110, 286, 270, 81, 131, 225, 269, 225, 243, 279, 276, 135, 79, 59, 240, 202, 235, 105, 224,
  239, 237, 173, 252, 221, 185, 92, 13, 222, 192, 183, 211, 175, 197, 203, 116, 188, 191, 105,
  174, 177)
status <- c(   # 1 = death, 0 = censored
  1, 1, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
  1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
  1, 1, 1, 1, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1,
  0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
  1, 1, 1, 0, 0, 1, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1, 0, 1, 1, 0, 0, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1,
  0, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 0, 0, 0, 1,
  0, 1, 1, 1, 1, 1, 0, 1, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1,
  0, 0, 0, 0, 1, 0, 0, 0, 0, 0)
age    <- c(
  74, 68, 56, 57, 60, 74, 68, 71, 53, 61, 57, 68, 68, 57, 67, 70, 63, 56, 57, 67, 49, 50, 58,
  72, 70, 60, 70, 53, 74, 69, 73, 48, 60, 61, 62, 65, 66, 74, 64, 70, 73, 59, 60, 68, 76, 74,
  63, 74, 50, 72, 63, 68, 58, 59, 62, 65, 57, 58, 64, 75, 48, 73, 65, 69, 68, 67, 64, 68, 67,
  63, 48, 74, 40, 53, 71, 51, 56, 81, 73, 59, 55, 42, 44, 44, 71, 62, 61, 44, 72, 63, 70, 66,
  57, 69, 72, 69, 71, 64, 70, 58, 69, 56, 63, 59, 66, 54, 67, 55, 75, 69, 44, 80, 75, 54, 76,
  49, 68, 66, 80, 75, 60, 69, 72, 70, 66, 50, 64, 77, 48, 59, 53, 47, 55, 67, 74, 58, 56, 54,
  56, 73, 74, 76, 65, 57, 53, 71, 54, 82, 59, 70, 60, 62, 53, 55, 69, 68, 62, 63, 56, 62, 44,
  69, 63, 64, 57, 60, 46, 61, 65, 61, 58, 56, 43, 53, 59, 56, 55, 53, 74, 60, 39, 66, 65, 51,
  45, 72, 58, 64, 53, 72, 52, 50, 64, 71, 70, 63, 64, 52, 60, 64, 73, 63, 50, 63, 62, 55, 50,
  69, 59, 60, 67, 69, 64, 65, 65, 41, 76, 70, 57, 67, 71, 76, 77, 39, 75, 66, 58)
sex    <- c(   # 1 = male, 2 = female
  1, 1, 1, 1, 1, 1, 2, 2, 1, 1, 1, 2, 2, 1, 1, 1, 1, 2, 1, 1, 2, 1, 1, 1, 2, 1, 1, 1, 1, 2, 1,
  1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 2, 2, 1, 2, 1, 1, 1, 2, 2, 1, 1, 1, 1, 1, 2, 1, 2, 2, 2, 1, 1,
  2, 1, 1, 2, 2, 1, 1, 1, 2, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 2, 1, 1, 2, 1, 2, 1, 1, 1, 1, 2,
  2, 1, 1, 1, 1, 2, 2, 2, 1, 1, 1, 1, 2, 1, 1, 2, 1, 1, 1, 2, 2, 1, 1, 1, 1, 1, 1, 2, 2, 1, 1,
  1, 1, 1, 2, 2, 2, 1, 1, 2, 1, 2, 2, 1, 1, 1, 2, 1, 1, 2, 1, 2, 1, 1, 1, 2, 1, 1, 2, 2, 1, 1,
  2, 1, 1, 2, 2, 2, 1, 1, 1, 2, 2, 1, 1, 1, 1, 2, 1, 2, 1, 2, 1, 2, 2, 2, 1, 1, 2, 2, 2, 2, 2,
  1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 2, 1, 2, 1, 2, 2, 2, 1, 2, 2, 1, 2, 2, 1, 1, 2, 1, 1, 2, 1,
  2, 2, 1, 2, 1, 1, 1, 2, 1, 2)
ecog   <- c(   # ECOG performance score 0-3
  1, 0, 0, 1, 0, 1, 2, 2, 1, 2, 1, 2, 1, 1, 1, 1, 2, 2, 1, 1, 0, 1, 0, 0, 1, 0, 3, 1, 2, 1, 2,
  2, 2, 2, 2, 2, 1, 2, 1, 1, 2, 0, 2, 1, 2, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0, 0, 2, 1, 1, 2, 1, 1,
  1, 1, 2, 2, 0, 0, 1, 0, 1, 2, 1, 1, 1, 0, 1, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 1, 2, 0, 1, 1, 1,
  0, 2, 1, 1, 1, 0, 0, 1, 1, 1, 2, 1, 1, 1, 1, 2, 0, 1, 1, 0, 1, 2, 2, 2, 2, 1, 0, 2, 1, 2, 0,
  1, 1, 1, 2, 0, 1, 1, 0, 1, 0, 2, 1, 2, 1, 0, 2, 1, 2, 1, 1, 1, 0, 1, 0, 0, 1, 0, 0, 1, 2, 2,
  1, 2, 1, 1, 0, 1, 2, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 1, 2, 1, 1, 0, 0, 0, 0, 1, 0, 0, 2,
  0, 1, 0, 1, 2, 1, 1, 1, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 2, 0, 2, 1, 1, 0, 1, 1, 2, 1, 1, 1, 2,
  2, 0, 1, 1, 1, 1, 0, 2, 1, 1)

dat <- data.frame(time = time, status = status, age = age,
                  female = as.numeric(sex == 2), ecog = ecog)
dat$age10 <- (dat$age - 60) / 10                 # age in decades, centred at 60

## ----------------------------------------------------------------- CONFIGURATION
cfg <- list(
  formula_mu = ~ age10 + female + ecog,          # covariates for log(mu)
  formula_p  = ~ 1,                              
  B_boot     = 1000,                             # bootstrap replicates for the H0: p = 1 test (0 = skip)
  env_B      = 99,                               # refits for the QQ-plot envelope
  cs_competitors = FALSE,                        # TRUE adds a third panel: Cox-Snell of the best competitors
  group_var    = "female",                       # covariate whose groups are compared in the KM-vs-MQL plot
  group_labels = c("Male", "Female"),            # one label per level of group_var (NULL = automatic labels)
  out_dir    = "results",
  seed       = 2026,
  ncores     = 1                                 
)
## -----------------------------------------------------------------------------
RNGkind("L'Ecuyer-CMRG"); set.seed(cfg$seed)
dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
lapply_par <- function(X, FUN) {
  if (cfg$ncores > 1) parallel::mclapply(X, FUN, mc.cores = cfg$ncores) else lapply(X, FUN)
}
y <- dat$time; dl <- dat$status; n <- length(y)
X <- model.matrix(cfg$formula_mu, data = dat); k <- ncol(X)
Z <- model.matrix(cfg$formula_p,  data = dat); kz <- ncol(Z)
stopifnot(all(y > 0), all(dl %in% c(0, 1)))
cat(sprintf("n = %d, events = %d, censoring = %.1f%%\n", n, sum(dl), 100 * mean(dl == 0)))
ev <- y[dl == 1]
cat(sprintf("Indicative shape diagnostics on the events: CV = %.3f, skewness = %.3f, T_n = %.3f\n",
            sd(ev) * sqrt((length(ev) - 1) / length(ev)) / mean(ev),
            mean((ev - mean(ev))^3) / mean((ev - mean(ev))^2)^1.5, mean(ev) / 2 * mean(1 / ev)))

## ----------------------------------------------------------------- 2. HELPERS
km <- function(t, d) {                           # Kaplan-Meier
  ut <- sort(unique(t[d == 1]))
  if (length(ut) == 0) return(list(t = numeric(0), S = numeric(0), Sm = numeric(0)))
  nr <- sapply(ut, function(u) sum(t >= u)); de <- sapply(ut, function(u) sum(t == u & d == 1))
  S <- cumprod(1 - de / nr); list(t = ut, S = S, Sm = c(1, S[-length(S)]))
}
cens_sampler <- function(t, d) {                 # reverse Kaplan-Meier censoring distribution
  kk <- km(t, 1 - d)
  if (length(kk$t) == 0) return(function(n) rep(Inf, n))
  mass <- kk$Sm - kk$S; vals <- c(kk$t, Inf); pr <- c(mass, max(0, 1 - sum(mass)))
  function(n) sample(vals, n, replace = TRUE, prob = pr)
}
rcens <- cens_sampler(y, dl)

## ----------------------------------------------------------------- 3. MQL
## MQL(mu, p): eta = (2-p)/mu, f = eta (p + (1-p) eta y) exp(-eta y); p may be a vector
mql_logf <- function(y, mu, p) { eta <- (2 - p) / mu; log(eta) - eta * y + log(p + (1 - p) * eta * y) }
mql_logS <- function(y, mu, p) { eta <- (2 - p) / mu; log1p((1 - p) * eta * y) - eta * y }
mql_cdf  <- function(y, mu, p) -expm1(mql_logS(y, mu, p))
mql_surv <- function(y, mu, p) exp(mql_logS(y, mu, p))
rmql     <- function(n, mu, p) { eta <- (2 - p) / mu; rgamma(n, shape = 1 + (runif(n) > p), rate = eta) }
mql_nll <- function(g, pw, y, dl, X) {           # constant p
  mu <- exp(drop(X %*% g))
  -(sum(mql_logf(y[dl == 1], mu[dl == 1], pw)) + sum(mql_logS(y[dl == 0], mu[dl == 0], pw)))
}
fit_g_given_p <- function(p, y, dl, X, g0) {
  o <- optim(g0, mql_nll, pw = p, y = y, dl = dl, X = X, method = "BFGS",
             control = list(maxit = 500, reltol = 1e-12))
  list(g = o$par, nll = o$value)
}
fit_mql_reg <- function(y, dl, X, ngrid = 41) {  # profile likelihood over p (robust at the boundaries)
  kx <- ncol(X); g <- c(log(sum(y) / sum(dl)), rep(0, kx - 1))
  pg <- seq(0, 1, length.out = ngrid); nl <- numeric(ngrid); gs <- vector("list", ngrid)
  for (i in seq_len(ngrid)) { f <- fit_g_given_p(pg[i], y, dl, X, g); g <- f$g; nl[i] <- f$nll; gs[[i]] <- f$g }
  j <- which.min(nl); pb <- pg[j]; best <- list(g = gs[[j]], nll = nl[j])
  if (j > 1 && j < ngrid) {
    o <- optimize(function(p) fit_g_given_p(p, y, dl, X, gs[[j]])$nll, c(pg[j - 1], pg[j + 1]))
    if (o$objective < nl[j]) { pb <- o$minimum; best <- fit_g_given_p(pb, y, dl, X, gs[[j]]) }
  }
  list(g = best$g, p = pb, ll = -best$nll)
}
mqlpz_nll <- function(u, y, dl, X, Z) {          # extension: logit(p_i) = z_i' delta
  g <- u[1:ncol(X)]; d <- u[ncol(X) + seq_len(ncol(Z))]
  mu <- exp(drop(X %*% g)); p <- plogis(drop(Z %*% d))
  -(sum(mql_logf(y[dl == 1], mu[dl == 1], p[dl == 1])) + sum(mql_logS(y[dl == 0], mu[dl == 0], p[dl == 0])))
}

## ----------------------------------------------------------------- 4. COMPETING AFT REGRESSIONS
comp <- list(
  Gamma2 = list(name = "Gamma(2)", nx = 0,
                logf = function(y, lp, th) dgamma(y, 2, rate = 2 / exp(lp), log = TRUE),
                logS = function(y, lp, th) pgamma(y, 2, rate = 2 / exp(lp), lower.tail = FALSE, log.p = TRUE)),
  Exp = list(name = "Exponential", nx = 0,
             logf = function(y, lp, th) -lp - y / exp(lp),
             logS = function(y, lp, th) -y / exp(lp)),
  Gamma = list(name = "Gamma", nx = 1,
               logf = function(y, lp, th) dgamma(y, th[1], rate = th[1] / exp(lp), log = TRUE),
               logS = function(y, lp, th) pgamma(y, th[1], rate = th[1] / exp(lp), lower.tail = FALSE, log.p = TRUE)),
  Weibull = list(name = "Weibull", nx = 1,
                 logf = function(y, lp, th) dweibull(y, th[1], exp(lp), log = TRUE),
                 logS = function(y, lp, th) pweibull(y, th[1], exp(lp), lower.tail = FALSE, log.p = TRUE)),
  Lognormal = list(name = "Lognormal", nx = 1,
                   logf = function(y, lp, th) dlnorm(y, lp, th[1], log = TRUE),
                   logS = function(y, lp, th) plnorm(y, lp, th[1], lower.tail = FALSE, log.p = TRUE)),
  LogLogistic = list(name = "Log-logistic", nx = 1,
                     logf = function(y, lp, th) { z <- th[1] * (log(y) - lp); log(th[1]) - log(y) + z - 2 * log1p(exp(z)) },
                     logS = function(y, lp, th) -log1p(exp(th[1] * (log(y) - lp)))),
  GE = list(name = "Gen. exponential", nx = 1,             # scale lambda = exp(-lp), shape th
            logf = function(y, lp, th) { lam <- exp(-lp)
            log(th[1]) + log(lam) + (th[1] - 1) * log(-expm1(-lam * y)) - lam * y },
            logS = function(y, lp, th) { lam <- exp(-lp); log1p(-exp(th[1] * log(-expm1(-lam * y)))) }),
  Lindley = list(name = "Lindley", nx = 0,                 # mean-parametrized: E[Y] = exp(lp)
                 logf = function(y, lp, th) { m <- exp(lp); h <- (-(m - 1) + sqrt((m - 1)^2 + 8 * m)) / (2 * m)
                 2 * log(h) - log1p(h) + log1p(y) - h * y },
                 logS = function(y, lp, th) { m <- exp(lp); h <- (-(m - 1) + sqrt((m - 1)^2 + 8 * m)) / (2 * m)
                 log(1 + h + h * y) - log1p(h) - h * y })
)
fit_comp <- function(m, y, dl, X) {
  kx <- ncol(X)
  nll <- function(u) {
    lp <- drop(X %*% u[1:kx]); th <- if (m$nx > 0) exp(u[kx + 1]) else NULL
    v <- sum(m$logf(y[dl == 1], lp[dl == 1], th)) + sum(m$logS(y[dl == 0], lp[dl == 0], th))
    if (!is.finite(v)) 1e10 else -v
  }
  g0 <- c(log(sum(y) / sum(dl)), rep(0, kx - 1))
  g1 <- tryCatch(unname(coef(lm(log(y) ~ X - 1))), error = function(e) g0)
  best <- NULL
  for (s in list(g0, g1 + 0.2)) for (t0 in if (m$nx > 0) c(0, 0.5) else 0) {
    u0 <- if (m$nx > 0) c(s, t0) else s
    r <- tryCatch(suppressWarnings(optim(u0, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-13))),
                  error = function(e) NULL)
    if (!is.null(r) && (is.null(best) || r$value < best$value)) best <- r
  }
  H <- tryCatch(solve(optimHess(best$par, nll)), error = function(e) matrix(NA, length(best$par), length(best$par)))
  list(u = best$par, ll = -best$value, se = sqrt(pmax(diag(H), 0)), conv = best$convergence,
       th = if (m$nx > 0) exp(best$par[kx + 1]) else NULL)
}

## ----------------------------------------------------------------- 5. FIT ALL MODELS
cat("fitting MQL ...\n")
M  <- fit_mql_reg(y, dl, X, 101); gM <- M$g; pM <- M$p
muM <- exp(drop(X %*% gM))
if (pM > 0.005 && pM < 0.995) {                  # joint observed information for (gamma, p)
  Hm <- tryCatch(solve(optimHess(c(gM, pM), function(u) mql_nll(u[1:k], u[k + 1], y, dl, X))), error = function(e) NULL)
} else {                                         # boundary: information for gamma with p held fixed
  Hm <- tryCatch(solve(optimHess(gM, mql_nll, pw = pM, y = y, dl = dl, X = X)), error = function(e) NULL)
}
se_M <- c(if (is.null(Hm)) rep(NA, k + 1) else sqrt(pmax(diag(Hm), 0)))
if (length(se_M) == k) se_M <- c(se_M, NA)

recs <- list()
add_rec <- function(key, label, npar, ll, cs, cdf = NULL, conv = 0)
  recs[[key]] <<- list(label = label, npar = npar, ll = ll, AIC = -2 * ll + 2 * npar,
                       BIC = -2 * ll + log(n) * npar, AICc = -2 * ll + 2 * npar + 2 * npar * (npar + 1) / (n - npar - 1),
                       cs = cs, cdf = cdf, conv = conv)
add_rec("MQL", "MQL(mu,p)", k + 1, M$ll, -mql_logS(y, muM, pM), mql_cdf(y, muM, pM))
cf <- list()
for (nm in names(comp)) {
  cat("fitting", comp[[nm]]$name, "...\n")
  m <- comp[[nm]]; f <- fit_comp(m, y, dl, X); cf[[nm]] <- f
  lp <- drop(X %*% f$u[1:k])
  add_rec(nm, m$name, k + m$nx, f$ll, -m$logS(y, lp, f$th), conv = f$conv)
}
fit_pz <- NULL
if (kz > 1) {
  cat("fitting MQL with logit(p) = Z delta ...\n")
  u0 <- c(gM, qlogis(min(max(pM, 0.02), 0.98)), rep(0, kz - 1))
  fit_pz <- optim(u0, mqlpz_nll, y = y, dl = dl, X = X, Z = Z, method = "BFGS",
                  control = list(maxit = 2000, reltol = 1e-13))
  ll_pz <- -fit_pz$value
  Hz <- tryCatch(solve(optimHess(fit_pz$par, mqlpz_nll, y = y, dl = dl, X = X, Z = Z)), error = function(e) NULL)
  se_pz <- if (is.null(Hz)) rep(NA, length(fit_pz$par)) else sqrt(pmax(diag(Hz), 0))
  mu_z <- exp(drop(X %*% fit_pz$par[1:k])); p_z <- plogis(drop(Z %*% fit_pz$par[k + seq_len(kz)]))
  add_rec("MQL_pz", "MQL, logit(p)=Z delta", k + kz, ll_pz, -mql_logS(y, mu_z, p_z), mql_cdf(y, mu_z, p_z))
}

## ----------------------------------------------------------------- 6. MODEL COMPARISON
cmp <- do.call(rbind, lapply(recs, function(r) data.frame(model = r$label, npar = r$npar, logLik = r$ll,
                                                          AIC = r$AIC, BIC = r$BIC, AICc = r$AICc, converged = r$conv == 0)))
rownames(cmp) <- NULL
cmp <- cmp[order(cmp$AIC), ]; cmp$dAIC <- cmp$AIC - min(cmp$AIC)
cat("\nModel comparison (ordered by AIC)\n"); print(format(cmp, digits = 6), row.names = FALSE)
write.csv(cmp, file.path(cfg$out_dir, "model_comparison.csv"), row.names = FALSE)

## ----------------------------------------------------------------- 7. MQL ESTIMATES
ct <- data.frame(term = c(colnames(X), "p"), estimate = c(gM, pM), se = se_M, row.names = NULL)
ct$z <- ct$estimate / ct$se; ct$p.value <- 2 * pnorm(-abs(ct$z))
eff <- data.frame(term = colnames(X)[-1], exp_gamma = exp(gM[-1]),
                  lower = exp(gM[-1] - 1.96 * se_M[2:k]), upper = exp(gM[-1] + 1.96 * se_M[2:k]), row.names = NULL)
cat("\nMQL regression (log mu = X gamma)\n"); print(ct, digits = 4)
cat("\nMultiplicative effects exp(gamma) on the mean (95% Wald CI)\n"); print(eff, digits = 4)
write.csv(ct, file.path(cfg$out_dir, "mql_coefficients.csv"), row.names = FALSE)
write.csv(eff, file.path(cfg$out_dir, "mql_effects.csv"), row.names = FALSE)
if (!is.null(fit_pz)) {
  ctz <- data.frame(term = c(colnames(X), paste0("logit p: ", colnames(Z))), estimate = fit_pz$par, se = se_pz)
  ctz$z <- ctz$estimate / ctz$se; ctz$p.value <- 2 * pnorm(-abs(ctz$z))
  cat("\nMQL with logit(p) = Z delta\n"); print(ctz, digits = 4)
  write.csv(ctz, file.path(cfg$out_dir, "mql_pz_coefficients.csv"), row.names = FALSE)
}
for (nm in names(cf)) {                           # competitor coefficients
  f <- cf[[nm]]
  write.csv(data.frame(term = c(colnames(X), if (comp[[nm]]$nx > 0) "log(shape)"), estimate = f$u, se = f$se),
            file.path(cfg$out_dir, paste0("coef_", nm, ".csv")), row.names = FALSE)
}

## ----------------------------------------------------------------- 8. TESTS ON p
pg <- seq(0, 1, length.out = 101); g <- gM; prof <- numeric(length(pg))
for (i in seq_along(pg)) { f <- fit_g_given_p(pg[i], y, dl, X, g); g <- f$g; prof[i] <- -f$nll }
llmax <- max(prof, M$ll)
ci_p <- range(pg[prof >= llmax - qchisq(0.95, 1) / 2])
if (ci_p[1] == 0) ci_p[1] <- min(pg[prof >= llmax - qchisq(0.90, 1) / 2])
if (ci_p[2] == 1) ci_p[2] <- max(pg[prof >= llmax - qchisq(0.90, 1) / 2])
cat(sprintf("\np_hat = %.4f; 95%% profile-likelihood CI for p: [%.3f, %.3f]\n", pM, ci_p[1], ci_p[2]))
write.csv(data.frame(p = pg, profile_loglik = prof), file.path(cfg$out_dir, "profile_p.csv"), row.names = FALSE)

L_g2 <- max(0, 2 * (M$ll - recs$Gamma2$ll)); L_ex <- max(0, 2 * (M$ll - recs$Exp$ll))
lrt <- data.frame(H0 = "p = 0 (Gamma(2))", LR = L_g2, reference = "0.5 chi2_0 + 0.5 chi2_1",
                  p.value = if (L_g2 == 0) 1 else 0.5 * pchisq(L_g2, 1, lower.tail = FALSE))
if (cfg$B_boot > 0) {
  cat("bootstrap for the test of p = 1 (B =", cfg$B_boot, ") ...\n")
  ex_mu <- exp(drop(X %*% cf$Exp$u[1:k]))
  Lb <- unlist(lapply_par(seq_len(cfg$B_boot), function(b) tryCatch({
    yt <- ex_mu * rexp(n); cc <- rcens(n); yb <- pmin(yt, cc); db <- as.numeric(yt <= cc)
    mb <- fit_mql_reg(yb, db, X, 21); eb <- fit_comp(comp$Exp, yb, db, X)
    max(0, 2 * (mb$ll - eb$ll))
  }, error = function(e) NA_real_)))
  lrt <- rbind(lrt, data.frame(H0 = "p = 1 (exponential)", LR = L_ex,
                               reference = sprintf("parametric bootstrap, B = %d", cfg$B_boot),
                               p.value = (1 + sum(Lb >= L_ex, na.rm = TRUE)) / (sum(!is.na(Lb)) + 1)))
}
if (!is.null(fit_pz)) {
  s <- max(0, 2 * (recs$MQL_pz$ll - M$ll)); df <- kz - 1
  lrt <- rbind(lrt, data.frame(H0 = "p constant (vs logit(p) = Z delta)", LR = s,
                               reference = paste0("chi2_", df), p.value = pchisq(s, df, lower.tail = FALSE)))
}
cat("\nLikelihood ratio tests\n"); print(lrt, digits = 4)
write.csv(lrt, file.path(cfg$out_dir, "lrt_tests.csv"), row.names = FALSE)

## ----------------------------------------------------------------- 9. RESIDUAL DIAGNOSTICS
qres <- function(cdf, dl, seed = NULL) {         # randomized quantile residuals (Dunn & Smyth)
  if (!is.null(seed)) set.seed(seed)
  u <- ifelse(dl == 1, cdf, runif(length(cdf), cdf, 1)); qnorm(pmin(pmax(u, 1e-10), 1 - 1e-10))
}
rq <- qres(recs$MQL$cdf, dl, seed = cfg$seed)
sw <- shapiro.test(rq)
cat(sprintf("\nQuantile residuals (MQL): mean = %.3f, sd = %.3f, Shapiro-Wilk p = %.3f\n", mean(rq), sd(rq), sw$p.value))
cat("simulated envelope (", cfg$env_B, "refits) ...\n")
env <- replicate(cfg$env_B, {
  tb <- rmql(n, muM, pM); cb <- rcens(n); yb <- pmin(tb, cb); db <- as.numeric(tb <= cb)
  fb <- tryCatch(fit_mql_reg(yb, db, X, 21), error = function(e) NULL)
  if (is.null(fb)) rep(NA_real_, n) else {
    mub <- exp(drop(X %*% fb$g)); sort(qres(mql_cdf(yb, mub, fb$p), db))
  }
})
env_lo <- apply(env, 1, quantile, 0.025, na.rm = TRUE); env_hi <- apply(env, 1, quantile, 0.975, na.rm = TRUE)

cs_curve <- function(e) { kk <- km(e, dl); h <- -log(kk$S); ok <- is.finite(h); list(x = kk$t[ok], h = h[ok]) }
draw_resid <- function() {
  np <- if (cfg$cs_competitors) 3 else 2
  par(mfrow = c(1, np), mar = c(4.4, 5.0, 1.8, 1), cex.lab = 0.9, cex.axis = 0.85, las = 1, mgp = c(3.2, 0.8, 0))
  qq <- qnorm((seq_len(n) - 0.5) / n)
  plot(qq, sort(rq), pch = 16, cex = 0.6, xlab = "Theoretical quantiles", ylab = "Quantile residuals",
       xlim = range(qq), ylim = range(c(env_lo, env_hi, rq), na.rm = TRUE), main = "")
  lines(qq, env_lo, lty = 2, col = "grey40"); lines(qq, env_hi, lty = 2, col = "grey40")
  abline(0, 1, col = "red3", lwd = 2)
  cM <- cs_curve(recs$MQL$cs); mx <- max(cM$x, cM$h)
  plot(cM$x, cM$h, type = "s", col = "red3", lwd = 2, xlab = "Cox-Snell residual",
       ylab = "Cumulative hazard of residuals", xlim = c(0, mx), ylim = c(0, mx), main = "")
  abline(0, 1, lty = 3)
  legend("bottomright", c("MQL", "Identity"), bty = "n", col = c("red3", "black"), lty = c(1, 3), lwd = 2, cex = 0.85)
  if (cfg$cs_competitors) {
    best <- head(setdiff(cmp$model, c("MQL(mu,p)", "MQL, logit(p)=Z delta")), 3)
    keys <- sapply(best, function(b) names(recs)[sapply(recs, `[[`, "label") == b])
    allcs <- lapply(keys, function(kk) cs_curve(recs[[kk]]$cs)); mx2 <- max(unlist(allcs))
    plot(NA, xlim = c(0, mx2), ylim = c(0, mx2), xlab = "Cox-Snell residual", ylab = "Cumulative hazard of residuals")
    for (j in seq_along(allcs)) lines(allcs[[j]]$x, allcs[[j]]$h, type = "s", lty = j, lwd = 2, col = gray(0.15 * j))
    abline(0, 1, lty = 3); legend("bottomright", best, lty = seq_along(best), lwd = 2, col = gray(0.15 * seq_along(best)), bty = "n", cex = 0.85)
  }
}
pdf(file.path(cfg$out_dir, "fig_reg_residuals.pdf"), width = if (cfg$cs_competitors) 11 else 8, height = 4.2); draw_resid(); dev.off()
png(file.path(cfg$out_dir, "fig_reg_residuals.png"), width = if (cfg$cs_competitors) 3300 else 2400, height = 1260, res = 300); draw_resid(); dev.off()

## profile likelihood for p
draw_prof <- function() {
  par(mar = c(4.4, 5.2, 1.5, 1), cex.lab = 1, las = 1, mgp = c(3.2, 0.8, 0))
  yy <- 2 * (prof - llmax)
  plot(pg, yy, type = "n", xlab = expression(p), ylab = expression(paste("2[", l[p](p), " - ", l[p](hat(p)), "]")),
       ylim = c(-10, 0.4), xlim = c(0, 1), main = "")
  abline(h = -qchisq(0.95, 1), lty = 2, col = "grey40"); abline(v = pM, lty = 3, col = "grey60")
  lines(pg, yy, col = "red3", lwd = 2.5)
}
pdf(file.path(cfg$out_dir, "fig_reg_profile_p.pdf"), width = 4.2, height = 3.6); draw_prof(); dev.off()
png(file.path(cfg$out_dir, "fig_reg_profile_p.png"), width = 1260, height = 1080, res = 300); draw_prof(); dev.off()

## fitted survival (averaged over subjects of the group) against Kaplan-Meier
draw_km <- function() {
  par(mar = c(4.4, 4.8, 1.5, 1), cex.lab = 1, las = 1, mgp = c(3, 0.8, 0))
  grp <- factor(dat[[cfg$group_var]])
  levels(grp) <- if (!is.null(cfg$group_labels)) cfg$group_labels else paste(cfg$group_var, "=", levels(grp))
  ng <- nlevels(grp); tt <- seq(0, max(y), length.out = 300)
  plot(NA, xlim = c(0, max(y)), ylim = c(0, 1), xlab = "Survival time (days)", ylab = "Survival probability")
  for (j in seq_len(ng)) {
    idx <- which(grp == levels(grp)[j]); kk <- km(y[idx], dl[idx])
    lines(c(0, kk$t), c(1, kk$S), type = "s", lty = j, lwd = 2)
    Sj <- sapply(tt, function(t) mean(mql_surv(t, muM[idx], pM)))   # fitted survival averaged over the group
    lines(tt, Sj, col = "red3", lty = j, lwd = 2)
  }
  legend("topright", c(paste("Kaplan-Meier,", levels(grp)), paste("MQL,", levels(grp))), lty = rep(seq_len(ng), 2),
         col = rep(c("black", "red3"), each = ng), lwd = 2, bty = "n", cex = 0.85)
}
pdf(file.path(cfg$out_dir, "fig_reg_km_vs_mql.pdf"), width = 5, height = 4); draw_km(); dev.off()
png(file.path(cfg$out_dir, "fig_reg_km_vs_mql.png"), width = 1500, height = 1200, res = 300); draw_km(); dev.off()

## ----------------------------------------------------------------- 10. SAVE
saveRDS(list(cfg = cfg, comparison = cmp, mql = ct, effects = eff, lrt = lrt, profile = data.frame(p = pg, ll = prof),
             ci_p = ci_p, quantile_residuals = rq, shapiro = sw), file.path(cfg$out_dir, "regression_results.rds"))
cat("\nDone. Outputs written to", cfg$out_dir, "\n")
