# Univariate application: Dataset 1 (bank waiting times, Ghitany et al. 2008).
# Usage: Rscript data1_analysis.R [B]
library(jsonlite)
mql <- new.env(); sys.source("mql.R", envir = mql)
C <- new.env(); sys.source("competitors.R", envir = C)

d1 <- c(0.8,0.8,1.3,1.5,1.8,1.9,1.9,2.1,2.6,2.7,2.9,3.1,3.2,3.3,3.5,3.6,4.0,4.1,4.2,4.2,4.3,4.3,4.4,4.4,4.6,4.7,4.7,4.8,4.9,4.9,5.0,5.3,5.5,5.7,5.7,6.1,6.2,6.2,6.2,6.3,6.7,6.9,7.1,7.1,7.1,7.1,7.4,7.6,7.7,8.0,8.2,8.6,8.6,8.6,8.8,8.8,8.9,8.9,9.5,9.6,9.7,9.8,10.7,10.9,11.0,11.0,11.1,11.2,11.2,11.5,11.9,12.4,12.5,12.9,13.0,13.1,13.3,13.6,13.7,13.9,14.1,15.4,15.4,17.3,17.3,18.1,18.2,18.4,18.9,19.0,19.9,20.6,21.3,21.4,21.9,23.0,27.0,31.6,33.1,38.5)
dir.create("../../data", showWarnings = FALSE, recursive = TRUE)
dir.create("../../output", showWarnings = FALSE, recursive = TRUE)
writeLines(c("y", sprintf("%.1f", d1)), "../../data/dataset1.csv")

args <- commandArgs(trailingOnly = TRUE)
B <- if (length(args) > 0) as.integer(args[1]) else 999
set.seed(20261121)
x <- d1; n <- length(x)

# skewness and kurtosis with the bias corrections of scipy (bias=False, fisher=False)
skew_ub <- function(x) {
  n <- length(x); m <- mean(x); m2 <- mean((x - m)^2); m3 <- mean((x - m)^3)
  sqrt(n * (n - 1)) / (n - 2) * m3 / m2^1.5
}
kurt_ub <- function(x) {
  n <- length(x); m <- mean(x); m2 <- mean((x - m)^2); m4 <- mean((x - m)^4)
  ((n^2 - 1) * m4 / m2^2 - 3 * (n - 1)^2) / ((n - 2) * (n - 3)) + 3
}

out <- list()
out$desc <- list(n = n, mean = mean(x), sd = sd(x), cv = sd(x) / mean(x), skew = skew_ub(x),
                 kurt = kurt_ub(x), min = min(x), max = max(x), median = median(x))
bs <- mql$boundary_stats(x); out$T <- unname(bs["T"]); out$cv_biased <- unname(bs["cv"])

rows <- list()
for (name in c("MQL", "Gamma2", "Gamma", "GE", "Weibull", "PowerLindley", "Lindley", "Lognormal", "QLindley", "Exp")) {
  s <- C$fit_summary(x, name)
  pv <- C$boot_gof_pvalues(x, name, B)
  row <- list(model = name, theta = I(s$theta), ll = s$ll, aic = s$aic, bic = s$bic,
              ks = s$gof[1], cvm = s$gof[2], ad = s$gof[3], p_ks = pv[1], p_cvm = pv[2], p_ad = pv[3])
  rows[[length(rows) + 1]] <- row
  cat(name, toJSON(row, auto_unbox = TRUE, digits = 6), "\n"); flush.console()
}
out$fits <- rows

# Likelihood ratio tests against nested sub-models
fm <- mql$fit(x); llf <- fm$ll
ll <- setNames(sapply(rows, `[[`, "ll"), sapply(rows, `[[`, "model"))
lr <- list()
s_ <- 2 * (llf - ll[["Lindley"]]);  lr$Lindley  <- list(stat = s_, p = pchisq(s_, 1, lower.tail = FALSE))
s_ <- 2 * (llf - ll[["QLindley"]]); lr$QLindley <- list(stat = s_, p = pchisq(s_, 1, lower.tail = FALSE))
s0 <- 2 * (llf - ll[["Gamma2"]]); if (s0 < 1e-8) s0 <- 0
lr$Gamma2 <- list(stat = s0, p = if (s0 > 0) 0.5 * pchisq(s0, 1, lower.tail = FALSE) else 1.0)
# exponential: parametric bootstrap of the LRT
s1 <- 2 * (llf - ll[["Exp"]]); lam <- 1 / mean(x); cnt <- 0
for (b in seq_len(B)) {
  xb <- rexp(n, rate = lam)
  sb <- 2 * (mql$fit(xb)$ll - sum(dexp(xb, rate = 1 / mean(xb), log = TRUE)))
  cnt <- cnt + (sb >= s1)
}
lr$Exp <- list(stat = s1, p = (cnt + 1) / (B + 1))
out$lrt <- lr
out$mql <- fm

# profile-likelihood 95% CI for p and for mu
crit <- qchisq(0.95, 1)
pp <- seq(0, 1, length.out = 401); prof <- sapply(pp, function(p) mql$profile_ll_p(x, p))
inside <- pp[2 * (llf - prof) <= crit]
out$ci_p <- c(min(inside), max(inside))
prof_mu <- function(lm) {
  r <- optimize(function(p) -mql$loglik(x, exp(lm), p), interval = c(0, 1))
  -r$objective
}
lmh <- log(fm$mu); g <- function(lm) 2 * (llf - prof_mu(lm)) - crit
out$ci_mu <- c(exp(uniroot(g, c(lmh - 1, lmh), tol = 1e-10)$root),
               exp(uniroot(g, c(lmh, lmh + 1), tol = 1e-10)$root))
write.csv(data.frame(p = pp, profile_ll = prof), "../../output/data1_profile_p.csv",
          row.names = FALSE, quote = FALSE)

# Sorted vs. randomly permuted change-point illustration (MIC, Chen et al. 2006)
mic <- function(xx) {
  n <- length(xx); m0 <- -2 * mql$fit(xx)$ll + 2 * log(n); best_v <- Inf; best_s <- NA
  for (s in 3:(n - 3)) {
    l1 <- mql$fit(xx[1:s])$ll + mql$fit(xx[(s + 1):n])$ll
    v <- -2 * l1 + (4 + (2 * s / n - 1)^2) * log(n)
    if (v < best_v) { best_v <- v; best_s <- s }
  }
  list(mic_n = m0, mic_s = best_v, s = best_s)
}
out$mic_sorted <- mic(sort(x))
perm <- lapply(1:20, function(i) mic(sample(x)))
out$mic_perm_detected <- as.integer(sum(sapply(perm, function(p) p$mic_s < p$mic_n)))

write_json(out, "../../output/data1_results.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
cat(toJSON(out[names(out) != "fits"], auto_unbox = TRUE, digits = NA, pretty = TRUE), "\n")
