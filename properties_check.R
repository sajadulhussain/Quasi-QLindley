# Checks closed-form expressions (in (p, eta) form) against numerical integration and
# produces the corrected tables for the Supplementary Material.
library(jsonlite)
mql <- new.env(); sys.source("mql.R", envir = mql)

f <- function(x, p, e) e * (p + (1 - p) * e * x) * exp(-e * x)
S <- function(x, p, e) (1 + (1 - p) * e * x) * exp(-e * x)
h <- function(x, p, e) f(x, p, e) / S(x, p, e)
inc_mom <- function(t, r, p, e) {   # int_t^inf x^r f(x) dx
  G <- function(a) gamma(a) * pgamma(e * t, a, lower.tail = FALSE)
  (p * G(r + 1) + (1 - p) * G(r + 2)) / e^r
}
mrl <- function(x, p, e) { q <- 1 - p; (1 + q + q * e * x) / (e * (1 + q * e * x)) }
lev <- function(u, p, e) { q <- 1 - p; (1 + q - (1 + q + q * e * u) * exp(-e * u)) / e }
mit <- function(x, p, e) (x - lev(x, p, e)) / (1 - S(x, p, e))
# Tricomi confluent hypergeometric U(1, b, z) = int_0^inf e^{-z t} (1+t)^{b-2} dt
hyperu1 <- function(b, z) integrate(function(t) exp(-z * t) * (1 + t)^(b - 2), 0, Inf, rel.tol = 1e-12)$value
renyi <- function(k, p, e) {
  q <- 1 - p
  I <- e^k * p^(k + 1) / (q * e) * hyperu1(k + 2, k * p / q)
  log(I) / (1 - k)
}
shannon <- function(p, e) {
  lf <- function(x) log(e) + log(p + (1 - p) * e * x) - e * x
  -integrate(function(x) exp(lf(x)) * lf(x), 0, 60 / e, subdivisions = 200L)$value
}
ss_rel <- function(p1, e1, p2, e2) {   # R = P(X2 < X1), X1 strength, X2 stress
  q1 <- 1 - p1; q2 <- 1 - p2; s <- e1 + e2
  e2 * (p2 / s + (p2 * q1 * e1 + q2 * e2) / s^2 + 2 * q1 * q2 * e1 * e2 / s^3)
}
AI <- function(x, p, e) x * h(x, p, e) / (-log(S(x, p, e)))
quad <- function(g, a, b) integrate(g, a, b, rel.tol = 1e-10)$value

checks <- list()
p <- 0.35; e <- 0.8
for (r in 1:3) for (t in c(0, 0.7, 2.5)) {
  num <- quad(function(x) x^r * f(x, p, e), t, Inf)
  checks[[sprintf("incmom r=%d t=%s", r, t)]] <- abs(num - inc_mom(t, r, p, e))
}
for (x in c(0.1, 1, 4)) {
  num <- quad(function(t) S(t, p, e), x, Inf) / S(x, p, e); checks[[paste("mrl", x)]] <- abs(num - mrl(x, p, e))
  num <- quad(function(t) 1 - S(t, p, e), 0, x) / (1 - S(x, p, e)); checks[[paste("mit", x)]] <- abs(num - mit(x, p, e))
}
for (k in c(0.5, 2, 3.5)) {
  num <- log(quad(function(x) f(x, p, e)^k, 0, Inf)) / (1 - k); checks[[paste("renyi", k)]] <- abs(num - renyi(k, p, e))
}
inner <- function(x1) sapply(x1, function(a) quad(function(x2) f(x2, 0.7, 0.6), 0, a))
num <- quad(function(x1) f(x1, 0.2, 1.1) * inner(x1), 0, Inf)
checks[["stress-strength"]] <- abs(num - ss_rel(0.2, 1.1, 0.7, 0.6))
# mode
for (pp in c(0.1, 0.3, 0.49)) {
  xm <- (1 - 2 * pp) / ((1 - pp) * e); grid <- seq(0, 10, length.out = 200001)
  checks[[paste0("mode p=", pp)]] <- abs(grid[which.max(f(grid, pp, e))] - xm)
}
# hazard derivative eta^2 q^2 / D^2
x0 <- 1.3; q <- 1 - p; dh <- (h(x0 + 1e-6, p, e) - h(x0 - 1e-6, p, e)) / 2e-6
checks[["h'"]] <- abs(dh - e^2 * q^2 / (1 + q * e * x0)^2)
cat(toJSON(checks, auto_unbox = TRUE, pretty = TRUE, digits = NA), "\n")
stopifnot(max(unlist(checks)) < 1e-4)

# ------------------- tables in (mu, p), mu = 1 (results for other mu follow by scaling)
P <- c(0.1, 0.3, 0.5, 0.7, 0.9); tabs <- list()
tabs$moments <- lapply(P, function(pp) c(pp, unlist(mql$moments(1.0, pp)[c("var", "cv", "skew", "kurt")])))
X <- c(0.25, 0.5, 1, 2, 3)
tabs$mrl <- lapply(P, function(pp) c(pp, sapply(c(0, X), function(x) mrl(x, pp, 2 - pp))))
tabs$mit <- lapply(P, function(pp) c(pp, sapply(X, function(x) mit(x, pp, 2 - pp))))
tabs$ai <- lapply(P, function(pp) c(pp, sapply(X, function(x) AI(x, pp, 2 - pp))))
tabs$renyi <- lapply(P, function(pp) c(pp, sapply(c(0.5, 2, 3), function(k) renyi(k, pp, 2 - pp)), shannon(pp, 2 - pp)))
U <- c(0.90, 0.95, 0.99); rows <- list()
for (pp in P) {
  e_ <- 2 - pp
  for (u in U) {
    v <- mql$quantile(u, 1.0, pp)
    tv <- v + mrl(v, pp, e_)
    m2 <- inc_mom(v, 2, pp, e_) / (1 - u)
    rows[[length(rows) + 1]] <- c(pp, u, v, tv, m2 - tv^2)
  }
}
tabs$risk <- rows
tabs$ss <- unlist(lapply(c(0.1, 0.5, 0.9), function(p1) lapply(c(0.1, 0.5, 0.9), function(p2)
  c(p1, p2, ss_rel(p1, 2 - p1, p2, (2 - p2) / 2.0)))), recursive = FALSE)
for (nm in names(tabs)) tabs[[nm]] <- lapply(tabs[[nm]], unname)
dir.create("../../output", showWarnings = FALSE, recursive = TRUE)
write_json(tabs, "../../output/supp_tables.json", digits = NA, pretty = TRUE)
cat("tables written\n")
