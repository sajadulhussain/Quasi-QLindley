## =============================================================================
##  MQL regression application: censored lifetimes with covariates
##  Produces every table and figure needed for Section 7 of the manuscript.
##
##  INPUT: a CSV file with one row per subject containing
##     - a positive time variable
##     - an event indicator (1 = event observed, 0 = right censored)
##     - covariates
##  Edit the CONFIGURATION block below and run:  Rscript regression_application.R
## =============================================================================
source("mql_functions.R")

## ----------------------------------------------------------------- CONFIGURATION
cfg <- list(
  data_file   = "regression_data.csv",   # <- your data
  time_var    = "time",
  status_var  = "status",                           # 1 = event, 0 = censored
  formula_mu  = ~ x1 + x2,                          # covariates for log(mu)
  formula_p   = ~ 1,                                # use e.g. ~ x2 to model logit(p) (optional extension)
  time_scale  = 1,                                  # e.g. 1/30.44 to convert days to months
  B_boot      = 199,                                # bootstrap replicates for the H0: p = 1 test (0 = skip)
  out_dir     = "regression",
  seed        = 2026
)
## Example with the 'veteran' data of the survival package (Kalbfleisch & Prentice):
data(veteran)
write.csv(veteran, "regression_data.csv", row.names = FALSE)
cfg$formula_mu <- ~ trt + celltype + karno + age + prior
time_var = "time"
status_var = "status"
## -----------------------------------------------------------------------------

dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(cfg$seed)
dat <- read.csv(cfg$data_file)
dat <- dat[complete.cases(dat[, c(cfg$time_var, cfg$status_var, all.vars(cfg$formula_mu), all.vars(cfg$formula_p))]), ]
y     <- dat[[cfg$time_var]] * cfg$time_scale
delta <- as.numeric(dat[[cfg$status_var]])
stopifnot(all(y > 0), all(delta %in% c(0, 1)))
X <- model.matrix(cfg$formula_mu, data = dat)
Z <- model.matrix(cfg$formula_p,  data = dat)

cat(sprintf("n = %d, events = %d, censoring = %.1f%%\n", length(y), sum(delta), 100 * mean(delta == 0)))
cat("Boundary diagnostics on the events (indicative only):\n"); print(mql_boundary_stats(y[delta == 1]))

## ----------------------------------------------------------------- 1. fit all models
reg_models <- c("MQL", "Gamma2", "Exp", "Gamma", "Weibull", "Lognormal", "LogLogistic", "GE", "Lindley")
fits <- lapply(reg_models, function(nm) {
  cat("fitting", nm, "...\n"); fit_model(MODELS[[nm]], y, delta, X)
})
names(fits) <- reg_models
if (ncol(Z) > 1) {
  cat("fitting MQL with logit(p) = Z delta ...\n")
  m_pz <- make_MQL_pz(Z)
  p_start <- min(max(fits$MQL$par["p"], 0.02), 0.98)
  fits$MQL_pz <- fit_model(m_pz, y, delta, X, sh_start = c(qlogis(p_start), rep(0, ncol(Z) - 1)))
}

## Optional: generalized gamma (contains Weibull, lognormal and gamma) if flexsurv is installed
if (requireNamespace("flexsurv", quietly = TRUE)) {
  fdat <- data.frame(y = y, delta = delta, dat)
  fg <- try(flexsurv::flexsurvreg(update(cfg$formula_mu, survival::Surv(y, delta) ~ .), data = fdat, dist = "gengamma"),
            silent = TRUE)
  if (!inherits(fg, "try-error")) gengamma_row <- data.frame(model = "Generalized gamma (flexsurv)", npar = fg$npars,
      logLik = fg$loglik, AIC = fg$AIC, BIC = -2 * fg$loglik + log(length(y)) * fg$npars)
}

## ----------------------------------------------------------------- 2. model comparison
cmp <- do.call(rbind, lapply(fits, function(f) data.frame(model = f$model$label, npar = f$npar,
          logLik = f$loglik, AIC = f$AIC, BIC = f$BIC, AICc = f$AICc, converged = f$convergence == 0)))
if (exists("gengamma_row")) cmp <- rbind(cmp, cbind(gengamma_row, AICc = NA, converged = TRUE))
cmp <- cmp[order(cmp$AIC), ]
cmp$dAIC <- cmp$AIC - min(cmp$AIC)
print(cmp, digits = 6, row.names = FALSE)
write.csv(cmp, file.path(cfg$out_dir, "model_comparison.csv"), row.names = FALSE)
write_latex_table(cmp[, c("model", "npar", "logLik", "AIC", "BIC", "dAIC")], file.path(cfg$out_dir, "tab_model_comparison.tex"),
                  "Censored regression models: maximized log-likelihood and information criteria.", "tab:reg-comparison", 2)

## ----------------------------------------------------------------- 3. MQL estimates
ct <- coef_table(fits$MQL); print(ct, digits = 4)
write.csv(ct, file.path(cfg$out_dir, "mql_coefficients.csv"))
eff <- effects_table(fits$MQL); print(eff, digits = 4)
write.csv(eff, file.path(cfg$out_dir, "mql_effects.csv"), row.names = FALSE)
tab_mql <- data.frame(term = rownames(ct), estimate = ct$estimate, se = ct$se, z = ct$z, p.value = ct$p.value,
                      exp_est = c(eff$exp_gamma, rep(NA, nrow(ct) - nrow(eff))),
                      lower = c(eff$lower, rep(NA, nrow(ct) - nrow(eff))),
                      upper = c(eff$upper, rep(NA, nrow(ct) - nrow(eff))))
write_latex_table(tab_mql, file.path(cfg$out_dir, "tab_mql_estimates.tex"),
                  "MQL regression: estimates, standard errors and multiplicative effects $e^{\\gamma_j}$ on the mean (95\\% Wald CI).",
                  "tab:reg-mql", 3)
## Competitor coefficient tables (for the Supplementary Material)
for (nm in setdiff(names(fits), "MQL"))
  write.csv(coef_table(fits[[nm]]), file.path(cfg$out_dir, paste0("coef_", nm, ".csv")))

## ----------------------------------------------------------------- 4. tests on p
prof <- profile_p(y, delta, X)
ci_p <- profile_ci(prof)
cat(sprintf("p_hat = %.4f; 95%% profile-likelihood CI for p: [%.3f, %.3f]\n", fits$MQL$par["p"], ci_p[1], ci_p[2]))
write.csv(prof, file.path(cfg$out_dir, "profile_p.csv"), row.names = FALSE)
lrt <- lrt_boundary(fits$MQL, fits$Gamma2, fits$Exp, B = cfg$B_boot, seed = cfg$seed)
if (!is.null(fits$MQL_pz)) {
  s <- 2 * (fits$MQL_pz$loglik - fits$MQL$loglik); df <- ncol(Z) - 1
  lrt <- rbind(lrt, data.frame(H0 = "p constant (vs logit(p) = Z delta)", LR = s,
                               reference = paste0("chi2_", df), p.value = pchisq(s, df, lower.tail = FALSE)))
}
print(lrt)
write.csv(lrt, file.path(cfg$out_dir, "lrt_tests.csv"), row.names = FALSE)
write_latex_table(lrt, file.path(cfg$out_dir, "tab_lrt.tex"), "Likelihood ratio tests for the mixing parameter $p$.", "tab:reg-lrt", 3)

## ----------------------------------------------------------------- 5. residual diagnostics
rq <- quantile_residuals(fits$MQL, seed = cfg$seed)
cs <- lapply(fits, coxsnell_residuals)
sw <- shapiro.test(rq[seq_len(min(length(rq), 5000))])
cat(sprintf("Quantile residuals (MQL): mean = %.3f, sd = %.3f, Shapiro-Wilk p = %.3f\n", mean(rq), sd(rq), sw$p.value))

## simulated envelope for the QQ plot of quantile residuals (MQL), censoring from reverse KM
env_B <- 99
env <- replicate(env_B, {
  k <- ncol(X); mu <- exp(drop(X %*% fits$MQL$par[1:k]))
  tb <- rmql(length(y), mu, fits$MQL$par["p"]); cb <- draw_censoring(y, delta, length(y))
  yb <- pmin(tb, cb); db <- as.numeric(tb <= cb)
  fb <- try(fit_model(MODELS$MQL, yb, db, X), silent = TRUE)
  if (inherits(fb, "try-error")) rep(NA, length(y)) else sort(quantile_residuals(fb, seed = sample.int(1e6, 1)))
})
env_lo <- apply(env, 1, quantile, 0.025, na.rm = TRUE); env_hi <- apply(env, 1, quantile, 0.975, na.rm = TRUE)

pdf(file.path(cfg$out_dir, "fig_reg_residuals.pdf"), width = 7.5, height = 2.8)
par(mfrow = c(1, 3), mar = c(4, 4, 1.5, 1), cex = 0.8)
## (a) QQ plot with envelope
qq <- qnorm(ppoints(length(rq)))
plot(qq, sort(rq), pch = 16, cex = 0.5, xlab = "Standard normal quantiles", ylab = "Quantile residuals", main = "(a) MQL")
lines(qq, env_lo, lty = 2, col = "grey40"); lines(qq, env_hi, lty = 2, col = "grey40"); abline(0, 1, col = "grey60")
## (b) Cox-Snell residuals: KM of residuals vs unit exponential (MQL)
km <- survival::survfit(survival::Surv(cs$MQL, delta) ~ 1)
plot(km$time, -log(km$surv), type = "s", xlab = "Cox-Snell residual", ylab = "Cumulative hazard", main = "(b) MQL")
abline(0, 1, col = "grey50", lty = 2)
## (c) Cox-Snell for the best competitors
best <- head(setdiff(names(fits)[order(sapply(fits, `[[`, "AIC"))], c("MQL", "MQL_pz")), 3)
plot(NA, xlim = c(0, max(unlist(cs))), ylim = c(0, max(unlist(cs))), xlab = "Cox-Snell residual",
     ylab = "Cumulative hazard", main = "(c) Competitors")
for (j in seq_along(best)) {
  kmj <- survival::survfit(survival::Surv(cs[[best[j]]], delta) ~ 1)
  lines(kmj$time, -log(kmj$surv), type = "s", lty = j, col = gray(0.15 * j))
}
abline(0, 1, col = "grey50", lty = 3); legend("topleft", best, lty = seq_along(best), bty = "n", cex = 0.8)
dev.off()

## profile likelihood plot for p
pdf(file.path(cfg$out_dir, "fig_reg_profile_p.pdf"), width = 3.6, height = 2.8)
par(mar = c(4, 4, 1, 1), cex = 0.8)
plot(prof$p, 2 * (prof$profile_loglik - max(prof$profile_loglik)), type = "l", lwd = 2,
     xlab = "p", ylab = "2{l_p(p) - l_p(p_hat)}", ylim = c(-12, 0.5))
abline(h = -qchisq(0.95, 1), lty = 2, col = "grey50")
dev.off()

## fitted survival curves: KM vs MQL for groups of a binary/factor covariate (first non-intercept factor, if any)
fac <- names(Filter(function(v) is.factor(v) || is.character(v) || length(unique(v)) <= 4, dat[all.vars(cfg$formula_mu)]))
if (length(fac) > 0) {
  g <- factor(dat[[fac[1]]])
  pdf(file.path(cfg$out_dir, "fig_reg_km_vs_mql.pdf"), width = 4, height = 3)
  par(mar = c(4, 4, 1, 1), cex = 0.8)
  kmg <- survival::survfit(survival::Surv(y, delta) ~ g)
  plot(kmg, lty = seq_along(levels(g)), xlab = "Time", ylab = "Survival")
  tt <- seq(0, max(y), length.out = 300); k <- ncol(X)
  mu_i <- exp(drop(X %*% fits$MQL$par[1:k]))
  for (j in seq_along(levels(g))) {
    idx <- which(g == levels(g)[j])           # marginal fitted survival = average over subjects in group
    Sj <- sapply(tt, function(t) mean(pmql(t, mu_i[idx], fits$MQL$par["p"], lower.tail = FALSE)))
    lines(tt, Sj, col = "red", lty = j)
  }
  legend("topright", paste(fac[1], "=", levels(g)), lty = seq_along(levels(g)), bty = "n", cex = 0.8)
  dev.off()
}

## ----------------------------------------------------------------- 6. save everything
saveRDS(list(cfg = cfg, fits = fits, comparison = cmp, mql = ct, effects = eff, lrt = lrt, profile = prof,
             ci_p = ci_p, quantile_residuals = rq, shapiro = sw), file.path(cfg$out_dir, "regression_results.rds"))
cat("\nDone. Outputs written to", cfg$out_dir, "\n")
sink(file.path(cfg$out_dir, "sessionInfo.txt")); print(sessionInfo()); sink()

