## =============================================================================
##  Univariate applications (complete samples): Datasets 1-3
##  For each dataset: descriptive statistics, boundary diagnostics, ML fits of the
##  MQL model and competitors, AIC/BIC, KS/CvM/AD with parametric-bootstrap p-values,
##  likelihood ratio tests for the nested sub-models, profile-likelihood CIs.
##  Run:  Rscript univariate_applications.R
## =============================================================================
source("mql_functions.R")

datasets <- list(
  Dataset1 = "../../data/dataset1.csv",   # bank waiting times (Ghitany et al., 2008)
  Dataset2 = "../../data/dataset2.csv",   # breast cancer survival times (Lee, 1992) -- add file
  Dataset3 = "../../data/dataset3.csv"    # Karachi annual maximum precipitation -- add file
)
B_gof  <- 999        # bootstrap replicates for GOF p-values and the exponential LRT
out_dir <- "../../output/univariate"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(20261121)

uni_models <- c(MODELS[c("MQL", "Gamma2", "Gamma", "GE", "Weibull", "Lognormal", "LogLogistic", "Lindley", "Exp")],
                MODELS_UNI[c("PowerLindley", "QLindley")])

skew <- function(x) { n <- length(x); m <- mean(x); s <- sd(x); n / ((n - 1) * (n - 2)) * sum(((x - m) / s)^3) }
kurt <- function(x) mean((x - mean(x))^4) / mean((x - mean(x))^2)^2

boot_gof <- function(fit, B) {
  obs <- gof_stats(fitted_cdf(fit)); cnt <- c(0, 0, 0); ok <- 0
  for (b in 1:B) {
    yb <- pmax(simulate_fit(fit), 1e-10)
    fb <- try(fit_model(fit$model, yb), silent = TRUE)
    if (inherits(fb, "try-error")) next
    gb <- gof_stats(fitted_cdf(fb)); if (any(!is.finite(gb))) next
    cnt <- cnt + (gb >= obs); ok <- ok + 1
  }
  list(stat = obs, p = (cnt + 1) / (ok + 1))
}

all_res <- list()
for (dn in names(datasets)) {
  if (!file.exists(datasets[[dn]])) { cat("Skipping", dn, "(file not found)\n"); next }
  y <- read.csv(datasets[[dn]])[[1]]; y <- y[is.finite(y) & y > 0]; n <- length(y)
  cat("\n================", dn, " n =", n, "================\n")
  desc <- c(n = n, min = min(y), Q1 = unname(quantile(y, .25)), median = median(y), mean = mean(y),
            Q3 = unname(quantile(y, .75)), max = max(y), sd = sd(y), CV = sd(y) / mean(y),
            skewness = skew(y), kurtosis = kurt(y))
  bd <- mql_boundary_stats(y); print(round(c(desc, bd), 4))

  fits <- lapply(uni_models, function(m) fit_model(m, y))
  tab <- do.call(rbind, lapply(names(fits), function(nm) {
    f <- fits[[nm]]; g <- boot_gof(f, B_gof)
    data.frame(model = f$model$label, npar = f$npar, logLik = f$loglik, AIC = f$AIC, BIC = f$BIC,
               KS = g$stat[1], p_KS = g$p[1], CvM = g$stat[2], p_CvM = g$p[2], AD = g$stat[3], p_AD = g$p[3])
  }))
  tab <- tab[order(tab$AIC), ]; print(tab, digits = 5, row.names = FALSE)

  ## MQL parameters on the natural scale, profile CIs
  mu_hat <- exp(fits$MQL$par[1]); p_hat <- fits$MQL$par["p"]
  prof <- profile_p(y, rep(1, n), matrix(1, n, 1, dimnames = list(NULL, "(Intercept)")))
  ci_p <- profile_ci(prof)
  crit <- qchisq(0.95, 1)
  pl_mu <- function(lmu) -optimize(function(p) -sum(dmql(y, exp(lmu), p, log = TRUE)), c(0, 1))$objective
  g <- function(lmu) 2 * (fits$MQL$loglik - pl_mu(lmu)) - crit
  lm0 <- log(mu_hat)
  ci_mu <- exp(c(uniroot(g, c(lm0 - 2, lm0))$root, uniroot(g, c(lm0, lm0 + 2))$root))
  cat(sprintf("MQL: mu = %.4f [%.4f, %.4f], p = %.4f [%.3f, %.3f]\n", mu_hat, ci_mu[1], ci_mu[2], p_hat, ci_p[1], ci_p[2]))

  ## Likelihood ratio tests
  lrt <- lrt_boundary(fits$MQL, fits$Gamma2, fits$Exp, B = B_gof)
  for (nm in c("Lindley", "QLindley")) {           # interior one-dimensional sub-models -> chi2_1
    s <- 2 * (fits$MQL$loglik - fits[[nm]]$loglik)
    lrt <- rbind(lrt, data.frame(H0 = nm, LR = s, reference = "chi2_1", p.value = pchisq(s, 1, lower.tail = FALSE)))
  }
  print(lrt)

  write.csv(tab, file.path(out_dir, paste0(dn, "_fits.csv")), row.names = FALSE)
  write.csv(lrt, file.path(out_dir, paste0(dn, "_lrt.csv")), row.names = FALSE)
  write_latex_table(tab[, c("model", "npar", "logLik", "AIC", "BIC", "KS", "p_KS", "CvM", "p_CvM", "AD", "p_AD")],
                    file.path(out_dir, paste0("tab_", dn, "_fits.tex")),
                    paste0(dn, ": ML fits, information criteria and goodness-of-fit statistics (parametric-bootstrap $p$-values, $B=", B_gof, "$)."),
                    paste0("tab:", dn), 3)
  all_res[[dn]] <- list(desc = desc, boundary = bd, fits = fits, table = tab, lrt = lrt,
                        mu = c(mu_hat, ci_mu), p = c(p_hat, ci_p), profile = prof)

  pdf(file.path(out_dir, paste0("fig_", dn, ".pdf")), width = 7.5, height = 2.6)
  par(mfrow = c(1, 3), mar = c(4, 4, 1, 1), cex = 0.8)
  hist(y, breaks = "FD", freq = FALSE, col = "grey90", border = "grey60", main = "", xlab = "y")
  xx <- seq(min(y) / 2, max(y), length.out = 400)
  best <- head(setdiff(names(fits)[order(sapply(fits, `[[`, "AIC"))], "MQL"), 2)
  lines(xx, exp(fits$MQL$model$logf(xx, fits$MQL$par[1], fits$MQL$par[-1])), col = "red", lwd = 2)
  for (j in seq_along(best)) {
    f <- fits[[best[j]]]; lines(xx, exp(f$model$logf(xx, f$par[1], f$par[-1])), lty = j + 1)
  }
  legend("topright", c("MQL", best), col = c("red", "black", "black"), lty = c(1, 2, 3), bty = "n", cex = 0.8)
  plot(ecdf(y), main = "", xlab = "y", ylab = "F(y)", cex = 0.4)
  lines(xx, -expm1(fits$MQL$model$logS(xx, fits$MQL$par[1], fits$MQL$par[-1])), col = "red", lwd = 2)
  plot(prof$p, 2 * (prof$profile_loglik - max(prof$profile_loglik)), type = "l", lwd = 2, xlab = "p",
       ylab = "2{l_p(p) - l_p(p_hat)}", ylim = c(-12, 0.5)); abline(h = -crit, lty = 2)
  dev.off()
}
saveRDS(all_res, file.path(out_dir, "univariate_results.rds"))
