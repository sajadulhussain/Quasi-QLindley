# Write LaTeX tables from the JSON outputs.
library(jsonlite)
O <- "../../output/"; TD <- paste0(O, "tables/"); dir.create(TD, showWarnings = FALSE, recursive = TRUE)
f <- function(x, d = 3) sprintf(paste0("%.", d, "f"), x)
pct <- function(x) sprintf("%.1f", 100 * x)
wr <- function(name, s) cat(s, file = paste0(TD, name))
rd <- function(path) fromJSON(path, simplifyVector = TRUE, simplifyDataFrame = FALSE, simplifyMatrix = FALSE)
EOL <- r"(\\)"
row_ <- function(cells) paste0(paste(cells, collapse = " & "), EOL)

# ---------------------------------------------------------------- Study 1
s1 <- rd(paste0(O, "sim1_R2000.json"))
sim1_table <- function(rows, caption, label) {
  out <- c(r"(\begin{table}[t])", r"(\centering)", r"(\small)", r"(\setlength{\tabcolsep}{4.5pt})",
           paste0(r"(\caption{)", caption, "}"), paste0(r"(\label{)", label, "}"),
           r"(\begin{tabular}{rr rrrr rrr rr})", r"(\toprule)",
           r"(& & \multicolumn{2}{c}{ML, $\hat p$} & \multicolumn{2}{c}{MPS, $\hat p$} & \multicolumn{3}{c}{Coverage (\%)} & \multicolumn{2}{c}{ML on boundary (\%)}\\)",
           r"(\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-9}\cmidrule(lr){10-11})",
           r"($p$ & $n$ & Bias & RMSE & Bias & RMSE & Prof.\ $p$ & Prof.\ $\mu$ & Wald $\log\mu$ & $\hat p=0$ & $\hat p=1$\\)",
           r"(\midrule)")
  last <- NULL
  for (r in rows) {
    if (!is.null(last) && r$p != last) out <- c(out, r"(\addlinespace)")
    out <- c(out, row_(c(if (is.null(last) || r$p != last) f(r$p, 1) else "", as.character(r$n),
                         f(r$ml_bias_p), f(r$ml_rmse_p), f(r$mps_bias_p), f(r$mps_rmse_p),
                         pct(r$cov_prof_p), pct(r$cov_prof_mu), pct(r$cov_wald_mu),
                         pct(r$freq_p0), pct(r$freq_p1))))
    last <- r$p
  }
  out <- c(out, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})")
  paste(out, collapse = "\n")
}
wr("tab_sim1.tex", sim1_table(Filter(function(r) any(abs(r$p - c(0.1, 0.5, 0.9)) < 1e-9), s1),
   r"(Study 1 ($\mu=1$, 2000 replicates): bias and RMSE of $\hat p$, coverage of nominal 95\% intervals, and percentage of ML estimates on each boundary.)", "tab:sim1"))
wr("tab_sim1_full.tex", sim1_table(s1, r"(Study 1, all scenarios ($\mu=1$, 2000 replicates). Columns as in Table~1 of the main text.)", "tab:s-sim1"))
# mu part (supplement)
out <- c(r"(\begin{table}[t])", r"(\centering)", r"(\small)",
         r"(\caption{Study 1: bias and RMSE of the ML and MPS estimators of $\mu$ ($\mu=1$).})",
         r"(\label{tab:s-sim1mu})", r"(\begin{tabular}{rr rr rr})", r"(\toprule)",
         r"(& & \multicolumn{2}{c}{ML} & \multicolumn{2}{c}{MPS}\\)",
         r"(\cmidrule(lr){3-4}\cmidrule(lr){5-6})", r"($p$ & $n$ & Bias & RMSE & Bias & RMSE\\)", r"(\midrule)")
last <- NULL
for (r in s1) {
  if (!is.null(last) && r$p != last) out <- c(out, r"(\addlinespace)")
  out <- c(out, row_(c(if (is.null(last) || r$p != last) f(r$p, 1) else "", as.character(r$n),
                       f(r$ml_bias_mu), f(r$ml_rmse_mu), f(r$mps_bias_mu), f(r$mps_rmse_mu))))
  last <- r$p
}
out <- c(out, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})"); wr("tab_sim1_mu.tex", paste(out, collapse = "\n"))

# ---------------------------------------------------------------- Study 2
s2 <- rd(paste0(O, "sim2_R5000.json"))
ns <- sort(unique(sapply(s2, `[[`, "n"))); ps <- sort(unique(sapply(s2, `[[`, "p")))
out <- c(r"(\begin{table}[t])", r"(\centering)", r"(\small)",
         r"(\caption{Study 2 (5000 replicates): rejection rates (\%) at nominal level 5\% of the LR tests of $H_0\!:p=0$ and $H_0\!:p=1$, using the $\frac12\chi^2_0+\frac12\chi^2_1$ ($\bar\chi^2$) and $\chi^2_1$ references. Rows with $p=0$ (left block) and $p=1$ (right block) give empirical sizes.})",
         r"(\label{tab:sim2})", r"(\begin{tabular}{rr rr rr})", r"(\toprule)",
         r"(& & \multicolumn{2}{c}{$H_0\!:p=0$} & \multicolumn{2}{c}{$H_0\!:p=1$}\\)", r"(\cmidrule(lr){3-4}\cmidrule(lr){5-6})",
         r"(True $p$ & $n$ & $\bar\chi^2$ & $\chi^2_1$ & $\bar\chi^2$ & $\chi^2_1$\\)", r"(\midrule)")
last <- NULL
for (p in ps) for (n in ns) {
  r <- Filter(function(z) z$p == p && z$n == n, s2)[[1]]
  if (!is.null(last) && p != last) out <- c(out, r"(\addlinespace)")
  out <- c(out, row_(c(if (is.null(last) || p != last) f(p, 1) else "", as.character(n),
                       pct(r$rej_p0_chibar), pct(r$rej_p0_chi1), pct(r$rej_p1_chibar), pct(r$rej_p1_chi1))))
  last <- p
}
out <- c(out, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})"); wr("tab_sim2.tex", paste(out, collapse = "\n"))

# ---------------------------------------------------------------- Study 3
s3 <- rd(paste0(O, "sim3_R1000.json"))
sim3_table <- function(caption, label) {
  out <- c(r"(\begin{table}[t])", r"(\centering)", r"(\small)", paste0(r"(\caption{)", caption, "}"),
           paste0(r"(\label{)", label, "}"),
           r"(\begin{tabular}{rrr r rrrr rrr})", r"(\toprule)",
           r"(& & & & \multicolumn{4}{c}{RMSE} & \multicolumn{3}{c}{Coverage of 95\% Wald CI (\%)}\\)",
           r"(\cmidrule(lr){5-8}\cmidrule(lr){9-11})",
           r"($p$ & Cens. & $n$ & obs.\ cens.\ (\%) & $\gamma_0$ & $\gamma_1$ & $\gamma_2$ & $p$ & $\gamma_0$ & $\gamma_1$ & $\gamma_2$\\)",
           r"(\midrule)")
  lastp <- lastc <- NULL
  for (r in s3) {
    newblock <- is.null(lastc) || r$cens != lastc || r$p != lastp
    if (!is.null(lastc) && newblock) out <- c(out, r"(\addlinespace)")
    out <- c(out, row_(c(if (is.null(lastp) || r$p != lastp) f(r$p, 1) else "",
                         if (newblock) pct(r$cens) else "",
                         as.character(r$n), pct(r$obs_cens), f(r$rmse), pct(r$cover))))
    lastp <- r$p; lastc <- r$cens
  }
  out <- c(out, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})")
  paste(out, collapse = "\n")
}
wr("tab_sim3.tex", sim3_table(r"(Study 3 (1000 replicates): censored $\MQL$ regression with $\bm\gamma=(0.5,0.5,-0.4)^\top$. RMSE of the ML estimators and coverage of 95\% Wald intervals for $\bm\gamma$.)", "tab:sim3"))
out <- c(r"(\begin{table}[t])", r"(\centering)", r"(\small)",
         r"(\caption{Study 3: bias of the ML estimators and percentage of estimates $\hat p$ on the boundary.})",
         r"(\label{tab:s-sim3})", r"(\begin{tabular}{rrr rrrr rr})", r"(\toprule)",
         r"($p$ & Cens.\ (\%) & $n$ & $\gamma_0$ & $\gamma_1$ & $\gamma_2$ & $p$ & $\hat p=0$ (\%) & $\hat p=1$ (\%)\\)", r"(\midrule)")
for (r in s3) out <- c(out, row_(c(f(r$p, 1), pct(r$cens), as.character(r$n), f(r$bias), pct(r$freq_p0), pct(r$freq_p1))))
out <- c(out, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})"); wr("tab_sim3_bias.tex", paste(out, collapse = "\n"))

# ---------------------------------------------------------------- Dataset 1
d <- rd(paste0(O, "data1_results.json"))
names_ <- c(MQL = r"($\MQL(\mu,p)$)", Gamma2 = "Gamma(2)", Gamma = "Gamma", GE = r"(Gen.\ exponential)", Weibull = "Weibull",
            PowerLindley = "Power Lindley", Lindley = "Lindley", Lognormal = "Lognormal", QLindley = "QLindley", Exp = "Exponential")
par_str <- function(m, t) {
  switch(m,
    MQL = paste0(r"($\hat\mu=)", f(t[1]), r"($, $\hat p=)", f(t[2]), "$"),
    Gamma2 = paste0(r"($\hat\mu=)", f(2 / t[1]), "$"),
    Exp = paste0(r"($\hat\mu=)", f(1 / t[1]), "$"),
    Gamma = paste0("shape $", f(t[1]), "$, rate $", f(t[2], 4), "$"),
    GE = paste0(r"($\hat\alpha=)", f(t[1]), r"($, $\hat\lambda=)", f(t[2], 4), "$"),
    Weibull = paste0("shape $", f(t[1]), "$, scale $", f(t[2]), "$"),
    PowerLindley = paste0(r"($\hat\alpha=)", f(t[1]), r"($, $\hat\beta=)", f(t[2], 4), "$"),
    Lindley = paste0(r"($\hat\theta=)", f(t[1], 4), "$"),
    Lognormal = paste0(r"($\hat m=)", f(t[1]), r"($, $\hat s=)", f(t[2]), "$"),
    QLindley = paste0(r"($\hat\eta=)", f(t[1], 4), "$"))
}
k <- c(MQL = 2, Gamma2 = 1, Gamma = 2, GE = 2, Weibull = 2, PowerLindley = 2, Lindley = 1, Lognormal = 2, QLindley = 1, Exp = 1)
rows <- d$fits[order(sapply(d$fits, `[[`, "aic"))]
out <- c(r"(\begin{table}[t])", r"(\centering)", r"(\footnotesize)", r"(\setlength{\tabcolsep}{3.5pt})",
         r"(\caption{Dataset 1 ($n=100$): ML estimates, maximized log-likelihood, AIC, BIC and goodness-of-fit statistics with parametric-bootstrap $p$-values ($B=999$), ordered by AIC.})",
         r"(\label{tab:data1})", r"(\begin{tabular}{l l r r r r rr rr rr})", r"(\toprule)",
         r"(Model & Estimates & $k$ & $\ell$ & AIC & BIC & KS & $p$ & CvM & $p$ & AD & $p$\\)", r"(\midrule)")
for (r in rows) {
  m <- r$model
  out <- c(out, row_(c(names_[[m]], par_str(m, as.numeric(r$theta)), as.character(k[[m]]), f(r$ll, 2), f(r$aic, 2), f(r$bic, 2),
                       f(r$ks), f(r$p_ks), f(r$cvm), f(r$p_cvm), f(r$ad), f(r$p_ad))))
}
lr <- d$lrt
pv <- function(x) if (x < 0.001) "$<0.001$" else f(x)
line1 <- paste0(r"(\multicolumn{12}{l}{LR tests against $\MQL$: )",
                r"(Gamma(2), $\Lambda=)", f(lr$Gamma2$stat, 2), r"($ ($p=)", pv(lr$Gamma2$p), r"($, $\bar\chi^2$); )",
                r"(exponential, $\Lambda=)", f(lr$Exp$stat, 2), r"($ ($p=)", pv(lr$Exp$p), r"($, bootstrap);}\\)")
line2 <- paste0(r"(\multicolumn{12}{l}{\phantom{LR tests against $\MQL$: })",
                r"(Lindley, $\Lambda=)", f(lr$Lindley$stat, 2), r"($ ($p=)", pv(lr$Lindley$p), r"($, $\chi^2_1$); )",
                r"(QLindley, $\Lambda=)", f(lr$QLindley$stat, 2), r"($ ($p=)", pv(lr$QLindley$p), r"($, $\chi^2_1$).}\\)")
out <- c(out, r"(\midrule)", line1, line2, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})")
wr("tab_data1.tex", gsub("$p=$<0.001$$", "$p<0.001$", paste(out, collapse = "\n"), fixed = TRUE))

# ---------------------------------------------------------------- Supplement: property tables
st <- rd(paste0(O, "supp_tables.json"))
simple <- function(rows, head, caption, label, d = 4, first_d = 1) {
  out <- c(r"(\begin{table}[ht])", r"(\centering)", r"(\small)", paste0(r"(\caption{)", caption, "}"),
           paste0(r"(\label{)", label, "}"),
           paste0(r"(\begin{tabular}{)", strrep("r", length(head)), "}"), r"(\toprule)", row_(head), r"(\midrule)")
  for (r in rows) out <- c(out, row_(c(f(r[1], first_d), f(r[-1], d))))
  out <- c(out, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})"); paste(out, collapse = "\n")
}
wr("s_moments.tex", simple(st$moments, c("$p$", "Variance", "CV", "Skewness", "Kurtosis"),
   r"(Variance, coefficient of variation, skewness and kurtosis of $\MQL(1,p)$.)", "tab:s-moments"))
X <- c("0", "0.25", "0.5", "1", "2", "3")
wr("s_mrl.tex", simple(st$mrl, c("$p$", paste0("$m(", X, ")$")), r"(Mean residual life $m(y)$ of $\MQL(1,p)$.)", "tab:s-mrl"))
wr("s_mit.tex", simple(st$mit, c("$p$", paste0(r"($\mathrm{MIT}()", X[-1], ")$")), r"(Mean inactivity time of $\MQL(1,p)$.)", "tab:s-mit"))
wr("s_ai.tex", simple(st$ai, c("$p$", paste0("$A(", X[-1], ")$")), r"(Ageing intensity $A(y)=yh(y)/H(y)$ of $\MQL(1,p)$. All values exceed one, as they must for an IFR law.)", "tab:s-ai"))
wr("s_entropy.tex", simple(st$renyi, c("$p$", "$I_R(0.5)$", "$I_R(2)$", "$I_R(3)$", "Shannon"), r"(R\'enyi and Shannon entropies of $\MQL(1,p)$.)", "tab:s-entropy"))
out <- c(r"(\begin{table}[ht])", r"(\centering)", r"(\small)",
         r"(\caption{Value at risk, tail value at risk (= expected shortfall) and tail variance of $\MQL(1,p)$.})",
         r"(\label{tab:s-risk})", r"(\begin{tabular}{rr rrr})", r"(\toprule)", r"($p$ & $u$ & VaR$_u$ & TVaR$_u$ & TV$_u$\\)", r"(\midrule)")
last <- NULL
for (r in st$risk) {
  if (!is.null(last) && r[1] != last) out <- c(out, r"(\addlinespace)")
  out <- c(out, row_(c(if (is.null(last) || r[1] != last) f(r[1], 1) else "", f(r[2], 2), f(r[3], 4), f(r[4], 4), f(r[5], 4))))
  last <- r[1]
}
out <- c(out, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})"); wr("s_risk.tex", paste(out, collapse = "\n"))
out <- c(r"(\begin{table}[ht])", r"(\centering)", r"(\small)",
         r"(\caption{Stress--strength reliability $R=P(X_2<X_1)$ for strength $X_1\sim\MQL(1,p_1)$ and stress $X_2\sim\MQL(2,p_2)$.})",
         r"(\label{tab:s-ss})", r"(\begin{tabular}{rrr})", r"(\toprule)", r"($p_1$ & $p_2$ & $R$\\)", r"(\midrule)")
for (r in st$ss) out <- c(out, paste0(sprintf("%.1f & %.1f & %.4f", r[1], r[2], r[3]), EOL))
out <- c(out, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})"); wr("s_ss.tex", paste(out, collapse = "\n"))

# units example for beta
out <- c(r"(\begin{table}[ht])", r"(\centering)", r"(\small)",
         r"(\caption{The same distribution ($\mu=10$ minutes, $p=0.3$) in three time units: $(\mu,p)$ transform equivariantly, whereas $\beta$ of the $(\beta,\eta)$ parametrization changes arbitrarily.})",
         r"(\label{tab:s-units})", r"(\begin{tabular}{lrrrr})", r"(\toprule)", r"(Unit & $\mu$ & $p$ & $\eta$ & $\beta$\\)", r"(\midrule)")
for (uc in list(list("minutes", 1.0), list("hours", 1 / 60), list("seconds", 60.0))) {
  mu <- 10 * uc[[2]]; p <- 0.3; e <- (2 - p) / mu; b <- p * e / ((1 - p) * (1 + e))
  out <- c(out, paste0(sprintf("%s & %.4g & %.1f & %.4g & %.4g", uc[[1]], mu, p, e, b), EOL))
}
out <- c(out, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})"); wr("s_units.tex", paste(out, collapse = "\n"))

# ---------------------------------------------------------------- Study 4 (if available)
if (file.exists(paste0(O, "sim4_R1000.json"))) {
  s4 <- rd(paste0(O, "sim4_R1000.json")); M <- c("ML", "MPS", "OLS", "WLS", "CvM", "AD", "MSAD")
  out <- c(r"(\begin{table}[ht])", r"(\centering)", r"(\small)", r"(\setlength{\tabcolsep}{4pt})",
           r"(\caption{Study 4 (1000 replicates, $\mu=1$): RMSE of seven estimators of $p$ (upper block) and of $\mu$ (lower block).})",
           r"(\label{tab:s-sim4})", paste0(r"(\begin{tabular}{rr)", strrep("r", length(M)), "}"), r"(\toprule)",
           row_(c("$p$", "$n$", M)), r"(\midrule)")
  for (key in c("rmse_p", "rmse_mu")) {
    if (key == "rmse_mu") out <- c(out, r"(\midrule)")
    last <- NULL
    for (r in s4) {
      out <- c(out, row_(c(if (is.null(last) || r$p != last) f(r$p, 1) else "", as.character(r$n),
                           sapply(M, function(m) f(r[[m]][[key]])))))
      last <- r$p
    }
  }
  out <- c(out, r"(\bottomrule)", r"(\end{tabular})", r"(\end{table})"); wr("tab_sim4.tex", paste(out, collapse = "\n"))
}
cat("tables written\n")
