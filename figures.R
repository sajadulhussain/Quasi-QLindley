# Figures (base R graphics, PDF output).
# Requires ../../output/data1_results.json, ../../output/data1_profile_p.csv and
# ../../data/dataset1.csv (run data1_analysis.R first).
library(jsonlite)
mql <- new.env(); sys.source("mql.R", envir = mql)
C <- new.env(); sys.source("competitors.R", envir = C)

FIG <- "../../figures/"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
cols <- hcl.colors(101, "viridis")[c(1, 22, 44, 65, 86)]   # viridis on [0, 0.85]
RED <- "#d62728"                                           # matplotlib "C3"
open_pdf <- function(file, w, h) pdf(paste0(FIG, file), width = w, height = h, family = "serif", pointsize = 9)
setup <- function() par(mar = c(3, 3.3, 0.6, 0.6), mgp = c(1.9, 0.5, 0), tcl = -0.3, bty = "l", las = 1)
rd <- function(path) fromJSON(path, simplifyVector = TRUE, simplifyDataFrame = FALSE, simplifyMatrix = FALSE)

# Figure 1: density and hazard, mu = 1
x <- seq(0, 4, length.out = 600); P <- c(0, 0.25, 0.5, 0.75, 1)
dens <- sapply(P, function(p) exp(mql$logpdf(x, 1, p)))
haz <- sapply(P, function(p) { e <- 2 - p; e * (p + (1 - p) * e * x) / (1 + (1 - p) * e * x) })
open_pdf("fig_density_hazard.pdf", 6.6, 2.5); par(mfrow = c(1, 2)); setup()
matplot(x, dens, type = "l", lty = 1, lwd = 1.4, col = cols,
        xlab = expression(italic(y)), ylab = expression(italic(f)(italic(y) * ";" ~ 1 * "," ~ italic(p))))
legend("topright", legend = as.expression(lapply(P, function(p) bquote(italic(p) == .(p)))),
       col = cols, lty = 1, lwd = 1.4, bty = "n", cex = 8 / 9)
matplot(x, haz, type = "l", lty = 1, lwd = 1.4, col = cols,
        xlab = expression(italic(y)), ylab = expression(italic(h)(italic(y) * ";" ~ 1 * "," ~ italic(p))))
invisible(dev.off())

# Figure 2: (CV, skewness) plane
d <- rd("../../output/data1_results.json")$desc
open_pdf("fig_shape_region.pdf", 4.2, 3.0); setup()
plot(NA, xlim = c(0.3, 1.5), ylim = c(0.5, 3.2), xlab = "Coefficient of variation", ylab = "Skewness")
cv <- seq(0.3, 1.5, length.out = 200); lines(cv, 2 * cv, col = "gray35", lwd = 1.1, lty = 2)
k <- seq(0.75, 5, length.out = 400); g1 <- gamma(1 + 1 / k); g2 <- gamma(1 + 2 / k); g3 <- gamma(1 + 3 / k)
cvw <- sqrt(g2 - g1^2) / g1; skw <- (g3 - 3 * g1 * g2 + 2 * g1^3) / (g2 - g1^2)^1.5
lines(cvw, skw, col = "gray55", lwd = 1.1, lty = 3)
s2 <- seq(0.08, 1.1, length.out = 300); cvl <- sqrt(exp(s2) - 1)
lines(cvl, (exp(s2) + 2) * cvl, col = "gray70", lwd = 1.1, lty = 4)
pp <- seq(0, 1, length.out = 200); mm <- t(sapply(pp, function(p) unlist(mql$moments(1, p))[c("cv", "skew")]))
lines(mm[, 1], mm[, 2], col = RED, lwd = 2.4)
points(c(sqrt(0.5), 1), c(sqrt(2), 2), pch = 16, col = RED, cex = 0.8)
segments(0.36 + 0.06, 1.75, sqrt(0.5), sqrt(2), lwd = 0.5); text(0.36, 1.75, expression("Gamma(2), " * italic(p) == 0), adj = c(0, -0.2), cex = 7.5 / 9)
segments(1.05 + 0.05, 1.55, 1, 2, lwd = 0.5); text(1.05, 1.55, expression("Exponential, " * italic(p) == 1), adj = c(0, 1.1), cex = 7.5 / 9)
points(d$cv, d$skew, pch = 17, col = "black", cex = 0.9)
legend("bottomright", bty = "n", cex = 7.5 / 9,
       legend = c("Gamma", "Weibull", "Lognormal", expression("MQL, " * 0 <= {italic(p) <= 1}), "Dataset 1"),
       col = c("gray35", "gray55", "gray70", RED, "black"), lty = c(2, 3, 4, 1, NA),
       lwd = c(1.1, 1.1, 1.1, 2.4, NA), pch = c(NA, NA, NA, NA, 17))
invisible(dev.off())

# Figure 3: Dataset 1
y <- read.csv("../../data/dataset1.csv")$y; res <- rd("../../output/data1_results.json")
th <- setNames(lapply(res$fits, function(r) as.numeric(r$theta)), sapply(res$fits, `[[`, "model"))
xx <- seq(0.01, 40, length.out = 400)
spec <- list(list("MQL", 1, RED), list("GE", 2, "gray30"), list("Weibull", 3, "gray30"), list("Lindley", 4, "gray55"))
curves <- sapply(spec, function(s) exp(C$MODELS[[s[[1]]]]$logpdf(xx, th[[s[[1]]]])))
open_pdf("fig_data1.pdf", 7.0, 2.4); par(mfrow = c(1, 3)); setup()
h <- hist(y, breaks = seq(min(y), max(y), length.out = 15), plot = FALSE)
plot(h, freq = FALSE, col = "gray88", border = "gray60", main = "", xlim = c(0, 40),
     ylim = c(0, max(h$density, curves[is.finite(curves)])), xlab = "Waiting time (min)", ylab = "Density")
for (j in seq_along(spec)) lines(xx, curves[, j], lty = spec[[j]][[2]], col = spec[[j]][[3]], lwd = 1.3)
legend("topright", legend = c("MQL", "GE", "Weibull", "Lindley"), lty = 1:4,
       col = c(RED, "gray30", "gray30", "gray55"), lwd = 1.3, bty = "n", cex = 6.5 / 9, seg.len = 1.8)
ys <- sort(y); emp <- 1 - seq_along(y) / length(y)
plot(ys, emp, type = "s", lwd = 0.9, xlim = c(0, 40), ylim = c(0, 1), xlab = "Waiting time (min)", ylab = "Survival")
lines(xx, 1 - C$MODELS$MQL$cdf(xx, th$MQL), col = RED, lwd = 1.3)
lines(xx, 1 - C$MODELS$Lindley$cdf(xx, th$Lindley), col = "gray55", lty = 4, lwd = 1.2)
legend("topright", legend = c("Empirical", "MQL", "Lindley"), col = c("black", RED, "gray55"),
       lty = c(1, 1, 4), lwd = c(0.9, 1.3, 1.2), bty = "n", cex = 7 / 9)
pr <- read.csv("../../output/data1_profile_p.csv")
plot(pr$p, 2 * (pr$profile_ll - max(pr$profile_ll)), type = "l", col = RED, lwd = 1.3, ylim = c(-12, 0.5),
     xlab = expression(italic(p)), ylab = expression(2 * "{" * italic(l)[p](italic(p)) - italic(l)[p](hat(italic(p))) * "}"))
abline(h = -qchisq(0.95, 1), col = "gray50", lwd = 0.8, lty = 2)
invisible(dev.off())
cat("figures done\n")
