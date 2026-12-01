## =============================================================================
## Figure 1: attainable (CV, skewness) pairs
## =============================================================================
FIG <- "../../figures/"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

## --- MQL(1, p): CV and skewness from E(Y^r) = r! (1 + (1-p) r) / eta^r
mql_shape <- function(p) {
  eta <- 2 - p
  m <- sapply(1:3, function(r) factorial(r) * (1 + (1 - p) * r) / eta^r)
  v <- m[2] - m[1]^2
  c(cv = sqrt(v) / m[1], skew = (m[3] - 3 * m[1] * m[2] + 2 * m[1]^3) / v^1.5)
}
pp  <- seq(0, 1, length.out = 200)
mql <- t(sapply(pp, mql_shape))

## --- Gamma: skewness = 2 * CV
cv_g <- seq(0.3, 1.5, length.out = 200)

## --- Weibull, shape k
k  <- seq(0.75, 5, length.out = 400)
g1 <- gamma(1 + 1 / k); g2 <- gamma(1 + 2 / k); g3 <- gamma(1 + 3 / k)
cv_w <- sqrt(g2 - g1^2) / g1
sk_w <- (g3 - 3 * g1 * g2 + 2 * g1^3) / (g2 - g1^2)^1.5

## --- Lognormal, sigma^2 = s2
s2   <- seq(0.08, 1.1, length.out = 300)
cv_l <- sqrt(exp(s2) - 1)
sk_l <- (exp(s2) + 2) * cv_l

## --- Dataset 1: sample CV and bias-adjusted skewness
skew_adj <- function(x) {
  n <- length(x); z <- (x - mean(x)) / sd(x)
  n / ((n - 1) * (n - 2)) * sum(z^3)
}
d1_file <- "../../data/dataset1.csv"
if (file.exists(d1_file)) {
  y1 <- read.csv(d1_file)[[1]]
  d1 <- c(cv = sd(y1) / mean(y1), skew = skew_adj(y1))
} else {
  d1 <- c(cv = 0.7326, skew = 1.4953)        # values reported in the paper
}

## --- plot
draw_fig_shape <- function() {
  op <- par(mar = c(3.8, 4.0, 0.8, 0.8), mgp = c(2.3, 0.7, 0), las = 1, family = "serif")
  on.exit(par(op))
  plot(NA, xlim = c(0.3, 1.5), ylim = c(0.5, 3.2), bty = "l",
       xlab = "Coefficient of variation", ylab = "Skewness", 
	cex.lab=1.5, cex.axis=1.5)
  lines(cv_g, 2 * cv_g, lty = 2, col = "grey35", lwd = 2)
  lines(cv_w, sk_w,     lty = 3, col = "grey55", lwd = 2)
  lines(cv_l, sk_l,     lty = 4, col = "grey70", lwd = 2)
  lines(mql[, "cv"], mql[, "skew"], col = "#D62728", lwd = 3.5)
  points(c(sqrt(0.5), 1), c(sqrt(2), 2), pch = 19, col = "#D62728", cex = 0.9)
  #points(d1["cv"], d1["skew"], pch = 17, cex = 1.1)
  ## endpoint labels (as in the manuscript figure)
  segments(sqrt(0.5), sqrt(2), 0.50, 1.75, lwd = 0.6)
  text(0.36, 1.75, expression("Gamma(2), " * p == 0), adj = c(0, 0), cex = 1.5)
  segments(1, 2, 1.10, 1.62, lwd = 0.6)
  text(1.05, 1.55, expression("Exponential, " * p == 1), adj = c(0, 0), cex = 1.5)
  legend("bottomright", bty = "n", cex = 1.5, seg.len = 2.5,
         legend = c("Gamma", "Weibull", "Lognormal",
                    expression("MQL, " * 0 <= {p <= 1})),
         lty = c(2, 3, 4, 1, NA), lwd = c(2, 2, 2, 3.5, NA),
         col = c("grey35", "grey55", "grey70", "#D62728", "black"),
         pch = c(NA, NA, NA, NA, 17))
}

## --- write the PDF and show it on screen
pdf(file.path(FIG, "fig_shape_region.pdf"), width = 4.2, height = 3.0)
draw_fig_shape()
dev.off()

if (interactive()) draw_fig_shape()





pdf(file.path(FIG, "fig_shape_region.pdf"), width = 4.2, height = 3.0)
draw_fig_shape()
dev.off()

if (interactive()) draw_fig_shape()          # also show it on screen


