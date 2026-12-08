# [AI-generated: GitHub Copilot, 2026-11-23]
# [Prompt summary: share GAM calibration scenarios and fixed-basis T2(k) truths
#  between point-estimate and CI simulation drivers.]

base <- list(rho = 0.5, beta_w = 0.2, engines = c("gam", "bam"),
             f = list(x1 = function(x) sin(2 * pi * x), x2 = function(x) 0.5 * x,
                      x3 = function(x) 0 * x),
             sd = function(d) rep(1, nrow(d)))
scenarios <- list(
  base = base,
  step = modifyList(base, list(engines = "gam", f = list(x1 = function(x) 0.8 * (x > 0.5)))),
  weak_curve = modifyList(base, list(f = list(x2 = function(x) 0.25 * (2 * x - 1)^2))),
  hetero = modifyList(base, list(engines = "gam", sd = function(d) exp(0.4 * d$w + 0.6 * (d$x1 - 0.5))))
)
smooths <- c("x1", "x2", "x3")
params <- c("w", "w0")

gen_data <- function(n, dgp) {
  z1 <- rnorm(n)
  z2 <- dgp$rho * z1 + sqrt(1 - dgp$rho^2) * rnorm(n)
  d <- data.frame(x1 = pnorm(z1), x2 = pnorm(z2), x3 = runif(n),
                  w = rnorm(n), w0 = rnorm(n))
  d$mu <- dgp$f$x1(d$x1) + dgp$f$x2(d$x2) + dgp$f$x3(d$x3) +
    dgp$beta_w * d$w
  d$y <- d$mu + dgp$sd(d) * rnorm(n)
  d
}

gam_formula <- function(k, fx = FALSE) {
  as.formula(sprintf(
    "y ~ s(x1, k = %d, fx = %s) + s(x2, k = %d, fx = %s) + s(x3, k = %d, fx = %s) + w + w0",
    k, fx, k, fx, k, fx
  ))
}

# T2(k) from a large noiseless sample on the same regression-spline basis.
truths <- function(sc, k, N = 2e5, formula = gam_formula(k, fx = TRUE),
                   knots = NULL) {
  set.seed(1)
  dgp <- scenarios[[sc]]
  d <- gen_data(N, dgp)
  b0 <- mgcv::gam(formula, data = d, knots = knots, fit = FALSE)
  X <- b0$X
  fit <- stats::lm.fit(X, d$mu)
  e2 <- dgp$sd(d)^2 + fit$residuals^2
  Ai <- solve(crossprod(X) / N)
  V <- list(par = mean(e2) * Ai,
            rob = Ai %*% (crossprod(X * sqrt(e2)) / N) %*% Ai)
  cols <- c(lapply(b0$smooth, function(s) s$first.para:s$last.para),
            as.list(match(params, b0$term.names)))
  S <- sapply(V, function(v) sapply(cols, function(j) {
    bj <- fit$coefficients[j]
    sqrt(drop(bj %*% solve(v[j, j, drop = FALSE], bj))) *
      if (length(j) == 1) sign(bj) else 1
  }))
  data.frame(scenario = sc, term = c(smooths, params), k = k,
             S_T2 = S[, "par"], S_T2r = S[, "rob"],
             sigma_k = sqrt(mean(e2)), row.names = NULL)
}
