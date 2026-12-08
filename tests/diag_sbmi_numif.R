# [AI-generated: GitHub Copilot, 2026-12-08] s(bmi) undercoverage diagnostic (k = 5 insurance GAM plasmode).
# Run from the project root.
source("tests/gam_insurance_lib.R")
k <- 5L; pop <- insurance_population(); pop$z <- 0
pf <- mgcv::gam(insurance_gam_formula(k, fx = TRUE, null_term = FALSE), data = pop)
X <- predict(pf, type = "lpmatrix"); y <- pf$y; N <- nrow(X)
lab <- sapply(pf$smooth, `[[`, "label")
blk <- lapply(pf$smooth, function(sm) sm$first.para:sm$last.para); names(blk) <- lab
e0 <- as.numeric(y - X %*% coef(pf))
Tfun <- function(w, freeze) {   # w: probability weights summing to 1
  A <- crossprod(X * w, X); b <- solve(A, crossprod(X * w, y))
  e <- if (freeze) e0 else as.numeric(y - X %*% b)
  Bm <- crossprod(X * (w * e^2), X); Ai <- solve(A); V <- Ai %*% Bm %*% Ai
  sapply(blk, function(i) sqrt(drop(t(b[i]) %*% solve(V[i, i], b[i]))))
}
w0 <- rep(1 / N, N); T0 <- Tfun(w0, FALSE); eps <- 1e-4
IF <- function(freeze) t(sapply(1:N, function(i) { w <- w0 * (1 - eps); w[i] <- w[i] + eps; (Tfun(w, freeze) - Tfun(w0, freeze)) / eps }))
for (fr in c(FALSE, TRUE)) {
  I <- IF(fr); cat(if (fr) "residuals frozen (package-like)" else "full IF (meat through beta)", "\n")
  print(rbind(S = T0, asym_var_nVarS = colMeans(I^2)), digits = 3)
}
# Monte Carlo n*Var(S) at n = 4000 for reference
set.seed(1); n <- 4000
sim <- t(replicate(1000, { i <- sample.int(N, n, TRUE); w <- tabulate(i, N) / n; Tfun(w, FALSE) }))
cat("MC n*Var(S_tilde), n=4000:\n"); print(apply(sim, 2, var) * n, digits = 3)
I <- IF(FALSE)
cat("share of sum IF^2 from top 1% / top 5% of observations:\n")
print(sapply(as.data.frame(I), function(v) { s <- sort(v^2, TRUE); c(top1 = sum(s[1:ceiling(.01*N)]), top5 = sum(s[1:ceiling(.05*N)])) / sum(s) }), digits = 2)
top <- order(-I[, "s(bmi)"]^2)[1:8]; print(cbind(pop[top, c("bmi", "smoker", "age")], resid = round(e0[top], 2), IF = round(I[top, "s(bmi)"], 1)))
suppressMessages(pkgload::load_all("RESI", quiet = TRUE)); source("tests/run_gam_ci_benchmark.R")
lmx <- gam_as_lm(pf, pop); m <- lmx$lm; n <- nrow(pop); V0 <- sandwich::vcovHC(m, type = "HC0")
pre <- RESI:::.resi_precompute_ext(m, type = "HC0")
cat("package population u'Sigma_R u (no s(z)):\n")
print(sapply(names(lmx$map), function(v) { ct <- RESI:::.resi_contrast_ext(pre, RESI:::.get_L_anova_term(m, v), vcovmat_n = n * V0); u <- ct$R_beta / ct$Stilde; drop(t(u) %*% ct$Sigma_R %*% u) }))
