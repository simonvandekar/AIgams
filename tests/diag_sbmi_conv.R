# [AI-generated: GitHub Copilot, 2026-12-08] Convergence of the package CI variance for s(bmi) (k = 5). Run from the project root.
suppressMessages(pkgload::load_all("RESI", quiet = TRUE))
source("tests/gam_insurance_lib.R")
k <- 5L; pop <- insurance_population(); pop$z <- 0
pf <- mgcv::gam(insurance_gam_formula(k, fx = TRUE, null_term = FALSE), data = pop)
X <- predict(pf, type = "lpmatrix"); y <- pf$y; N <- nrow(X)
blk <- lapply(pf$smooth, function(sm) sm$first.para:sm$last.para); names(blk) <- sapply(pf$smooth, `[[`, "label")
par <- setdiff(seq_len(ncol(X)), c(1, unlist(blk)))
terms <- c("s(age)", "s(bmi)", "s(bmi):smokeryes")
Tfun <- function(w) {
  A <- crossprod(X * w, X); b <- solve(A, crossprod(X * w, y)); e <- as.numeric(y - X %*% b)
  Ai <- solve(A); V <- Ai %*% crossprod(X * (w * e^2), X) %*% Ai
  sapply(blk[terms], function(i) sqrt(drop(t(b[i]) %*% solve(V[i, i], b[i]))))
}
pkg <- function(i, type) {
  d <- data.frame(y = y[i]); d$P <- X[i, par]
  for (s in seq_along(blk)) d[[paste0("S", s)]] <- X[i, blk[[s]]]
  m <- lm(y ~ P + S1 + S2 + S3 + S4, data = d); n <- length(i)
  pre <- RESI:::.resi_precompute_ext(m, type = type); V0 <- n * sandwich::vcovHC(m, type = "HC0")
  sapply(c(S1 = "S1", S2 = "S2", S4 = "S4"), function(v) {
    ct <- RESI:::.resi_contrast_ext(pre, RESI:::.get_L_anova_term(m, v), vcovmat_n = V0)
    u <- ct$R_beta / ct$Stilde; drop(t(u) %*% ct$Sigma_R %*% u) })
}
set.seed(3)
out <- do.call(rbind, lapply(c(1000, 4000, 16000, 64000), function(n) {
  mc <- do.call(rbind, parallel::mclapply(1:4000, function(r) { set.seed(r + n); Tfun(tabulate(sample.int(N, n, TRUE), N) / n) }, mc.cores = 40))
  est <- lapply(c("HC0", "HC3"), function(tp) simplify2array(parallel::mclapply(1:200, function(r) { set.seed(r + 7 * n); pkg(sample.int(N, n, TRUE), tp) }, mc.cores = 40)))
  data.frame(n = n, term = terms, MC_nVarS = apply(mc, 2, var) * n,
             pkg_est_HC0_mean = rowMeans(est[[1]]), pkg_est_HC3_mean = rowMeans(est[[2]]),
             pkg_est_HC3_median = apply(est[[2]], 1, median))
}))
print(out[order(out$term, out$n), ], digits = 3, row.names = FALSE)
