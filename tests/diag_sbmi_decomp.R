# [AI-generated: GitHub Copilot, 2026-12-08] s(bmi) undercoverage diagnostic (k = 5 insurance GAM plasmode).
# Run from the project root.
source("tests/gam_insurance_lib.R")
k <- 5L; pop <- insurance_population(); pop$z <- 0
pf <- mgcv::gam(insurance_gam_formula(k, fx = TRUE, null_term = FALSE), data = pop)
Xp <- predict(pf, type = "lpmatrix"); yp <- pf$y; N <- nrow(Xp)
blk <- function(lab) { sm <- pf$smooth[[which(sapply(pf$smooth, `[[`, "label") == lab)]]; sm$first.para:sm$last.para }
terms <- c("s(age)", "s(bmi)", "s(bmi):smokeryes")
sand <- function(X, e) { B <- solve(crossprod(X)); B %*% crossprod(X * as.numeric(e)) %*% B }
bp <- coef(pf); Vp <- sand(Xp, yp - Xp %*% bp)   # population HC0 Var(b) for sample size N
S2 <- function(b, V, idx, n) as.numeric(t(b[idx]) %*% solve(V[idx, idx], b[idx])) / n
cat("truth S:", sapply(terms, function(t) sqrt(S2(bp, Vp * N, blk(t), 1))), "\n")
for (n in c(1000, 4000)) {
  R <- t(replicate(2000, {
    i <- sample.int(N, n, TRUE); X <- Xp[i, ]; y <- yp[i]
    b <- qr.coef(qr(X), y); V <- sand(X, y - X %*% b)
    w <- unlist(lapply(terms, function(t) c(S2(b, V, blk(t), 1), S2(b, Vp * N / n, blk(t), n) * n))); names(w) <- paste0("W", rep(seq_along(terms), each = 2), c("h","o")); c(b, w)
  }))
  B <- R[, 1:ncol(Xp)]
  cat("\n n =", n, "\n")
  for (t in terms) {
    idx <- blk(t)
    emp <- cov(B[, idx]) * n; pv <- Vp[idx, idx] * N
    cat(sprintf("%-18s eig(Vpop^-1 EmpCov(b)): %s\n", t, paste(round(eigen(solve(pv, emp))$values, 2), collapse = " ")))
    W <- R[, paste0("W", match(t, terms), c("h","o"))]
    m <- length(idx); lam <- S2(bp, Vp * N, idx, 1) * n
    cat(sprintf("%-18s  W_hat mean %.1f var %.1f | W_oracle mean %.1f var %.1f | chi2(m=%d,ncp=%.1f) mean %.1f var %.1f\n",
                "", mean(W[,1]), var(W[,1]), mean(W[,2]), var(W[,2]), m, lam, m + lam, 2 * (m + 2 * lam)))
  }
}
