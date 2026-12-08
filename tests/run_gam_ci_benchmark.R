# [AI-generated: GitHub Copilot, 2026-12-04]
# [Prompt summary: benchmark GAM RESI CIs against the standard lm RESI path and a
#  penalized fit with propagated coefficient and standardization uncertainty at
#  fixed lambda-hat; sample-placed knots in every draw, HC3 CI covariance.]
#
# Insurance plasmode (pairs resampling). Every replicate places its own knots
# (mgcv defaults on the drawn sample), as in the lm CI validation with ns(). The
# target T2(k) is the population (full-data) value with the full-data knots:
# mean squared residual for "model", the HC0 sandwich for "sandwich".
#
# Methods
#   lm_standard           RESI::resi() on an lm whose terms are the sample's
#                         unpenalized spline blocks; stats::vcov or HC3 (default).
#   basis_propagated      Influence-function propagation for the unpenalized fit
#                         (cross-check on lm_standard; HC3 meat when robust).
#   penalized_propagated  REML penalized fit; coefficient, design, and scale/meat
#                         perturbations propagated at fixed lambda-hat.
#   penalized_frozen      Current package resi.gam prototype (reference). Its
#                         robust option is mgcv's sandwich (hc = "mgcv").
#   lm_ci_hc0             lm path with HC0 for both the estimator and the CI.
#   lm_prefix             Pre-fix package lm CI with an HC0 estimator (built on
#                         the HC3 statistic regardless of the estimator).
# `hc` is the robust point estimator (vcov.args type); the CI covariance is
# HC3 unless the method says otherwise.
#
# Usage from project root:
#   pkgload::load_all("RESI", quiet = TRUE)
#   source("tests/run_gam_ci_benchmark.R"); run_gam_ci_benchmark()

source("tests/gam_insurance_lib.R")

gam_penalty_matrix <- function(fit) {
  p <- length(stats::coef(fit))
  S <- matrix(0, p, p)
  l <- 0L
  for (sm in fit$smooth) {
    idx <- seq.int(sm$first.para, sm$last.para)
    for (Sl in sm$S) {
      l <- l + 1L
      S[idx, idx] <- S[idx, idx] + fit$sp[l] * Sl
    }
  }
  S
}

# Perturbation quantities for b = (X'X + S)^{-1} X'y at fixed S; S = 0 gives OLS.
# Two covariance roles (as in RESI:::.resi_contrast_ext):
# * estimator (est_lev): defines Sigma, i.e. the point at which R = Sigma^{-1/2} b
#   is linearized. Model: Sigma = sigma2 * H^{-1}, H = (X'X + S)/n (n * mgcv Vp).
#   Robust: Sigma = H^{-1} B H^{-1}, B = mean(x x' e^2 / (1 - h_est)^2)
#   (h_est = 0 for HC0, leverages for HC3).
# * CI (ci_lev, always HC3 leverages): the per-observation perturbations of b and
#   of the meat are leverage-adjusted, e_i -> e_i / (1 - h_i), and centered.
gam_propagation_moments <- function(X, y, beta, S, est_lev, ci_lev, sigma2, covariance) {
  n <- nrow(X)
  H <- (crossprod(X) + S) / n
  Hi <- solve(H)
  e <- drop(y - X %*% beta)
  Pb <- drop(S %*% beta) / n
  center <- function(M) sweep(M, 2L, colMeans(M))
  # X'e = S b, so centering X e equals subtracting S b / n when unweighted.
  db <- center(X * (e / (1 - ci_lev))) %*% Hi
  db_est <- center(X * (e / (1 - if (covariance == "sandwich") est_lev else 0))) %*% Hi
  robust <- covariance == "sandwich"
  G <- X %*% Hi
  out <- list(X = X, e = e, beta = beta, Hi = Hi, G = G, db = db, db_est = db_est,
              n = n, robust = robust)
  if (robust) {
    cw <- e / (1 - est_lev)^2
    B <- crossprod(X * sqrt(e * cw)) / n
    out$Sigma <- Hi %*% B %*% Hi
    out$cw <- cw
    out$ci_w <- e^2 / (1 - ci_lev)^2
    out$Sigma_ci <- Hi %*% (crossprod(X * sqrt(out$ci_w)) / n) %*% Hi
    out$XSigma <- X %*% out$Sigma
    out$M <- crossprod(X) / n
  } else {
    out$Sigma <- sigma2 * Hi
    out$sigma2 <- sigma2
    # sigma2 = RSS / df; its perturbation is unweighted (as phi_if in the package).
    out$dsigma2 <- (sigma2 / mean(e^2)) * (e^2 - mean(e^2) - 2 * drop(db %*% Pb))
    out$HiMHi <- Hi %*% (crossprod(X) / n) %*% Hi
  }
  out
}

# Per-observation derivative of Sigma_jj, an n x q x q array.
gam_dSigma_block <- function(mo, j) {
  n <- mo$n
  q <- length(j)
  Gj <- mo$G[, j, drop = FALSE]
  out <- array(0, c(n, q, q))
  if (mo$robust) {
    Sjj <- mo$Sigma[j, j, drop = FALSE]
    XSj <- mo$XSigma[, j, drop = FALSE]
    HiMS <- mo$Hi %*% mo$M %*% mo$Sigma
    # Meat contributions use CI weights, centered at their own mean.
    base <- (HiMS + t(HiMS))[j, j, drop = FALSE] - mo$Sigma_ci[j, j, drop = FALSE]
    w <- mo$ci_w
    for (a in seq_len(q)) for (b in seq_len(a)) {
      meat_beta <- drop(crossprod(mo$X, mo$cw * Gj[, a] * Gj[, b])) / n
      v <- w * Gj[, a] * Gj[, b] - Gj[, a] * XSj[, b] - Gj[, b] * XSj[, a] +
        base[a, b] - 2 * drop(mo$db %*% meat_beta)
      out[, a, b] <- out[, b, a] <- v
    }
  } else {
    Hjj <- mo$Hi[j, j, drop = FALSE]
    Mjj <- mo$HiMHi[j, j, drop = FALSE]
    for (a in seq_len(q)) for (b in seq_len(a)) {
      v <- mo$dsigma2 * Hjj[a, b] - mo$sigma2 * (Gj[, a] * Gj[, b] - Mjj[a, b])
      out[, a, b] <- out[, b, a] <- v
    }
  }
  out
}

# R = Sigma_jj^{-1/2} b_j with its influence (Lyapunov derivative of the root).
gam_propagated_contrast <- function(mo, j, rank_tol = 1e-6) {
  Sjj <- mo$Sigma[j, j, drop = FALSE]
  ed <- eigen(Sjj, symmetric = TRUE)
  # With lambda-hat near infinity the robust penalized covariance has
  # eigenvalues ~ 1/lambda^2, below numerical precision. Those directions are
  # shrunk to zero; truncate them (cf. mgcv's rank truncation) and propagate
  # within the retained subspace.
  keep <- ed$values > rank_tol * max(ed$values)
  if (!any(keep)) stop("Non-positive term covariance")
  U <- ed$vectors[, keep, drop = FALSE]
  d <- sqrt(ed$values[keep])
  R_rot <- drop(crossprod(U, mo$beta[j])) / d
  dR_rot <- sweep(mo$db[, j, drop = FALSE] %*% U, 2L, d, "/")
  dS <- gam_dSigma_block(mo, j)
  q <- length(d)
  dS_rot <- array(0, c(mo$n, q, q))
  for (i in seq_len(mo$n)) dS_rot[i, , ] <- crossprod(U, dS[i, , ] %*% U)
  for (a in seq_len(q)) for (b in seq_len(q))
    dR_rot[, a] <- dR_rot[, a] - dS_rot[, a, b] * R_rot[b] / (d[a] * (d[a] + d[b]))
  if (q == length(j)) {
    R <- drop(U %*% R_rot)
    influence <- dR_rot %*% t(U)
  } else {
    R <- R_rot
    influence <- dR_rot
  }
  # df used for the point-estimate correction: trace of the coefficient-only
  # (frozen-standardization) covariance; equals q for an unpenalized fit.
  m_eff <- sum(diag(stats::cov(sweep(mo$db_est[, j, drop = FALSE] %*% U, 2L, d, "/"))))
  list(R_beta = R, Stilde = sqrt(sum(R^2)), Sigma_R = stats::cov(influence),
       influence = influence, n = mo$n, m1 = q, m_eff = m_eff, df = Inf,
       truncated = length(j) - q)
}

gam_term_blocks <- function(fit) {
  coefficients <- seq_along(stats::coef(fit))
  names(coefficients) <- names(stats::coef(fit))
  smooth <- lapply(fit$smooth, function(sm) seq.int(sm$first.para, sm$last.para))
  names(smooth) <- vapply(fit$smooth, `[[`, character(1L), "label")
  list(coefficients = as.list(coefficients[names(coefficients) != "(Intercept)"]),
       anova = c(RESI:::.gamParametricTerms(fit), smooth))
}

# lm with the same columns as the GAM: parametric terms + one matrix term per smooth.
gam_as_lm <- function(fit, dat) {
  X <- stats::model.matrix(fit)
  d <- data.frame(y = fit$y, smoker = dat$smoker, sex = dat$sex,
                  region = dat$region, children = dat$children)
  labels <- vapply(fit$smooth, `[[`, character(1L), "label")
  vars <- paste0("S", seq_along(labels))
  for (s in seq_along(labels)) {
    sm <- fit$smooth[[s]]
    d[[vars[s]]] <- X[, seq.int(sm$first.para, sm$last.para), drop = FALSE]
  }
  l <- stats::lm(stats::reformulate(c("smoker", "sex", "region", "children", vars), "y"), d)
  if (length(stats::coef(l)) != ncol(X) || max(abs(stats::fitted(l) - fit$fitted.values)) > 1e-8)
    stop("lm reconstruction does not match the GAM design")
  list(lm = l, data = d, map = stats::setNames(labels, vars))
}

# Package lm CI: RESI estimator from resi.vcov.args (type `hc`); CI covariance
# from `ci_type` (ci.vcov.type, default HC3).
lm_resi_tables <- function(lmx, gam_names, covariance, hc = "HC3", ci_type = "HC3") {
  r <- if (covariance == "model") {
    RESI::resi_pe_asymptotic(lmx$lm, data = lmx$data, ci.method = "qf",
                             vcovfunc = stats::vcov)
  } else {
    RESI::resi_pe_asymptotic(lmx$lm, data = lmx$data, ci.method = "qf",
                             vcovfunc = sandwich::vcovHC, resi.vcov.args = list(type = hc),
                             ci.vcov.type = ci_type)
  }
  co <- r$coefficients[-1, , drop = FALSE]
  rownames(co) <- gam_names[-1]
  an <- r$anova
  hit <- rownames(an) %in% names(lmx$map)
  rownames(an)[hit] <- lmx$map[rownames(an)[hit]]
  list(coefficients = co, anova = an)
}

# Exact T2(k) of the plasmode population (the full data, default knots):
# raw noncentrality with sigma^2 = mean squared residual (model) or HC0 (robust).
insurance_benchmark_truth <- function(pop, k) {
  fit <- mgcv::gam(insurance_gam_formula(k, fx = TRUE, null_term = FALSE), data = pop)
  X <- stats::model.matrix(fit)
  blocks <- gam_term_blocks(fit)
  e <- fit$y - fit$fitted.values
  do.call(rbind, lapply(c("model", "sandwich"), function(cv) {
    mo <- gam_propagation_moments(X, fit$y, stats::coef(fit), matrix(0, ncol(X), ncol(X)),
                                  rep(0, nrow(X)), rep(0, nrow(X)), mean(e^2), cv)
    vals <- lapply(names(blocks), function(table) {
      effects <- vapply(blocks[[table]], function(idx) {
        b <- mo$beta[idx]
        V <- mo$Sigma[idx, idx, drop = FALSE]
        if (table == "coefficients") b / sqrt(V[1, 1]) else sqrt(sum(b * solve(V, b)))
      }, numeric(1L))
      if (table == "anova") effects <- c(effects, "s(z)" = 0)
      data.frame(covariance = cv, table = table, term = names(effects),
                 truth = unname(effects))
    })
    do.call(rbind, vals)
  }))
}

run_gam_ci_benchmark <- function(n_grid = c(500L, 1000L), k = 10L, nsim = 200L,
                                 cores = 4L, alpha = 0.05,
                                 output = file.path("gamCalibrationSim",
                                                    "gam_ci_benchmark_insurance.rds")) {
  pop <- insurance_population()
  truth <- insurance_benchmark_truth(pop, k)
  form_pen <- insurance_gam_formula(k)
  form_unp <- insurance_gam_formula(k, fx = TRUE)
  one_rep <- function(n, rep) {
    set.seed(2041L + 10000L * n + rep)
    dat <- sample_insurance_gam(pop, n)
    fp <- mgcv::gam(form_pen, data = dat, method = "REML")
    fu <- mgcv::gam(form_unp, data = dat)
    X <- stats::model.matrix(fp)
    if (max(abs(X - stats::model.matrix(fu))) > 1e-10) stop("Penalized/unpenalized bases differ")
    blocks <- gam_term_blocks(fp)
    lmx <- gam_as_lm(fu, dat)
    S <- gam_penalty_matrix(fp)
    smooth_labels <- names(blocks$anova)[names(blocks$anova) %in%
                                           vapply(fp$smooth, `[[`, "", "label")]
    rows <- list()
    add <- function(cv, method, table, term, estimate, bounds, extra = NA_real_,
                    truncated = NA_integer_) {
      if (length(bounds) != 2L || any(!is.finite(bounds)) || bounds[1] > bounds[2])
        stop(method, " interval invalid for ", term)
      rows[[length(rows) + 1L]] <<- data.frame(
        n = n, rep = rep, covariance = cv, hc = hc, method = method, table = table, term = term,
        estimate = estimate, lower = bounds[1], upper = bounds[2], eff_df = extra,
        truncated = truncated)
    }
    settings <- list(c("model", "none"), c("sandwich", "HC3"), c("sandwich", "HC0"))
    for (setting in settings) {
      cv <- setting[1]
      hc <- setting[2]
      lt <- lm_resi_tables(lmx, names(stats::coef(fp)), cv, hc)
      for (term in names(blocks$coefficients))
        add(cv, "lm_standard", "coefficients", term, lt$coefficients[term, "RESI"],
            unlist(lt$coefficients[term, c("2.5%", "97.5%")]))
      for (term in names(blocks$anova))
        add(cv, "lm_standard", "anova", term, lt$anova[term, "RESI"],
            unlist(lt$anova[term, c("2.5%", "97.5%")]))
      if (hc == "HC0") {
        # HC0 in both roles (resi(..., ci.vcov.type = "HC0")).
        l0 <- lm_resi_tables(lmx, names(stats::coef(fp)), cv, hc, ci_type = "HC0")
        for (term in names(blocks$coefficients))
          add(cv, "lm_ci_hc0", "coefficients", term, l0$coefficients[term, "RESI"],
              unlist(l0$coefficients[term, c("2.5%", "97.5%")]))
        for (term in names(blocks$anova))
          add(cv, "lm_ci_hc0", "anova", term, l0$anova[term, "RESI"],
              unlist(l0$anova[term, c("2.5%", "97.5%")]))
      }

      ci_u <- stats::hatvalues(lmx$lm)
      ci_p <- fp$hat
      est_u <- if (hc == "HC3") ci_u else 0 * ci_u
      est_p <- if (hc == "HC3") ci_p else 0 * ci_p
      mo_u <- gam_propagation_moments(X, fu$y, stats::coef(fu), 0 * S, est_u, ci_u, fu$sig2, cv)
      mo_p <- gam_propagation_moments(X, fp$y, stats::coef(fp), S, est_p, ci_p, fp$sig2, cv)
      # As the package: omit the derivative of the meat through the residuals.
      mo_u_nmb <- mo_u
      if (cv == "sandwich") mo_u_nmb$cw <- 0 * mo_u$cw
      V <- RESI:::.gamVcov(fp, stats::vcov, list(sandwich = cv == "sandwich"))
      point <- RESI::resi_pe(fp, vcovfunc = function(object) V)
      for (table in names(blocks)) {
        signed <- table == "coefficients"
        for (term in names(blocks[[table]])) {
          idx <- blocks[[table]][[term]]
          for (method in c("basis_propagated", "basis_no_meat_beta", "penalized_propagated")) {
            if (method == "basis_no_meat_beta" && cv != "sandwich") next
            mo <- switch(method, basis_propagated = mo_u, penalized_propagated = mo_p,
                         basis_no_meat_beta = mo_u_nmb)
            ct <- gam_propagated_contrast(mo, idx)
            m_eff <- if (method == "penalized_propagated") ct$m_eff else ct$m1
            est <- if (signed) ct$R_beta else RESI::chisq2S(n * ct$Stilde^2, m_eff, n)
            bounds <- if (signed) RESI:::.resi_ci_normal_signed(ct, alpha) else
              RESI:::.resi_ci_qf(ct, alpha)
            add(cv, method, table, term, est, bounds, m_eff, ct$truncated)
          }
          if (hc == "HC0") next
          Vj <- V[idx, idx, drop = FALSE]
          A <- if (!signed && term %in% smooth_labels) {
            RESI:::.gamQfTransform(fp$R[, idx, drop = FALSE], Vj, point$anova[term, "Df"])
          } else if (length(idx) == 1L) {
            matrix(1 / sqrt(Vj[1, 1]))
          } else {
            ed <- eigen(Vj, symmetric = TRUE)
            t(ed$vectors) / sqrt(ed$values)
          }
          fz <- RESI:::.gamQfContrast(A, fp$coefficients[idx], Vj, n, Inf)
          bounds <- if (signed) RESI:::.resi_ci_normal_signed(fz, alpha) else
            RESI:::.resi_ci_qf(fz, alpha)
          add(cv, "penalized_frozen", table, term, point[[table]][term, "RESI"], bounds)
        }
      }
    }
    out <- do.call(rbind, rows)
    out$edf <- NA_real_
    edf <- vapply(fp$smooth, function(sm) sum(fp$edf[sm$first.para:sm$last.para]), 0)
    names(edf) <- vapply(fp$smooth, `[[`, "", "label")
    hit <- out$term %in% names(edf) & out$table == "anova"
    out$edf[hit] <- edf[out$term[hit]]
    out
  }
  results <- lapply(n_grid, function(n) {
    reps <- parallel::mclapply(seq_len(nsim), function(r) {
      tryCatch(one_rep(n, r), error = function(e) conditionMessage(e))
    }, mc.cores = cores)
    bad <- which(!vapply(reps, is.data.frame, logical(1L)))
    if (length(bad))
      stop(length(bad), " failed replicates at n = ", n, "; first: ", reps[[bad[1L]]])
    message("n = ", n, ": ", nsim, " replicates completed")
    do.call(rbind, reps)
  })
  rows <- do.call(rbind, results)
  # Pre-fix package lm CI with an HC0 estimator: the extended contrast ignored
  # vcovfunc and was always built on the HC3 statistic, so its bounds are the
  # HC3-estimator bounds (the reported point estimate was the HC0 one).
  pre <- rows[rows$method == "lm_standard" & rows$hc == "HC3", ]
  hc0_pe <- rows[rows$method == "lm_standard" & rows$hc == "HC0", ]
  key <- function(d) paste(d$n, d$rep, d$table, d$term)
  pre$estimate <- hc0_pe$estimate[match(key(pre), key(hc0_pe))]
  pre$hc <- "HC0"
  pre$method <- "lm_prefix"
  # The package GAM CI's only robust option is mgcv's sandwich (HC1-type
  # scaling n/(n - edf), no leverage weights, plus Vp - Ve); label it as such.
  rows$hc[rows$method == "penalized_frozen" & rows$covariance == "sandwich"] <- "mgcv"
  rows <- merge(rbind(rows, pre), truth, by = c("covariance", "table", "term"))
  rows$miss_low <- rows$truth < rows$lower
  rows$miss_high <- rows$truth > rows$upper
  rows$covered <- !(rows$miss_low | rows$miss_high)
  rows$width <- rows$upper - rows$lower
  rows$bias <- rows$estimate - rows$truth
  summary <- aggregate(cbind(covered, miss_low, miss_high, width, bias) ~
                         n + covariance + hc + method + table + term, rows, mean)
  summary$mcse <- with(summary, sqrt(covered * (1 - covered) / nsim))
  saveRDS(list(rows = rows, summary = summary, truth = truth, nsim = nsim, k = k,
               alpha = alpha), output)
  invisible(summary)
}
