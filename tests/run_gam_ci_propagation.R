# [AI-generated: GitHub Copilot, 2026-12-03]
# [Prompt summary: compare propagated fixed-basis GAM CIs with frozen-CI benchmarks.]

source("tests/gam_calibration_lib.R")
source("tests/gam_insurance_lib.R")

gam_basis_moments <- function(X, y, covariance) {
  n <- nrow(X)
  Mi <- solve(crossprod(X) / n)
  W <- X %*% Mi
  beta <- drop(crossprod(W, y) / n)
  e <- y - drop(X %*% beta)
  robust <- match.arg(covariance, c("model", "sandwich")) == "sandwich"
  sigma2 <- mean(e^2)
  Sigma <- if (robust) crossprod(W * e) / n else sigma2 * Mi
  list(X = X, e = e, W = W, db = W * e, beta = beta, Sigma = Sigma,
       sigma2 = sigma2, robust = robust, XSigma = if (robust) X %*% Sigma)
}

gam_basis_contrast <- function(fit, j) {
  ed <- eigen(fit$Sigma[j, j, drop = FALSE], symmetric = TRUE)
  if (any(ed$values <= 0)) stop("Non-positive fixed-basis term covariance")
  U <- ed$vectors
  d <- sqrt(ed$values)
  R_rot <- drop(crossprod(U, fit$beta[j])) / d
  dR_rot <- sweep(fit$db[, j, drop = FALSE] %*% U, 2L, d, "/")
  W <- fit$W[, j, drop = FALSE] %*% U
  if (fit$robust) XSigma <- fit$XSigma[, j, drop = FALSE] %*% U
  for (a in seq_along(j)) {
    for (b in seq_along(j)) {
      w_ab <- W[, a] * W[, b]
      dSigma_ab <- if (fit$robust) {
        meat_beta <- drop(crossprod(fit$X, w_ab * fit$e)) / nrow(W)
        fit$e^2 * w_ab - W[, a] * XSigma[, b] - W[, b] * XSigma[, a] +
          if (a == b) d[a]^2 else 0
      } else {
        (if (a == b) fit$e^2 * d[a]^2 / fit$sigma2 else 0) - fit$sigma2 * w_ab
      }
      if (fit$robust) dSigma_ab <- dSigma_ab - 2 * drop(fit$db %*% meat_beta)
      dR_rot[, a] <- dR_rot[, a] - dSigma_ab * R_rot[b] / (d[a] * (d[a] + d[b]))
    }
  }
  R <- drop(U %*% R_rot)
  influence <- dR_rot %*% t(U)
  list(R_beta = R, Stilde = sqrt(sum(R^2)), Sigma_R = stats::cov(influence),
       influence = influence, n = nrow(W), m1 = length(j), df = Inf)
}

gam_ci_term_blocks <- function(fit) {
  coefficients <- seq_along(fit$assign)
  names(coefficients) <- names(stats::coef(fit))[coefficients]
  smooth <- lapply(fit$smooth, function(sm) seq.int(sm$first.para, sm$last.para))
  names(smooth) <- vapply(fit$smooth, `[[`, character(1L), "label")
  list(coefficients = as.list(coefficients[names(coefficients) != "(Intercept)"]),
       anova = c(RESI:::.gamParametricTerms(fit), smooth))
}

insurance_ci_truth <- function(pop, k, knots) {
  fit <- mgcv::gam(insurance_gam_formula(k, fx = TRUE, null_term = FALSE),
                  data = pop, knots = knots)
  X <- stats::model.matrix(fit)
  blocks <- gam_ci_term_blocks(fit)
  do.call(rbind, lapply(c("model", "sandwich"), function(cv) {
    moments <- gam_basis_moments(X, fit$y, cv)
    vals <- lapply(names(blocks), function(table) {
      effects <- vapply(blocks[[table]], function(idx) {
        b <- moments$beta[idx]
        V <- moments$Sigma[idx, idx, drop = FALSE]
        if (table == "coefficients") b / sqrt(V[1, 1]) else sqrt(sum(b * solve(V, b)))
      }, numeric(1L))
      if (table == "anova") effects["s(z)"] <- 0
      data.frame(covariance = cv, table = table, term = names(effects),
                 truth = unname(effects))
    })
    do.call(rbind, vals)
  }))
}

run_gam_ci_propagation <- function(study = c("insurance", "gaussian"),
                                  n_grid = c(if (study == "insurance") 500L else 200L, 1000L),
                                  k = if (study == "insurance") 10L else 5L,
                                  nsim = 100L, cores = 4L, scenario_names = names(scenarios),
                                  output = file.path("gamCalibrationSim", paste0(
                                    "gam_ci_propagation", if (study == "insurance") "_insurance", ".rds"))) {
  study <- match.arg(study)
  if (study == "insurance") {
    pop <- insurance_population()
    formula <- insurance_gam_formula(k)
    knots <- insurance_gam_knots(pop, k)
    scenario_names <- "insurance"
    truth <- data.frame(scenario = "insurance", insurance_ci_truth(pop, k, knots))
  } else {
    formula <- stats::reformulate(c(sprintf("s(%s, k = %d, bs = 'cr')", smooths, k),
                                    params), response = "y")
    knots <- stats::setNames(rep(list(seq(0, 1, length.out = k)), length(smooths)), smooths)
    targets <- do.call(rbind, lapply(scenario_names, truths, k = k,
                                    formula = formula, knots = knots))
    covariances <- if ("hetero" %in% scenario_names) c("model", "sandwich") else "model"
    truth <- do.call(rbind, lapply(covariances, function(cv) {
      use <- if (cv == "model") targets else subset(targets, scenario == "hetero")
      value <- if (cv == "model") use$S_T2 else use$S_T2r
      value[use$term %in% c("x3", "w0")] <- 0
      signed <- use$term %in% params
      rbind(data.frame(scenario = use$scenario, covariance = cv, table = "anova",
                       term = ifelse(signed, use$term, paste0("s(", use$term, ")")),
                       truth = abs(value)),
            data.frame(scenario = use$scenario[signed], covariance = cv,
                       table = rep("coefficients", sum(signed)),
                       term = use$term[signed], truth = value[signed]))
    }))
  }
  one_rep <- function(job) {
    sc <- job$scenario
    n <- job$n
    rep <- job$rep
    scenario_id <- if (study == "insurance") 0L else match(sc, names(scenarios))
    set.seed(2031L + 1000000L * scenario_id + 10000L * n + rep)
    dat <- if (study == "insurance") sample_insurance_gam(pop, n) else gen_data(n, scenarios[[sc]])
    fit <- mgcv::gam(formula, data = dat, method = "REML", knots = knots)
    X <- stats::model.matrix(fit)
    blocks <- gam_ci_term_blocks(fit)
    target <- truth[truth$scenario == sc, ]
    result <- list()
    add_row <- function(method, term, table, center, estimate, bounds, value) {
      if (length(bounds) != 2L || any(!is.finite(bounds)) || bounds[1] > bounds[2])
        stop("Invalid ", method, " interval for ", term, ": ", paste(bounds, collapse = ", "))
      result[[length(result) + 1L]] <<- data.frame(
        scenario = sc, n = n, rep = rep, covariance = cv, method = method,
        table = table, term = term, truth = value, center = center, estimate = estimate,
        lower = bounds[1], upper = bounds[2], row.names = NULL)
    }
    smooth_labels <- vapply(fit$smooth, `[[`, character(1L), "label")
    for (cv in unique(target$covariance)) {
      basis_fit <- gam_basis_moments(X, fit$y, cv)
      V <- RESI:::.gamVcov(fit, stats::vcov, list(sandwich = cv == "sandwich"))
      point <- RESI::resi_pe(fit, vcovfunc = function(object) V)
      for (table in names(blocks)) {
        signed <- table == "coefficients"
        take <- target$covariance == cv & target$table == table
        values <- stats::setNames(target$truth[take], target$term[take])
        if (!setequal(names(blocks[[table]]), names(values)))
          stop("Missing terms or targets for ", table)
        for (term in names(blocks[[table]])) {
          idx <- blocks[[table]][[term]]
          ct <- gam_basis_contrast(basis_fit, idx)
          frozen <- ct
          frozen$Sigma_R <- diag(length(idx))
          Vj <- V[idx, idx, drop = FALSE]
          A <- if (!signed && term %in% smooth_labels) {
            RESI:::.gamQfTransform(fit$R[, idx, drop = FALSE], Vj,
                                  point$anova[term, "Df"])
          } else if (length(idx) == 1L) {
            matrix(1 / sqrt(Vj[1, 1]))
          } else {
            ed <- eigen(Vj, symmetric = TRUE)
            t(ed$vectors) / sqrt(ed$values)
          }
          penalized <- RESI:::.gamQfContrast(A, fit$coefficients[idx], Vj, n, Inf)
          contrasts <- list(penalized_frozen = penalized, basis_frozen = frozen,
                            basis_propagated = ct)
          basis_pe <- if (signed) ct$R_beta else RESI::chisq2S(n * ct$Stilde^2, ct$m1, n)
          for (method in names(contrasts)) {
            use <- contrasts[[method]]
            estimate <- if (method == "penalized_frozen") point[[table]][term, "RESI"] else basis_pe
            bounds <- if (signed) RESI:::.resi_ci_normal_signed(use) else RESI:::.resi_ci_qf(use)
            label <- if (study == "gaussian") sub("^s\\((.*)\\)$", "\\1", term) else term
            add_row(method, label, table, if (signed) use$R_beta else use$Stilde,
                    estimate, bounds, values[[term]])
          }
        }
      }
    }
    do.call(rbind, result)
  }
  cells <- expand.grid(scenario = scenario_names, n = n_grid, stringsAsFactors = FALSE)
  results <- lapply(seq_len(nrow(cells)), function(i) {
    cell <- cells[i, ]
    rows <- parallel::mclapply(seq_len(nsim), function(rep) {
      one_rep(list(scenario = cell$scenario, n = cell$n, rep = rep))
    }, mc.cores = cores)
    failed <- which(!vapply(rows, is.data.frame, logical(1L)))
    if (length(failed))
      stop("Failed replicates for ", cell$scenario, ", n = ", cell$n, ": ",
           paste(failed, collapse = ", "), "; ", as.character(rows[[failed[1L]]]))
    message(cell$scenario, ", n = ", cell$n, ": ", nsim, " replicates completed")
    do.call(rbind, rows)
  })
  rows <- do.call(rbind, results)
  rows$miss_low <- with(rows, truth < lower)
  rows$miss_high <- with(rows, truth > upper)
  rows$covered <- !(rows$miss_low | rows$miss_high)
  rows$width <- rows$upper - rows$lower
  rows$bias <- rows$estimate - rows$truth
  summary <- aggregate(cbind(covered, miss_low, miss_high, width, bias) ~
                         scenario + n + covariance + method + table + term, rows, mean)
  summary$mcse <- with(summary, sqrt(covered * (1 - covered) / nsim))
  saveRDS(list(rows = rows, summary = summary, nsim = nsim, k = k,
               study = study, truth = truth, formula = formula, knots = knots), output)
  invisible(summary)
}
