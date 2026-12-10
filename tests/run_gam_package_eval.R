# [AI-generated: GitHub Copilot, 2026-12-10]
# [Prompt summary: final end-to-end validation of resi() for mgcv gam fits,
#  through the package code path, before release.]
# Usage: Rscript tests/run_gam_package_eval.R family k nsim n_csv cores
#   family: gaussian (log10(charges), smoker-by smooths) or
#           binomial (I(charges > 15000), as in insurancePlasmodeSim's glm).
# Each replicate resamples insurance rows with replacement, adds a null
# covariate z ~ U(0, 1), fits a penalized REML gam (knots placed per sample),
# and calls resi() with the robust defaults (HC0 estimate, HC3 CI) and the
# model-based option (resi.vcovfunc = stats::vcov). Targets: population T2(k)
# from the unpenalized full-data fit with population knots; raw noncentrality
# with the HC0 sandwich (robust) or the ML-scale model covariance.
suppressMessages(pkgload::load_all("RESI", quiet = TRUE))
source("tests/gam_insurance_lib.R")

gam_eval_formula <- function(family, k, fx = FALSE, null_term = TRUE) {
  if (family == "gaussian") return(insurance_gam_formula(k, fx, null_term))
  sm <- function(v) sprintf("s(%s, bs = \"cr\", k = %d, fx = %s)", v, k, fx)
  stats::reformulate(c("smoker + sex + region + children", sm("age"), sm("bmi"),
                       if (null_term) sm("z")), response = "I(charges > 15000)")
}

gam_eval_family <- function(family)
  if (family == "gaussian") stats::gaussian() else stats::binomial()

# Population T2(k) for every coefficient and ANOVA term of the refit.
gam_eval_truth <- function(pop, family, k) {
  fit <- mgcv::gam(gam_eval_formula(family, k, fx = TRUE, null_term = FALSE),
                   data = pop, family = gam_eval_family(family))
  lmx <- RESI:::.gamAsLm(fit)
  N <- nrow(pop)
  b <- stats::coef(lmx$fit)
  V_rob <- sandwich::vcovHC(lmx$fit, type = "HC0")
  V_mod <- stats::vcov(lmx$fit)
  if (family == "gaussian") V_mod <- V_mod * stats::df.residual(lmx$fit) / N
  assign_cols <- attr(stats::model.matrix(lmx$fit), "assign")
  terms <- attr(stats::terms(lmx$fit), "term.labels")
  Vs <- list(sandwich = V_rob, model = V_mod)
  do.call(rbind, lapply(names(Vs), function(cv) {
    V <- Vs[[cv]]
    co <- b / sqrt(diag(V) * N)
    names(co) <- c("(Intercept)", lmx$coef_names[-1])
    an <- vapply(seq_along(terms), function(j) {
      idx <- which(assign_cols == j)
      sqrt(sum(b[idx] * solve(V[idx, idx, drop = FALSE], b[idx])) / N)
    }, numeric(1L))
    names(an) <- ifelse(terms %in% names(lmx$term_map), lmx$term_map[terms], terms)
    data.frame(covariance = cv,
               table = rep(c("coefficients", "anova"), c(length(co), length(an))),
               term = c(names(co), names(an)), truth = unname(c(co, an)))
  }))
}

run_gam_package_eval <- function(family, k, nsim, n_grid, cores) {
  pop <- insurance_population()
  truth <- gam_eval_truth(pop, family, k)
  truth <- rbind(truth, data.frame(covariance = c("sandwich", "model"), table = "anova",
                                   term = "s(z)", truth = 0))
  form <- gam_eval_formula(family, k)
  fam <- gam_eval_family(family)
  one <- function(n, r) {
    set.seed(2051L + 10000L * n + r)
    dat <- sample_insurance_gam(pop, n)
    fit <- mgcv::gam(form, data = dat, family = fam, method = "REML")
    out <- list(sandwich = suppressWarnings(resi(fit)),
                model = suppressWarnings(resi(fit, resi.vcovfunc = stats::vcov)))
    do.call(rbind, lapply(names(out), function(cv) do.call(rbind, lapply(
      c("coefficients", "anova"), function(tb) {
        t <- out[[cv]][[tb]]
        data.frame(n = n, rep = r, covariance = cv, table = tb, term = rownames(t),
                   est = t$RESI, lo = t[["2.5%"]], hi = t[["97.5%"]])
      }))))
  }
  res <- do.call(rbind, lapply(n_grid, function(n) {
    rows <- parallel::mclapply(seq_len(nsim), function(r)
      tryCatch(one(n, r), error = function(e) conditionMessage(e)), mc.cores = cores)
    failed <- vapply(rows, is.character, logical(1L))
    message(sprintf("n = %d: %d/%d replicates ok", n, sum(!failed), nsim))
    if (any(failed)) message("  e.g. ", rows[[which(failed)[1]]])
    do.call(rbind, rows[!failed])
  }))
  key <- function(d) paste(d$covariance, d$table, d$term)
  res$truth <- truth$truth[match(key(res), key(truth))]
  res <- res[!is.na(res$truth), ]
  res$cover <- res$lo <= res$truth & res$truth <= res$hi
  list(rows = res, truth = truth, family = family, k = k, nsim = nsim)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  family <- args[1]; k <- as.integer(args[2]); nsim <- as.integer(args[3])
  n_grid <- as.integer(strsplit(args[4], ",")[[1]]); cores <- as.integer(args[5])
  RNGkind("L'Ecuyer-CMRG")
  out <- run_gam_package_eval(family, k, nsim, n_grid, cores)
  saveRDS(out, sprintf("gamCalibrationSim/gam_package_eval_%s_k%d.rds", family, k))
}
