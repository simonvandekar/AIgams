# Compare RESI point estimators for robust lm/glm in the insurance plasmode
# (same formulas, per-sample ns() knots, resampling checks and HC0 population
# targets as RESI::insurancePlasmodeSim):
#   hc3_hc3: HC3 estimator, HC3 CI covariance (current default)
#   hc0_hc3: HC0 estimator, HC3 CI covariance (proposed split)
#   hc0_hc0: HC0 estimator, HC0 CI covariance (reference)
# Run from the project root:
#   pkgload::load_all("RESI"); source("tests/run_hc_split_lmglm.R")
#   res <- run_hc_split_lmglm(); saveRDS(res, "gamCalibrationSim/hc_split_lmglm.rds")

hc_split_settings <- function() {
  list(
    lm = list(type = "lm", family = NULL,
              formula = log10(charges) ~ splines::ns(age, df = 3) * sex + bmi + smoker + region),
    glm = list(type = "glm", family = stats::binomial(),
               formula = I(charges > 15000) ~ splines::ns(age, df = 3) * sex + bmi + smoker + region)
  )
}

hc_split_fit <- function(s, d) {
  if (s$type == "lm") stats::lm(s$formula, data = d)
  else stats::glm(s$formula, data = d, family = s$family)
}

hc_split_truth <- function(s, pop) {
  full <- hc_split_fit(s, pop)
  pe <- RESI::resi_pe(full, data = pop,
                      vcovfunc = function(x) sandwich::vcovHC(x, type = "HC0"))
  RESI:::.simDirectRESI(pe, n = nrow(pop))
}

hc_split_draw <- function(s, pop, n) {
  fv <- c("sex", "smoker", "region")
  lev <- lapply(fv, function(v) unique(pop[[v]]))
  repeat {
    d <- pop[sample(nrow(pop), n, replace = TRUE), ]
    ok <- all(mapply(function(v, l) all(l %in% d[[v]]), fv, lev))
    if (ok && s$type == "glm") {
      y <- as.integer(d$charges > 15000)
      ok <- length(unique(y)) > 1L && all(tapply(y, d$smoker, function(x) length(unique(x)) > 1L))
    }
    if (ok) return(d)
  }
}

hc_split_one <- function(s, pop, n) {
  d <- hc_split_draw(s, pop, n)
  m <- hc_split_fit(s, d)
  cfg <- list(hc3_hc3 = c("HC3", "HC3"), hc0_hc3 = c("HC0", "HC3"), hc0_hc0 = c("HC0", "HC0"))
  out <- lapply(names(cfg), function(nm) {
    r <- tryCatch(RESI::resi_pe_asymptotic(m, data = d, ci.method = "qf",
                                           vcovfunc = sandwich::vcovHC,
                                           resi.vcov.args = list(type = cfg[[nm]][1]),
                                           ci.vcov.type = cfg[[nm]][2]),
                  error = function(e) NULL)
    if (is.null(r)) return(NULL)
    tab <- function(x, table) data.frame(table = table, term = rownames(x), est = x[, "RESI"],
                                         lo = x[, "2.5%"], hi = x[, "97.5%"], row.names = NULL)
    cbind(method = nm, rbind(tab(r$coefficients, "coefficients"), tab(r$anova, "anova")))
  })
  do.call(rbind, out)
}

run_hc_split_lmglm <- function(nsim = 1000L, n_vec = c(100, 200, 500, 1000), cores = 20L,
                               seed = 20261207L) {
  pop <- RESI::insurance
  settings <- hc_split_settings()
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  rows <- list(); truth <- list()
  for (sn in names(settings)) {
    s <- settings[[sn]]
    tv <- hc_split_truth(s, pop)
    truth[[sn]] <- rbind(
      data.frame(table = "coefficients", term = rownames(tv$coefficients), truth = tv$coefficients[, "RESI"]),
      data.frame(table = "anova", term = rownames(tv$anova), truth = tv$anova[, "RESI"]))
    for (n in n_vec) {
      reps <- parallel::mclapply(seq_len(nsim), function(i) {
        x <- hc_split_one(s, pop, n)
        if (!is.null(x)) x$rep <- i
        x
      }, mc.cores = cores, mc.set.seed = TRUE)
      x <- do.call(rbind, Filter(function(z) is.data.frame(z), reps))
      x$model <- sn; x$n <- n
      rows[[paste(sn, n)]] <- x
      message(sn, " n=", n, " done (", length(unique(x$rep)), " reps)")
    }
  }
  rows <- do.call(rbind, rows)
  truth <- do.call(rbind, lapply(names(truth), function(sn) cbind(model = sn, truth[[sn]])))
  rows <- merge(rows, truth, by = c("model", "table", "term"))
  rows <- rows[rows$term != "Residuals" & is.finite(rows$truth), ]
  summ <- do.call(rbind, lapply(split(rows, list(rows$model, rows$table, rows$term, rows$n, rows$method), drop = TRUE),
    function(z) data.frame(model = z$model[1], table = z$table[1], term = z$term[1], n = z$n[1],
                           method = z$method[1], truth = z$truth[1], reps = nrow(z),
                           bias = mean(z$est - z$truth, na.rm = TRUE),
                           coverage = mean(z$lo <= z$truth & z$truth <= z$hi, na.rm = TRUE),
                           width = mean(z$hi - z$lo, na.rm = TRUE))))
  list(rows = rows, summary = summ, truth = truth)
}
