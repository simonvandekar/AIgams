# [AI-generated: GitHub Copilot, 2026-11-23]
# [Prompt summary: evaluate QF confidence interval coverage for gam and bam
#  against the fixed-basis T2(k) calibration targets.]

suppressMessages({
  devtools::load_all("RESI", quiet = TRUE)
  library(mgcv)
  library(parallel)
})
source("tests/gam_calibration_lib.R")

ci_rows <- function(result, table, scenario, n, k, engine, covariance, rep,
                    truth) {
  if (is.null(result[[table]])) return(NULL)
  tab <- result[[table]]
  tab <- tab[rownames(tab) != "(Intercept)", , drop = FALSE]
  if (!nrow(tab)) return(NULL)
  term <- rownames(tab)
  truth_term <- sub("^s\\((.*)\\)$", "\\1", term)
  truth_value <- if (covariance == "model") "S_T2" else "S_T2r"
  target <- truth[[truth_value]][match(truth_term, truth$term)]
  if (table == "anova") target <- abs(target)
  data.frame(scenario = scenario, n = n, k = k, engine = engine,
             covariance = covariance, rep = rep, table = table,
             term = truth_term, estimate = tab[, "RESI"],
             lower = tab[, "2.5%"], upper = tab[, "97.5%"],
             truth = target, covered = tab[, "2.5%"] <= target &
               target <= tab[, "97.5%"], error = NA_character_, row.names = NULL)
}

one_rep <- function(rep, n, ks, scenario_names, seed, truth_grid) {
  result <- list()
  for (sc in scenario_names) {
    set.seed(seed + 1e6 * match(sc, names(scenarios)) +
               1e5 * match(n, n_grid) + rep)
    d <- gen_data(n, scenarios[[sc]])
    for (k in ks) {
      for (engine in scenarios[[sc]]$engines) {
        fit <- tryCatch(
          if (engine == "gam") gam(gam_formula(k), data = d, method = "REML")
          else bam(gam_formula(k), data = d),
          error = identity
        )
        if (inherits(fit, "error")) {
          result[[length(result) + 1L]] <- data.frame(
            scenario = sc, n = n, k = k, engine = engine, covariance = NA,
            rep = rep, table = NA, term = NA, estimate = NA, lower = NA,
            upper = NA, truth = NA, covered = NA, error = conditionMessage(fit)
          )
          next
        }
        truth <- truth_grid[truth_grid$scenario == sc & truth_grid$k == k, ]
        covariances <- list(
          model = stats::vcov,
          sandwich = function(object) stats::vcov(object, sandwich = TRUE)
        )
        for (cv in names(covariances)) {
          ci <- tryCatch(resi(fit, vcovfunc = covariances[[cv]], ci.method = "qf"),
                         error = identity)
          if (inherits(ci, "error")) {
            result[[length(result) + 1L]] <- data.frame(
              scenario = sc, n = n, k = k, engine = engine, covariance = cv,
              rep = rep, table = NA, term = NA, estimate = NA, lower = NA,
              upper = NA, truth = NA, covered = NA,
              error = conditionMessage(ci)
            )
            next
          }
          for (table in c("coefficients", "anova")) {
            rows <- ci_rows(ci, table, sc, n, k, engine, cv, rep, truth)
            if (!is.null(rows)) result[[length(result) + 1L]] <- rows
          }
        }
      }
    }
  }
  do.call(rbind, result)
}

n_grid <- getOption("resi.gam.ci.n", c(200, 1000, 5000, 20000))
k_grid <- getOption("resi.gam.ci.k", c(5, 10, 20))
scenario_names <- getOption("resi.gam.ci.scenarios", names(scenarios))
nsim <- getOption("resi.gam.ci.nsim", 500L)
cores <- getOption("resi.gam.ci.cores", 40L)
seed <- getOption("resi.gam.ci.seed", 2030L)
truth_grid <- do.call(rbind, lapply(scenario_names, function(sc) {
  do.call(rbind, lapply(k_grid, function(k) truths(sc, k)))
}))

RNGkind("L'Ecuyer-CMRG")
out <- list()
for (n in n_grid) {
  t0 <- Sys.time()
  reps <- mclapply(seq_len(nsim), one_rep, n = n, ks = k_grid,
                   scenario_names = scenario_names, seed = seed,
                   truth_grid = truth_grid,
                   mc.cores = cores)
  out[[as.character(n)]] <- do.call(rbind, reps)
  failures <- !is.na(out[[as.character(n)]]$error)
  message(sprintf("n = %d: %d/%d replicate jobs; %d fit/CI failures; %.1f min",
                  n, nsim, nsim, sum(failures),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
coverage <- do.call(rbind, out)
summary <- aggregate(covered ~ scenario + n + k + engine + covariance + table + term,
                     coverage[is.na(coverage$error), ], mean)
settings <- list(n = n_grid, k = k_grid, scenarios = scenario_names,
                 nsim = nsim, cores = cores, seed = seed)
out_dir <- getOption("resi.gam.ci.output.dir", "gamCalibrationSim")
dir.create(out_dir, showWarnings = FALSE)
tag <- getOption("resi.gam.ci.tag", "")
saveRDS(list(coverage = coverage, summary = summary, settings = settings),
        file.path(out_dir, paste0("gam_ci_coverage", tag, ".rds")),
        compress = "xz")
print(summary)
