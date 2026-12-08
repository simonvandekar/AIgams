# [AI-generated: GitHub Copilot, 2026-12-08]
# [Prompt summary: evaluate adding the meat-through-beta-hat term to the lm CI
#  influence function on the GAM insurance plasmode (lm path on spline columns).]
# Paired: each replicate computes the CI with the term off and on (same draw).
# HC0 RESI estimate, HC3 CI, per-sample knots, T2(k) robust (HC0) targets.
suppressMessages(pkgload::load_all("RESI", quiet = TRUE))
source("tests/gam_insurance_lib.R"); source("tests/run_gam_ci_benchmark.R")
args <- commandArgs(TRUE); k <- as.integer(args[1]); nsim <- as.integer(args[2])
n_grid <- as.integer(strsplit(args[3], ",")[[1]]); cores <- as.integer(args[4])
pop <- insurance_population()
truth <- insurance_benchmark_truth(pop, k); truth <- truth[truth$covariance == "sandwich", ]
form <- insurance_gam_formula(k, fx = TRUE)
one <- function(n, r) {
  set.seed(2041L + 10000L * n + r)
  dat <- sample_insurance_gam(pop, n)
  fu <- mgcv::gam(form, data = dat); lmx <- gam_as_lm(fu, dat)
  do.call(rbind, lapply(c(FALSE, TRUE), function(opt) {
    options(RESI.ci.meat_beta = opt)
    t <- lm_resi_tables(lmx, names(stats::coef(fu)), "sandwich", hc = "HC0", ci_type = "HC3")
    do.call(rbind, lapply(names(t), function(tb) data.frame(
      n = n, rep = r, meat_beta = opt, table = tb, term = rownames(t[[tb]]),
      est = t[[tb]]$RESI, lo = t[[tb]][["2.5%"]], hi = t[[tb]][["97.5%"]])))
  }))
}
res <- do.call(rbind, lapply(n_grid, function(n) do.call(rbind,
  parallel::mclapply(seq_len(nsim), function(r) tryCatch(one(n, r), error = function(e) NULL), mc.cores = cores))))
res$truth <- truth$truth[match(paste(res$table, res$term), paste(truth$table, truth$term))]
res <- res[!is.na(res$truth), ]
res$cover <- res$lo <= res$truth & res$truth <= res$hi
saveRDS(list(rows = res, k = k, nsim = nsim),
        sprintf("gamCalibrationSim/gam_meatbeta_eval_k%d%s.rds", k, if (length(args) > 4) args[5] else ""))
