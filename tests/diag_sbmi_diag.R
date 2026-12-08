# [AI-generated: GitHub Copilot, 2026-12-08] s(bmi) undercoverage diagnostic (k = 5 insurance GAM plasmode).
# Run from the project root.
suppressMessages({pkgload::load_all("RESI", quiet = TRUE)})
source("tests/gam_insurance_lib.R"); source("tests/run_gam_ci_benchmark.R")
k <- as.integer(commandArgs(TRUE)[1]); nsim <- as.integer(commandArgs(TRUE)[2])
pop <- insurance_population()
truth <- insurance_benchmark_truth(pop, k)
truth <- truth[truth$covariance == "sandwich" & truth$table == "anova", ]
kn <- insurance_gam_knots(pop, k)
form <- insurance_gam_formula(k, fx = TRUE)
one <- function(n, r, fixed) {
  set.seed(77L + 1000L * r + n)
  dat <- sample_insurance_gam(pop, n)
  fu <- if (fixed) mgcv::gam(form, data = dat, knots = kn) else mgcv::gam(form, data = dat)
  lmx <- gam_as_lm(fu, dat)
  rr <- RESI::resi_pe_asymptotic(lmx$lm, data = lmx$data, ci.method = "qf",
          vcovfunc = sandwich::vcovHC, resi.vcov.args = list(type = "HC0"))
  an <- rr$anova; hit <- rownames(an) %in% names(lmx$map); rownames(an)[hit] <- lmx$map[rownames(an)[hit]]
  data.frame(n = n, rep = r, fixed = fixed, term = rownames(an), est = an$RESI,
             lo = an[["2.5%"]], hi = an[["97.5%"]])
}
res <- do.call(rbind, lapply(c(500, 1000, 2000), function(n) do.call(rbind, lapply(c(FALSE, TRUE), function(f)
  do.call(rbind, parallel::mclapply(1:nsim, one, n = n, fixed = f, mc.cores = 20))))))
res$truth <- truth$truth[match(res$term, truth$term)]
res <- res[res$term %in% c("s(age)", "s(bmi)", "s(bmi):smokeryes", "s(age):smokeryes"), ]
agg <- do.call(rbind, lapply(split(res, list(res$n, res$fixed, res$term), drop = TRUE), function(d)
  data.frame(term = d$term[1], n = d$n[1], fixed = d$fixed[1], truth = d$truth[1],
             mean = mean(d$est), emp_sd = sd(d$est), ci_sd = mean((d$hi - d$lo) / (2 * 1.96)),
             cover = mean(d$lo <= d$truth & d$truth <= d$hi), miss_low = mean(d$truth < d$lo))))
agg <- agg[order(agg$term, agg$fixed, agg$n), ]
print(agg, digits = 3, row.names = FALSE)
saveRDS(res, sprintf("/tmp/sbmi/diag_k%d.rds", k))
