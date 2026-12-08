# [AI-generated: GitHub Copilot, 2026-12-08] s(bmi) undercoverage diagnostic (k = 5 insurance GAM plasmode).
# Run from the project root.
suppressMessages(pkgload::load_all("RESI", quiet = TRUE))
source("tests/gam_insurance_lib.R"); source("tests/run_gam_ci_benchmark.R")
k <- 5L; pop <- insurance_population(); pop$z <- runif(nrow(pop))
form <- insurance_gam_formula(k, fx = TRUE)
uSu <- function(dat, type) {
  fu <- mgcv::gam(form, data = dat); lmx <- gam_as_lm(fu, dat)
  m <- lmx$lm; pre <- RESI:::.resi_precompute_ext(m, type = type)
  n <- nrow(model.matrix(m)); V0 <- sandwich::vcovHC(m, type = "HC0")
  sapply(c("S2", "S3", "S1"), function(v) {   # s(bmi) is S2, s(bmi):smoker S4, s(age) S1
    L <- RESI:::.get_L_anova_term(m, v)
    ct <- RESI:::.resi_contrast_ext(pre, L, vcovmat_n = n * V0)
    u <- ct$R_beta / ct$Stilde; c(uSu = drop(t(u) %*% ct$Sigma_R %*% u), S = ct$Stilde)
  })
}
print(names(gam_as_lm(mgcv::gam(form, data = pop), pop)$map))
cat("population (HC0 CI meat):\n"); print(uSu(pop, "HC0"))
for (n in c(1000, 4000)) {
  r <- parallel::mclapply(1:200, function(i) { set.seed(i); uSu(sample_insurance_gam(pop, n), "HC3") }, mc.cores = 20)
  a <- simplify2array(r)
  cat("n =", n, " mean / median u'Sigma_R u (HC3 CI):\n"); print(apply(a["uSu", , ], 1, function(x) c(mean = mean(x), median = median(x), q90 = quantile(x, .9))))
}
