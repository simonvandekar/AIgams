# [AI-generated: GitHub Copilot, 2026-12-03]
# [Prompt summary: share the insurance plasmode between GAM point and CI studies.]

insurance_population <- function() {
  pop <- RESI::insurance
  pop$smoker <- ordered(pop$smoker, levels = c(0, 1), labels = c("no", "yes"))
  pop$sex <- factor(pop$sex)
  pop$region <- factor(pop$region)
  pop
}

insurance_gam_formula <- function(k, fx = FALSE, null_term = TRUE) {
  sm <- function(v, by = NULL) sprintf("s(%s%s, bs = \"cr\", k = %d, fx = %s)", v,
                                       if (is.null(by)) "" else paste0(", by = ", by), k, fx)
  rhs <- c("smoker + sex + region + children", sm("age"), sm("bmi"),
           sm("age", "smoker"), sm("bmi", "smoker"), if (null_term) sm("z"))
  stats::reformulate(rhs, response = "log10(charges)")
}

insurance_gam_knots <- function(pop, k) {
  list(age = mgcv::place.knots(unique(pop$age), k),
       bmi = mgcv::place.knots(unique(pop$bmi), k),
       z = seq(0, 1, length.out = k))
}

sample_insurance_gam <- function(pop, n) {
  dat <- pop[sample.int(nrow(pop), n, replace = TRUE), ]
  dat$z <- runif(n)
  dat
}
