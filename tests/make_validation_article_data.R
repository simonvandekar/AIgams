# Summarize existing simulation outputs into the small data file used by
# RESI/vignettes/articles/ci_validation_updates.Rmd. Run from the AIgams root.
# No simulations are run here.

out_file <- "RESI/vignettes/articles/data/ci_validation_updates.rds"
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

# lm/glm: insurancePlasmodeSim (qf, 1000 reps) at commit b11560a vs current
read_plasmode <- function(dir, version) {
  s <- readRDS(file.path("gamCalibrationSim/plasmode", dir, "summary_table.rds"))
  s$version <- version
  s[, c("version", "model", "vcov", "n", "n_success", "table", "term",
        "bias", "coverage", "width")]
}
lmglm <- rbind(
  read_plasmode("qf_b11560a", "Previous"),
  read_plasmode("qf_split_meatbeta", "Current")
)

# Mixed models: split evaluation (1000 reps). Target is S_m.
sp <- "resiLongCalibrationSim/split_eval"
read_mixed <- function(file, design, keep) {
  d <- readRDS(file.path(sp, file))
  d <- d[d$covariance %in% keep, ]
  d$design <- design
  d
}
mixed <- rbind(
  read_mixed("mixed_ci_coverage_split.rds", "A (egsingle)", c("model", "old", "split-CR2")),
  read_mixed("mixed_ci_coverage_cr2cr2.rds", "A (egsingle)", "CR2-CR2"),
  read_mixed("mixed_ci_coverage_B_split.rds", "B (egsingle, random slope)", c("model", "old", "split-CR2")),
  read_mixed("mixed_ci_coverage_B_cr2cr2.rds", "B (egsingle, random slope)", "CR2-CR2"),
  read_mixed("star_ci_coverage_split.rds", "STAR", "old"),
  read_mixed("star_ci_coverage_cr2fix.rds", "STAR", c("model", "CR2-CR2", "split-CR2"))
)
mixed <- mixed[, c("design", "n_schools", "n_per_site", "covariance", "method",
                   "table", "term", "level", "n_rep", "S_m", "mean_est",
                   "mc_sd_est", "mean_se", "median_width", "coverage_S_m")]

# GAM: tests/run_gam_package_eval.R (1000 reps)
read_gam <- function(file, setting) {
  r <- readRDS(file.path("gamCalibrationSim", file))$rows
  if (!is.null(r$meat_beta)) r <- r[r$meat_beta, ]
  if (is.null(r$covariance)) r$covariance <- "sandwich"
  r <- r[is.finite(r$est) & is.finite(r$lo) & is.finite(r$hi), ]
  key <- r[, c("n", "covariance", "table", "term")]
  a <- aggregate(cbind(est = r$est, truth = r$truth, cover = r$cover,
                       width = r$hi - r$lo), key,
                 function(x) c(mean = mean(x), median = stats::median(x)))
  data.frame(setting = setting, a[, names(key)],
             truth = a$truth[, "mean"], mean_est = a$est[, "mean"],
             coverage = a$cover[, "mean"], median_width = a$width[, "median"],
             n_rep = as.vector(table(do.call(paste, key))[do.call(paste, a[, names(key)])]))
}
gam <- rbind(
  read_gam("gam_package_eval_gaussian_k5.rds", "Gaussian, k = 5"),
  read_gam("gam_package_eval_gaussian_k10.rds", "Gaussian, k = 10"),
  read_gam("gam_package_eval_binomial_k5.rds", "Binomial, k = 5"),
  read_gam("gam_meatbeta_eval_k5_largen.rds", "Gaussian, k = 5")
)

saveRDS(list(lmglm = lmglm, mixed = mixed, gam = gam), out_file)
cat("wrote", out_file, file.size(out_file), "bytes\n")
