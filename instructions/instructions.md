# Project Instructions: RESI Development — Mixed & Smooth Model Support

> **How to use this file:** Fill in `[FILL IN]` sections before starting a
> new session. `[FIXED]` sections describe standing project context; update
> only if something major shifts.

---

## Project Context [FIXED]

**Package:** RESI (R package), version 1.5.1.9001 (dev, based on CRAN 1.5.1)
**Repository:** `RESI/` subdirectory of this workspace, cloned from
`https://github.com/statimagcoll/RESI` (branch `master`,
commit `b11560a`, 2026-08-26).
**Key authors:** Megan Jones, Kaidi Kang, Simon Vandekar, Gina Yu, Xinyu Zhang
**Reference papers:**
- Vandekar, Tao, & Blume (2020) <doi:10.1007/s11336-020-09698-2> — original RESI definition
- Jones et al. (2025) JSS software paper <doi:10.18637/jss.v112.i03>
- Kang et al. (2024) — CS-RESI/L-RESI for GEE models (supplement); template for the
  mixed-model extension here
- Zhang et al. (asymptotic RESI variance, under review) — extended influence-function
  derivation used by `resi_asymptotic.R` (`.resi_precompute_ext()` / `.resi_contrast_ext()`)
- Vandekar, Zhang, & Jones, *"A Reproducible Human-AI Workflow for Statistical Software
  Development"* — <https://github.com/simonvandekar/AIpackageUpgrade/blob/main/paper/paper.Rmd>
  — this project follows the validation structure (plasmode simulation +
  `simCalibrationSim` + method-comparison figures) described there.

**AI model used:** Claude Sonnet 4.6 via GitHub Copilot
**Log file:** `log/claudeLog.md` — update after every session

---

## Documentation

### Human-Readable Report
**Format:** This will be a paper following the same format as the one in https://github.com/simonvandekar/AIpackageUpgrade/blob/main/paper/paper.Rmd. I'll abandon that other one besides the framework information, but the actual statistical content will be about the update, here.
**Target audience:** Biostatisticians and Statisticians
**Output file:** A new `paper/paper.Rmd`

### AI-Reproducible Documentation
**Location:** `log/claudeLog.md` (prompt log) + `instructions/instructions.md`

**Code annotation convention:** Each AI-generated function begins with:
`# [AI-generated: <Model>, YYYY-MM-DD]`
`# [Prompt summary: one-line description of what was asked]`

---

## Goals

### Overarching Goal
Extend the RESI package's point-estimator and confidence-interval (CI) machinery —
currently implemented for `lm`/`glm` (bootstrap + asymptotic normal/QF/CF via
`resi_asymptotic.R`) and for GEE (`geeglm`) and mixed models (`lmerMod`, `lme`,
`glmmTMB`, point estimates only) — to cover:

1. `mgcv::gam` and `mgcv::bam` (generalized additive models, including smooth terms)
2. `mgcv::gamm` (GAMM wrapper around `nlme::lme` / `lme4`)
3. `lme4::lmer` — add asymptotic CIs (point estimates already exist via
   `resi_pe.lmerMod` / `resi.lmerMod`, but `resi.lmerMod()` currently only warns
   and returns point estimates)
4. `nlme::lme` — same gap as `lmerMod` (`resi.lme()` also warns "CI procedure not
   developed")

We will follow the same validation structure as the paper: calibration diagnostics (`simCalibrationSim`-style) comparing Monte Carlo
expectations to population/full-data targets, a plasmode simulation
pipeline, and comparison of any new CI against
a trusted reference (bootstrap, or an independent implementation) before
considering it validated.

### Goal 1: Longitudinal/clustered plasmode simulation dataset
**Status:** Done (2026-09-04).
`mlmRev::egsingle` is the primary continuous-outcome plasmode dataset:
60 schools, 1721 children, 7230 rows; 3-level nesting (occasion in child in
school; 5-89 children per school, mean 28.7). `geepack::muscatine` is the
binary-outcome companion; `lme4::InstEval` (crossed) and
`mlmRev::Contraception` (few large sites) are later stress tests. The dataset
surveys are archived in `log/claudeLog.md`.

| Variable | Level | Type | Description |
|---|---|---|---|
| `schoolid` | school (60) | factor | school id |
| `childid` | child (1721), nested in school | factor | child id |
| `year` | occasion | continuous | centred time (-2.5 to 2.5) |
| `math` | occasion | continuous | **outcome** |
| `female`, `black`, `hispanic` | child | binary factor | time invariant |
| `size`, `lowinc`, `mobility` | school | continuous | school enrollment, % low income, % mobility |

Covariates are rescaled by fixed divisors (not z-scores):
`size_100 = size / 100`, `lowinc_10 = lowinc / 10`; fits use
`lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))`.
**Model A** (the only model currently used):
`math ~ year + female + black + hispanic + size_100 + lowinc_10 + (1 | schoolid/childid)`.

### Goal 2: Extend `resi_pe`/`resi_asymptotic` machinery to `lmer`/`lme`
**Status:** Point estimator implemented and calibrated; asymptotic CIs
implemented for `lmerMod` and `lme`; evaluated on egsingle and, out of sample,
on `mlmRev::star` (Goal 5c). The derivation is in `notes/resi_mixed_ci.qmd`.

**Point estimator (`RESI/R/resi_pe_mixed.R`).** `resi_pe.lmerMod` and
`resi_pe.lme` return one `RESI` per coefficient (`z2S`, with `unbiased`) and
per ANOVA term (`chisq2S`), with a **term-specific normalizing count**
(Lyu & Welsh, 2022):
- terms constant within the outermost grouping factor (intercept and
  school-level covariates such as `size_100`, `lowinc_10`) use `n = g`,
  the number of outermost groups (schools);
- all other terms use the number of groups at `level` (outermost = 1; for
  `egsingle`, `level = 2` gives `n = N` students). If `level` is omitted,
  level 1 is used with a message.
- A scalar `n` overrides the count for every term.
Extra columns (`include_level = TRUE`): `Term`, `n`, `Variation level` (the
lowest design level at which the term varies), `n level` (the grouping factor
whose count is `n`), and `Var prop <group>` (share of the design column's
sum of squares between units of each grouping factor, outermost first; the
remainder is within the innermost group). Covariance: `vcovfunc`
(default `clubSandwich::vcovCR`, `type = "CR3"` unless given; the calibration
uses `stats::vcov`). `cluster` sets the robust-variance cluster independently
of `n`. Tests: `RESI/tests/testthat/test-resi-mixed-scale.R`.
**Do not change the scaling factor without asking Simon first.**

**Asymptotic regime and targets.** With g schools and average m students per
school, the RESI depends on the design. Calibration targets the Lyu-Welsh
g, m -> Inf limit evaluated at the full-data ML estimates
(`lyuLimitResi()`); the exact finite-m value of the expected design is
`expectedDesignResi()` (both in `RESI/R/mixed_simulations.R`). Between-school
terms have a finite-m gap (school-level precision is
`g / (tau2_school + sigma2_w / m)`), partly clustered student covariates
(`black`, `hispanic`) a smaller one, and purely within-school terms (`year`,
`female`) essentially none. See `notes/resi_mixed_model_levels.qmd`.

**CIs (`RESI/R/resi_mixed_ci.R`, provisional).** `resi.lmerMod(...,
ci.method = c("normal", "qf", "cf", "none"), ci.design = TRUE)` adds
`2.5%`/`97.5%` columns; `resi.lme()` has the same arguments (shared helper
`.resiMixedWithCi()`). lme fits are mapped to the lme4 representation by
`.mixedCiBaseLme()` (pdSymm/pdLogChol/pdDiag/pdIdent; fits with
varStruct/corStruct or other pdMat classes warn and return point estimates).
Var(R_hat) is estimated from outermost-cluster (school) influence values:
outcome noise through beta_hat, sampling of the per-school information I_s
(random design, `ci.design`), the unit count n_k when it counts units below
the school, the meat U_s U_s' (robust only), and, for the model-based
covariance, the variance-component (psi) uncertainty via a numerical (RE)ML
Hessian. These feed the existing normal/QF/CF algorithms in
`resi_asymptotic.R`. `vcovfunc = stats::vcov` gives the model-based version;
`clubSandwich::vcovCR` the robust one. CR2 for unweighted `lmerMod` and
supported `lme` fits with a cluster uses the internal `.mixedCiCR2()` (identical
to clubSandwich, much faster). The remaining derivation review is the robust
CR2 influence approximation (unadjusted score perturbation and omission of
the variance-parameter derivative).

**Files:** `RESI/R/resi_pe_mixed.R`, `RESI/R/resi.R` (`resi.lmerMod`,
`resi.lme`), `RESI/R/resi_asymptotic.R`, `RESI/R/mixed_simulations.R`.

### Goal 3: `resi_pe`/`resi` methods for `gam` and `bam` (mgcv)
**Status:** Complete (2026-12-10). Point estimates and CIs use the lm/glm path on
the fixed-basis refit; validated at the package level (see the GAM package-level
evaluation below). Known limitation: s(bmi)-type slow convergence at n <= 2000.
**Description:** Add `resi_pe.gam`/`resi.gam` (and `bam` inherits from class
`c("bam","gam","glm","lm")`, so a shared method may be possible) supporting both
a coefficients-style table (parametric terms) and an ANOVA-style table
(parametric + smooth terms, using `mgcv`'s own Wald test for smooths via
`summary.gam`/`anova.gam`).
**Design decisions:**
- Target: T2(k), the fixed-basis projection RESI, for consistency with other
  RESI implementations; basis-free T1 is deferred.
- Smooth terms use mgcv's Wald statistic and `Ref.df`; the CI should invert
  the corresponding quadratic form, reusing RESI's QF method where its
  reference law applies.
- The current GAM/bam intervals use coefficient covariance conditional on
  the fitted smoothing parameters; uncertainty from estimating those parameters
  is not added as a separate component and coverage remains under evaluation.
- Propagate uncertainty through the standardized effect (coefficients,
  design moment, and scale/meat), as in the lm RESI implementation, not just
  the coefficient covariance. Two frameworks, same T2(k) target: (1) the
  standard lm RESI path on the spline columns (unpenalized fixed-k basis);
  (2) the penalized REML fit with propagation at fixed lambda-hat. Propagating
  lambda-hat through the REML score is not being pursued. Use the Gaussian
  quadratic form as the asymptotic reference; the prototype's finite-df
  mixture is a separate heuristic.
- Two covariance roles, kept separate. (a) The estimator covariance
  (`vcovfunc` + `vcov.args`, e.g. `type = "HC0"`/`"HC3"`; default
  `sandwich::vcovHC` = HC3 for lm/glm) defines the RESI point estimate and the
  point at which S is linearized. (b) The CI covariance (the variance of that
  estimator's influence function) is always robust HC3 (`type` in
  `resi_pe_asymptotic`, default HC3, which `resi()` always uses), even for a
  parametric estimator: coefficient and meat perturbations are leverage
  adjusted with 1/(1 - h) (penalized analogue: mgcv `hat`). Targets are
  population values: HC0 sandwich (robust) or mean squared residual (model) on
  the full data, as in the lm CI validation.
- All simulations place knots from each drawn sample (mgcv/`ns()` defaults),
  not fixed full-data knots, matching the lm CI validation.
- The default covariance is mgcv's model-based `Vp`. A user-supplied
  `vcovfunc` may provide another supported covariance (including
  `stats::vcov(..., sandwich = TRUE)`); `sandwich::vcovHC` is not the gam
  covariance implementation.
- Initial CI validation targets Gaussian gam/bam fits and the established
  fixed-basis target. Use sampling-based calibration and performance studies
  as the primary evidence, following the linear/mixed-model plasmodes.
  For GAMs, start with pairs drawn from the insurance data and full-data
  projection targets; knots are placed per sample. Use synthetic scenarios as
  diagnostics.
  Discrete bam and other families require separate validation.
**Validation:** Point estimates were calibrated before CI development:
`tests/run_gam_calibration.R` covers base, step, weak-curve, and heteroskedastic
scenarios, while `tests/run_gam_insurance.R` evaluates pairs resampling of the
insurance data. Results are in `gamCalibrationSim/gam_calibration_report.html`
and the GAM note. The initial CI implementation is in `RESI/R/resi_pe_gam.R`;
`tests/run_gam_ci_coverage.R` evaluates coverage against T2(k) across the same
scenarios and includes the bam engine for the base scenario. Coverage results
are preliminary: a 100-replicate base pilot (n = 200, 1000; k = 5; gam/bam;
model-based and sandwich covariance) completed without fit/CI failures.
Smooth x1 coverage was 0.83-0.87 at n = 200 and 0.90-0.92 at n = 1000;
smooth x2 coverage was 0.90-0.95. Other terms were roughly 0.90-0.98.
This pilot preceded the fractional-df bookkeeping refinement and suggests
undercoverage, so the latest implementation needs another run and broader
scenarios before the CI method is considered validated. The pilot output is
`gamCalibrationSim/gam_ci_coverage_pilot_pre_trace.rds`; shared DGP and truth
code is in `tests/gam_calibration_lib.R`.
`tests/run_gam_ci_propagation.R` compares frozen and propagated Gaussian
references for the same unpenalized projection, alongside the penalized
frozen comparator. It defaults to the insurance plasmode, with the synthetic
scenarios available as a diagnostic. The derivations and pilot results
are in `notes/resi_mixed_ci.qmd`; no package defaults have changed.
`tests/run_gam_ci_benchmark.R` (output
`gamCalibrationSim/gam_ci_benchmark_insurance.rds`; 500 insurance draws at
n = 500 and 1000, k = 10, per-sample knots, exact full-data T2(k) targets)
compares the standard lm RESI path on the spline columns, the propagated
unpenalized fit, the penalized REML fit propagated at fixed lambda-hat, and
the current frozen package GAM CI. Estimator settings: model-based, HC0, HC3;
the CI covariance is HC3 unless labelled otherwise. Comparators: `lm_prefix`
(the pre-fix package lm CI with an HC0 estimator, which was built on the HC3
statistic, so its bounds equal the HC3 bounds; verified against the committed
package), `lm_ci_hc0` (HC0 in both roles), and the frozen GAM CI, whose only
robust option is mgcv's sandwich (HC1-type n/(n - edf) scaling, no leverage
weights, plus Vp - Ve), so it has no HC0/HC3 variant. Smoker coverage
(truth 2.53 robust, 1.63 model), n = 500 / 1000, 500 reps, MCSE about 0.01:
HC0 estimator with HC3 CI 92/93%; HC0 in both roles 83/90%; pre-fix package
37/67%; HC3 estimator 37/67% (unchanged by the fix). The HC3 shortfall is
point-estimate bias (-0.51/-0.22 vs HC0 -0.07/-0.03), not CI variance.
Penalized propagated: model 92/93%, HC0 81/88%, HC3 69/78%; frozen GAM CI
model 34/34%, mgcv sandwich 21/19%. At n = 1000 the HC0-estimator lm path
covers 85-96% across ANOVA terms (s(bmi) 85%); the penalized propagated
fit's weak s(bmi) (near-boundary lambda-hat) covers 65% (robust) and 81%
(model). The propagated GAM influence includes the derivative of the meat
through beta-hat (nonzero under misspecification), which the package lm/glm
influence omits; with HC3 estimator weights it is unstable at high leverage
(smoker width 1.03 vs 0.58) and does not fix the bias. The
`basis_no_meat_beta` method reproduces the package (within 0.01 coverage).
Estimator/CI covariance split (2026-12-07; proposal, package defaults not
changed): `tests/run_hc_split_lmglm.R` (output `gamCalibrationSim/hc_split_lmglm.rds`;
1000 reps, n = 100/200/500/1000, the `insurancePlasmodeSim` lm/glm robust
formulas, HC0 targets) compares HC3 estimator + HC3 CI (current), HC0
estimator + HC3 CI, and HC0 in both roles. lm: the split removes the HC3
bias (smoker -0.22/-0.12/-0.05/-0.02 vs about 0) and raises smoker
coverage to 95/94/95/93% (from 70/81/88/91%). glm: comparable at n >= 200; at
n = 100 the HC0 estimator is unstable under quasi-separation (about 12% of draws
have RESI > 5) and biased upward for small terms. GAM extensions
(`gam_ci_benchmark_insurance_k5.rds`, n = 250/500/1000; `..._k10_n250.rds`):
the HC0 estimator lm path covers 93% on average at k = 5 and 90% at k = 10,
n = 250 (HC3 estimator: 82% and 68%; smoker 7% at k = 10). Open issue: s(bmi)
undercovers as n grows (k = 5: 95/85/82%) with no bias; its CI-implied SD is
about 0.7 of the empirical SD.
Package split implemented (2026-12-08): `resi()`/`resi_pe()`/`resi_pe_asymptotic()`
take `vcovfunc`/`vcov.args` (tests, default HC3), `resi.vcovfunc`/`resi.vcov.args`
(RESI point estimate; NULL = unadjusted HC0 version of `sandwich::vcovHC`, else
`vcov.args`), and `ci.vcov.type` (CI, default HC3; `type` deprecated). Documented
in the "Covariance estimators" section of `?resi`. lm and glm both use it.
s(bmi) diagnosis (2026-12-08; `tests/diag_sbmi_*.R`, k = 5): not knots (fixed
population knots give the same coverage). b-hat behaves (oracle-V Wald matches the
noncentral chi-square); the excess variance comes from V-hat. Asymptotic n Var(S)
for s(bmi): package influence (residuals frozen) 1.43-1.54, exact numerical IF
including the meat derivative through beta-hat 1.67, Monte Carlo at n = 4000 1.93
(s(bmi):smokeryes 2.87 / 3.70 / 3.91). The sample estimate of u'Sigma_R u is biased
low (n = 1000 mean 1.03 vs population 1.54) because 74% of the s(bmi) influence
variance comes from 1% of the population (bmi extremes near the boundary knots).
Undercoverage grows with n because the V-hat term grows relative to the chi-square
term (n S^4 vs S^2). Convergence (`tests/diag_sbmi_conv.R`): the package variance
estimate converges (n = 1k/4k/16k/64k: 1.04/1.59/1.61/1.56) to its population
value 1.54, not to the true limit (MC 1.74-1.84; exact IF 1.67), so the large-n
undercoverage is the omitted meat-through-beta-hat term; the finite-sample bias is
transient. Meat-through-beta term (approved for evaluation 2026-12-08): added to
`.resi_contrast_ext` (robust lm/glm) behind `options(RESI.ci.meat_beta)` (default
TRUE since 2026-12-08). Matches the numerical IF exactly (lm s(age)/s(bmi)/s(bmi):smoker 9.93/1.77/3.78;
glm smoker 8.11 vs 6.75 without). GAM lm path (`tests/run_gam_meatbeta_eval.R`, paired,
`gamCalibrationSim/gam_meatbeta_eval_k5*.rds`, `_k10.rds`): modest gains on most smooths;
k = 5 s(bmi) with the term 0.83/0.85/0.93/0.93/0.95 at n = 1k/2k/4k/8k/16k (CI SD equals
empirical SD from n = 4000), so the remaining n <= 2000 shortfall is slow convergence of
the variance estimate. insurancePlasmodeSim (`plasmode/qf_split_meatbeta`): neutral on
average; lm smoker 0.926/0.931 -> 0.954/0.947 at n = 1000/5000. Default: on (Simon chose "on"); option `RESI.ci.meat_beta = FALSE` disables it.
insurancePlasmodeSim (qf, 1000 reps, default n grid) with the split vs commit b11560a
(`gamCalibrationSim/plasmode/qf_split`, `qf_b11560a`): robust lm mean coverage
0.945/0.931/0.945/0.950 vs 0.879/0.898/0.925/0.940 at n = 50/100/200/500 (smoker
0.975/0.958/0.957/0.954 vs 0.520/0.715/0.834/0.910); robust glm equal at n >= 200
(within Monte Carlo error) but at n = 50/100 the HC0 estimate is unstable under
separation (smoker bias 3.6/0.25). Parametric settings unchanged.
Robust glm smoker undercoverage at n = 1000-5000 (0.92/0.88/0.91; same in b11560a,
0.92/0.89/0.90) diagnosed 2026-12-08: near-separation in the plasmode population
(beta_smoker = 6.3; only 7 of 274 smokers have charges <= 15000). Those 7 points carry
87% of the population influence variance of S (IF skewness 11, kurtosis 156), so the
per-sample SE is noisy (CV 0.19/0.12 at n = 2000/5000) and negatively correlated with
S-hat; oracle-SD intervals cover 0.94-0.96, so the target and average variance are
correct. Large-n run (`plasmode/qf_split_meatbeta_largen/sim_raw`; n = 50000 glm stopped): coverage 0.947/0.946 at
n = 10000/20000 (SD ratio 1.00, CV(se) 0.04). Slow convergence, not a bug. Robust glm
replicate failures at n = 50/100 (about 18%) are pre-existing (b11560a 820/863 of 1000).
GAM package rewiring (2026-12-08, approved by Simon): `resi_pe.gam`/`resi.gam` now
refit the fit's model matrix (`predict(type = "lpmatrix")`, one matrix term per
parametric term and smooth) as an unpenalized `lm` (Gaussian identity) or `glm`
(other standard families), treating the basis as fixed, and use the lm/glm RESI and
CI machinery (`.gamAsLm`, `.gamLmResi`). The defaults are:
- tests: mgcv `Vp` via `summary.gam` (`vcovfunc`);
- RESI estimate: HC0 (`resi.vcovfunc`/`resi.vcov.args`);
- CI: HC3 plus the meat-through-beta-hat term (`ci.vcov.type`); `ci.method` is one of qf/normal/cf/none.

The RESI comes from the unpenalized refit even when the gam is penalized. The old
frozen-standardization QF CI helpers (`.gamQfTransform`, `.gamQfContrast`,
`.gamCi`) were removed. If the refit is unsupported (extended or general families,
non-unit prior weights, offsets, or a rank-deficient refit such as `bs = "re"`
alongside an intercept), the function warns and falls back to the `summary.gam`
RESI without CIs. Terms with no penalty null space get NA. This reproduces the
benchmark `gam_as_lm` + `lm_resi_tables` (HC0) exactly.
GAM package-level evaluation (2026-12-10; `tests/run_gam_package_eval.R`, output
`gamCalibrationSim/gam_package_eval_{family}_k{k}.rds`, 1000 reps, penalized REML
`gam` fits, knots placed per sample, targets = population T2(k) from the unpenalized
full-data fit). Every replicate succeeded. Default (robust) ANOVA qf coverage:
- Gaussian k = 5 (n = 250/500/1000/2000): 0.91-0.98 for all terms except s(bmi),
  which covers 0.95/0.84/0.81/0.83;
- Gaussian k = 10: 0.88-0.99 at n = 250 (s(bmi):smokeryes 0.66) and 0.90-0.97 at
  n >= 500, except s(bmi) 0.99/0.94/0.89/0.85;
- binomial k = 5 (n = 500/1000/2000/4000): 0.93-0.98 except s(bmi)
  0.87/0.80/0.77/0.86.

Coefficient coverage (excluding the intercept) averages 0.93-0.95 (robust) and
0.88-0.95 (model). Relative bias of the robust estimate is below 3% at the largest n,
except s(bmi) (-9%; truth 0.07) and binomial sex (truth 0.003). The s(bmi) shortfall
matches the earlier diagnosis (slow convergence of the variance estimate, from
influence concentrated at the bmi extremes). The model-based option undercovers smoker
at small n (Gaussian k = 10: 0.50/0.74/0.85/0.92) because the population is
heteroskedastic.

`bam` vs `gam`: same knots, and each smooth spans the same columns (residual
1e-13), but a different basis within each smooth. The RESI and the normal CI agree
exactly. Multi-df qf bounds differ by up to 0.007 because `Sigma_R` (and hence the
qf) depends on the parameterization through the Sigma-hat^{-1/2} rotation; only
directions orthogonal to R are affected. The same happens for an lm term `B` vs
`B %*% A` (about 1e-4), and tightening the imhof/uniroot tolerances does not change
it. Documented in `?resi`; test added. Not changed (it would change the qf theory).
**Files:**
- Implementation/tests: `RESI/R/resi_pe_gam.R`,
  `RESI/tests/testthat/test-resi_pe_gam.R`
- Simulation: `tests/gam_calibration_lib.R`,
  `tests/run_gam_ci_coverage.R`,
  `tests/run_gam_ci_propagation.R`, `tests/run_gam_ci_benchmark.R`,
  `tests/gam_insurance_lib.R`,
  `gamCalibrationSim/gam_ci_coverage_pilot_pre_trace.rds`
- No mixed-model/CS-RESI distinction applies to GAM/bam fits.

### Goal 4: `resi_pe`/`resi` methods for `gamm` (mgcv, PQL via nlme/lme4)
**Status:** Not started
**Description:** `mgcv::gamm()` returns a list with a `$gam` component (for
prediction/summary of smooth terms) and an `$lme` (or, for `gamm4`, an `lmer`)
component (for the mixed-model machinery / random effects). Need a dispatch
strategy that reuses Goal 2 (lme/lmer CI) and Goal 3 (gam smooth terms).
**Key design decisions:**
- [FILL IN] Should `resi()` dispatch on the whole `gamm` list object, or should
  users pass `model.full$gam` / `model.full$lme` explicitly? What's the
  RESI target — the marginal/fixed-effect + smooth structure (`$gam`) or the
  mixed-model longitudinal structure (`$lme`), or both (CS-RESI/L-RESI as in
  Goal 2)? SNV: In this context, we probably want CS-RESI and L-RESI reported and the things we learn in the above goals will help to nail down the details, here.
- Is `gamm4::gamm4` (lme4-based) in scope in addition to `mgcv::gamm`
  (nlme-based)? Yes
**Expected behavior / acceptance criteria:** [PROPOSED — confirm or edit] By
"acceptance criteria" I meant a concrete, checkable definition of "this goal is
done." Proposed for `gamm`:
  1. `resi()`/`resi_pe()` dispatch correctly on `gamm`/`gamm4` objects and return
     both CS-RESI and L-RESI (per your note above) for parametric terms, plus a
     RESI for each smooth term (reusing Goal 3's smooth-term approach on the
     `$gam` component).
  2. Point estimates match a cross-check: e.g. CS-RESI from `gamm`'s `$gam`
     agrees with the plain `gam` fit (ignoring the random effect) on the same
     data within tolerance, and L-RESI agrees with fitting the equivalent
     `lmer`/`lme` directly on the parametric part.
  3. CI coverage for both CS-RESI and L-RESI hits nominal levels in the
     calibration/plasmode simulation from Goal 5, for both `mgcv::gamm` and
     `gamm4::gamm4` fits.
**Files:** [FILL IN]

### Goal 5: Validation (plasmode + calibration, per paper structure)
**5a. Hybrid plasmode calibration (done for the point estimator).**
`RESI::hybridPlasmodeSim()` (`RESI/R/mixed_simulations.R`), run by
`tests/run_hybrid_plasmode.R`, writes
`resiLongCalibrationSim/hybrid_plasmode_{summary,resi_summary}.rds`; the
report is `resiLongCalibrationSim/calibration_report.Rmd`.
Design per replicate:
1. Draw `n_schools` school profiles with replacement from the 60 schools;
   within each, draw students with replacement, `round(n_per_site * m_i / mean(m_i))`
   of them (proportional to observed size m_i). Each student keeps all rows
   and every draw gets a new id.
2. Generate `math = X beta + b_school + b_child + e` from the full-data ML
   Model A fit; random effects are drawn with replacement from the BLUP pools,
   each centred and rescaled to the fitted variance component (1/G
   variance); `e ~ N(0, sigma2)`.
3. Refit Model A by REML; compute `resi_pe(fit, vcovfunc = stats::vcov, level = 2)`.
Grid: `n_schools in {15,30,60,100}` x `n_per_site in {25,100,200}`,
1000 replicates per cell, `RNGkind("L'Ecuyer-CMRG")`, `set.seed(2026)`,
24 cores (~1.5 h).
Reported per cell: successful fits; coefficient and variance-component bias;
`mean_model_se / mc_sd` (target 1); MC SD scaled by `sqrt(n_k)` relative to
the Lyu-Welsh per-unit SE `sqrt(n_k V_kk)`, with design-averaged per-unit SE
ticks (`designAveragedSe()`, the finite-(g, m) reference; cached in
`resiLongCalibrationSim/design_averaged_se.rds`); RESI means relative to the
Lyu limit with fixed-m bands S_m. Figure: between-school terms vs
within-school terms in separate columns.
Why not resample real outcomes: a full two-stage bootstrap of the real data
gave inconsistent SEs (Simon's hypothesis: unmodelled slope heterogeneity);
history archived in `log/claudeLog.md`.

**5b. Trusted reference.** Coverage is evaluated against the known
simulation truth (Lyu limit and S_m), so no bootstrap reference is required
for the mixed-model CIs.

**5c. CI coverage** for the mixed-model CIs (Goal 2): complete on the full
`n_schools` `{15, 30, 60, 100}` by `n_per_site` `{25, 100, 200}` grid,
1000 attempted replicates per cell, seed 2027. Model A (lmer and lme) is in
`resiLongCalibrationSim/mixed_ci_coverage_full.rds`; Model B (lmer) is in
`mixed_ci_coverage_B_full.rds`. Out-of-sample STAR coverage is in
`star/star_ci_coverage_full.rds`. Across non-intercept coefficient terms and
cells, mean coverage is about 0.94-0.95 model-based, about 0.93 for CR2-t,
and about 0.92 for CR2; weakest CR2 coverage is about 0.82 for `year` at
15 schools, improved to about 0.86 with CR2-t. Model A lme/lmer coverage
agrees closely. ANOVA QF/CF generally improve small-sample, near-boundary
coverage over normal-reference intervals. Successful replicates range from
811-1000 for Model A, 999-1000 for Model B, and 963-1000 for STAR. The
data-driven coverage figures and summary are in
`resiLongCalibrationSim/calibration_report.Rmd` (render with
`rmarkdown::render()`); the run drivers are `tests/run_mixed_ci_coverage.R`
and `tests/run_star_validation.R`.

**5d. Out-of-sample validation on `mlmRev::star`** (Tennessee STAR; chosen
by Claude because Simon was unavailable): same framework, data preparation in
`tests/star_data.R` (rare categories merged: `black` indicator, school type
city/suburb/rural; student id made unique within school; `fl_10` =
school free-lunch percentage / 10), model
`math ~ yrs + sx + black + ses + cltype + schtype3 + fl_10 + (1 | sch/sid)`.
`tests/run_star_validation.R [calibration|coverage]` runs the 4 x 3
calibration grid (seed 2026) and full 4 x 3 coverage grid (seed 2027, lmer)
and writes `resiLongCalibrationSim/star/*.rds`; report
`resiLongCalibrationSim/star/star_validation_report.Rmd`. Replicates whose
design loses a factor level (rank-deficient X) are counted as failed fits
(`n_success`).

<!--
SNV: I commented this because we won't focus on bug fixes for this project.
## Known Issues / GitHub Issues
Open issues on `statimagcoll/RESI` as of 2026-09-04 (none currently target
gam/bam/gamm/lmer/lme CIs directly — this project opens that scope):

| # | Title | Status | Notes |
|---|-------|--------|-------|
| 42 | Add support for rms models | Open | Out of scope for this project unless requested |
| 25 | resi_pe.geeglm CS-RESI replaces weights | Open | Bug; out of scope but worth being aware of since CS-RESI logic is shared/mirrored for `lmerMod` |
| 14 | Add LR test option (?) | Open | Out of scope unless requested |
| 12 | add support for robustbase models | Open | Out of scope unless requested |

--- -->

## Design Decisions Log

Record settled decisions here to avoid relitigating them in future sessions.

| Decision | Rationale | Date |
|----------|-----------|------|
| Cloned `RESI` from `https://github.com/statimagcoll/RESI` master branch (commit `b11560a`) | User-specified source of truth for the package repo | 2026-09-04 |
| Surveyed `lme4`, `nlme`, `geepack` datasets for a >=1000-subject longitudinal plasmode base; `geepack::muscatine` (4856 subjects) is the only candidate meeting the size requirement, but has a binary outcome only | Documented in Goal 1 pending user confirmation | 2026-09-04 |
| Installed `mlmRev`, `JM`, `joineR`, `merTools` locally (not added to `DESCRIPTION` yet) to search for a >=1000-subject continuous-outcome longitudinal dataset | Extended search requested by user | 2026-09-04 |
| Recommend `mlmRev::egsingle` (1721 children, 60 schools, 3-level growth-curve data, continuous `math` outcome) as the primary plasmode dataset; keep `geepack::muscatine` as the binary-outcome companion; keep `lme4::InstEval` (crossed) and `mlmRev::Contraception` (few large sites, cross-sectional) as secondary/later test cases | Resolves the "continuous outcome + >=1000 subjects" gap from the first search; pending final user confirmation and model formulas | 2026-09-04 |
| Goal 5 split into 5a (calibration-consistency of coefficients/variance components — no RESI variance yet) / 5b (validate against trusted reference) / 5c (new CI coverage); 5a is the agreed starting point for implementation | User: "I would start by writing and running calibration simulations... we don't know the RESI variance for these models yet" | 2026-09-04 |
| Confirmed `mlmRev::egsingle` + `geepack::muscatine` as the datasets; will fit both a random-intercept-only model (A) and a model with a random slope for `year` (B) on `egsingle` for the Goal 5a calibration check | User confirmed via question round | 2026-09-04 |
| Fixed Model A/B `lme4` convergence warning by standardizing `size`/`lowinc` (full-data mean/SD, fixed constants) and using `lmerControl(optimizer = "bobyqa")`; both models now fit with 0 convergence warnings | User: "consider scaling covariates first" | 2026-09-04 |
| Confirmed nested (not crossed) 3-level design and 60 total schools (5-89 children/school, mean 28.7); implemented two-stage hierarchical plasmode resampling (schools, then children within each drawn school) in `.longSimResampleHierarchical()`, replacing the earlier single-stage (pool-all-children) prototype | User: "it is nested not crossed... you might have to resample school, then resample student" | 2026-09-04 |
| Added `longitudinalCalibrationSim()` to `RESI/R/simulations.R` (Goal 5a), following `insurancePlasmodeSim()`'s conventions (`sim_raw/`, `summary_table.rds`), with `parallel::mclapply` over replicates defaulting to `mc.cores.reps = 24`; added `mlmRev` to `DESCRIPTION` Suggests; created `main.R` at the project root with copy-paste run lines; skipped random-effect variance-component SEs entirely | User: "Add it into simulations.R... 24 cores being the default... Write a main.R script... Don't care about SEs for RFX" | 2026-09-04 |
| Implemented Lyu & Welsh (2022) asymptotic scaling correction in `RESI/R/resi_pe_mixed.R` (lines 144-156); between-cluster parameters now use n=n_schools, within-cluster use n=n_schools×n_per_site. Verified with 60% reduction in systematic bias slopes; re-ran 1000-replicate calibration simulations and regenerated calibration report | Systematic linear bias growth with n_per_site violated asymptotic theory; investigation revealed single normalization factor applied to all terms instead of term-specific factors per Lyu & Welsh | 2026-10-?? |

| Removed the full-bootstrap pipeline (`longitudinalCalibrationSim()`, `main.R`, synthetic/plasmode/`make_*` scripts and their outputs); moved the hybrid plasmode and the Lyu-limit helpers into `RESI/R/mixed_simulations.R` (`hybridPlasmodeSim()`); history moved to `log/claudeLog.md` | User: delete superseded code (git keeps it), simulation into the package | 2026-11-15 |
| Correction to the 2026-10-?? row above: the term-specific `n` (g for between-school, N for within-school terms) is the Lyu-Welsh normalization; the "60% reduction in bias slopes" claim was not independently verified. RESI/SE targets are the Lyu-Welsh g, m -> Inf limit at the full-data ML estimates | Settled with Simon (checkpoints 001-002) | 2026-11-15 |
| Mixed-model CIs: model-based and robust CR2 (school-clustered) covariance; Normal/QF/CF; coverage of both the Lyu limit and S_m; reduced grid first; wire into `resi.lmerMod`/`resi.lme` | User decisions | 2026-11-15 |
| Mixed CIs implemented with the note's proposed defaults (design term included, `ci.design = FALSE` to drop; numerical-Hessian psi term for model-based; robust drops psi and uses unadjusted U_s in the meat term; normal/chi-square quantiles; `lmerMod` only) | Simon unavailable when asked; awaiting review | 2026-11-15 |
| Fixed a sign error in the large-noncentrality branch of `.resi_ci_qf` (`resi_asymptotic.R`; affects lm/glm QF CIs whenever n S^2 / Sigma_R or the observed statistic exceeds 1e4) | Found by the mixed CI coverage simulation (`year` ANOVA QF coverage 0.26) | 2026-11-15 |
| `lme` CIs via mapping to the lme4 V = sigma^2(I + Z Lambda Lambda' Z') representation (`.mixedCiBaseLme()`); unsupported lme structures fall back to point estimates with a warning | User asked for lme intervals | 2026-11-16 |
| `.resi_ci_qf` 1-df case always uses the exact identity P = Phi(sqrt(lambda) - sqrt(q)) + Phi(-sqrt(lambda) - sqrt(q)) instead of `pchisq` (which loses precision for large arguments) | Numerical accuracy; slightly changes lm/glm 1-df QF intervals | 2026-11-16 |
| `hybridPlasmodeSim()` drops replicates whose refit has fewer fixed effects than the truth (a factor level lost in the resampled design) | Needed for `star` (rare levels); never triggered on egsingle | 2026-11-16 |
| Out-of-sample dataset `mlmRev::star`; egsingle coverage rerun with lmer and lme in every replicate; work pushed to branch `mixed-resi-ci` in both repos, no PR | Simon unavailable when asked; defaults chosen by Claude | 2026-11-16 |
| Review of mixed CI note: design term included (approved); numerical-Hessian psi (approved); robust CR2 version tentatively approved pending Simon's closer read; reference distribution: model-based stays normal/chi-square, t(g-1)/F(., g-1) for CR2 to be evaluated and adopted automatically (no new option) if it helps | Simon's review | 2026-11-17 |
| Goal 3 (gam/bam) acceptance: calibration simulations of point estimates (MC mean vs truth, SE vs MC SD) must look as good as the mixed-model results before any CI work; compare several point-estimate constructions because mgcv smooth-term F/chi-square statistics can be biased | Simon | 2026-11-17 |
| Model B (egsingle random slope): `(1 | schoolid) + (year | childid:schoolid)`; simulation code (`hybridPlasmodeSim`, `lyuLimitResi`) generalised to child-level random effects with general Z_j; school level still intercept-only | Simon chose the child-level slope specification | 2026-11-17 |
| Mixed RESI sample size `n`: a term with a random slope at a level coarser than its own n level uses the number of units at that slope level (between-cluster terms still use g; user-supplied `n` unchanged) | Simon approved the scaling rule | 2026-11-17 |
| CR2 (robust) mixed CIs use a t(g-1) / F(., g-1) reference automatically (`ref.df = NULL` default; model-based stays normal). QF/CF use the noise-only form (t noise, unscaled signal), integrated over W with 20-node generalized Gauss-Laguerre; g=15 coverage of S_m rose from about 0.89-0.91 to 0.92-0.94 on egsingle and STAR | Simon: "Do option 1 if it does not lose significant precision" | 2026-11-17 |
| Goal 3 (gam/bam) design: target T1 = basis-free S_j^2 = E[(f_j - projection onto other terms)^2]/sigma^2 (fixed-basis T2 reported as diagnostic); df correction = Ref.df (edf1); covariance = mgcv default Vp only (Ve, Vc, sandwich not considered; revisit if calibration fails); zero-null-space terms (bs="re", select=TRUE, shrinkage) excluded from v1 (warn, NA); Gaussian family first | Simon (notes/resi_gam.qmd questions) | 2026-11-17 |
| `resi_pe.gam` implemented (RESI branch `gam-resi`, PR statimagcoll/RESI#58) per the Goal 3 design. Exclusion of zero-null-space terms matches mgcv's `reTest` condition (penalized and `null.space.dim == 0`, which includes shrinkage bases and `select = TRUE`). Insurance resampling evaluation uses the full-data fixed-basis projection T2(k) (knots fixed from the full data) as the target, because T1 is not well defined under pairs resampling; to be confirmed by Simon | Simon approved gam implementation; asked for an insurance resampling evaluation with smoker x nonlinear age | 2026-11-18 |
| Goal 3 target revised: T2(k), the fixed-basis projection noncentrality (supersedes T1), for consistency with RESI for other misspecified models; T1 (basis-free) needs a nonparametric approach and is deferred. Covariance: parametric (`Vp`) unless accurate robust software exists; mgcv `vcov.gam(sandwich = TRUE)` evaluated against the robust T2(k). Behaviour of lambda-hat is mgcv's responsibility; calibration adds realistic scenarios (threshold effect/truncation, weak curve with large lambda-hat, heteroskedastic errors). Insurance target (full-data fixed-basis fit, sigma^2 = mean squared residual) confirmed as parametric T2(k) | Simon | 2026-11-20 |
| GAM CIs: benchmark (1) standard lm RESI on the spline columns and (2) penalized REML fit with propagation at fixed lambda-hat; do not propagate lambda-hat via the REML score. All simulations use per-sample knot placement. Robust estimation uses HC3 (HC0 only for full-data targets) | Simon: "Don't do step 3, just steps 1 and 2"; random knots "is the scenario we should be evaluating in all simulations"; HC3 "consistently performs better" | 2026-12-04 |
| Estimator covariance (`vcovfunc`/`vcov.args`) defines the RESI estimate and the linearization point of S; the CI covariance is always robust HC3 regardless of the estimator. `.resi_contrast_ext` now linearizes at `vcovmat_n` (meat = A (nV) A) for robust lm/glm; default output unchanged. Default estimator stays `sandwich::vcovHC` (HC3) | Simon: "The CI routine should use HC3 ... consistently regardless of what covariance estimator is used to compute the point estimate"; keep the HC3 default and compare HC0/HC3 bias | 2026-12-05 |
| Three covariance roles implemented for lm/glm: tests `vcovfunc`/`vcov.args` (HC3), RESI estimate `resi.vcovfunc`/`resi.vcov.args` (NULL = HC0 for `vcovHC`), CI `ci.vcov.type` (HC3). Regression tests pin old HC3 values via `resi.vcov.args = list(type = "HC3")` | Simon: "use the arguments you describe in the table and document clearly, but concisely"; "use the lm approach for glm to be consistent" | 2026-12-08 |
| Meat-through-beta-hat influence term included by default in the robust lm/glm CI variance (`options(RESI.ci.meat_beta = FALSE)` to disable); validated against the numerical influence function; glm hand-computed test updated to include it | Simon chose "on" after the GAM/plasmode evaluation | 2026-12-09 |
| GAM `resi`/`resi_pe` use the lm/glm path on the unpenalized fixed-basis refit of the model matrix: tests mgcv `Vp`, RESI HC0, CI HC3 + meat-through-beta term; fallback to the `summary.gam` RESI (no CI) for weights, offsets, extended families, or rank-deficient refits | Simon approved "rewire GAMs onto the lm path" | 2026-12-08 |
| Mixed-model covariance split: tests `vcovfunc` (CR3), RESI estimate CR0 (`resi.vcovfunc`/`resi.vcov.args`; `vcovCR` maps to CR0), CI uses CR2-adjusted cluster scores in the influence (`ci.vcov.type = "CR2"`, t(g-1) reference). Meat-through-beta term not added to the mixed CI (open question) | Simon approved the split, pending re-evaluation (`resiLongCalibrationSim/split_eval`) | 2026-12-08 |
| Mixed split evaluation (`resiLongCalibrationSim/split_eval`, 1000 reps, g = 15/100 x m = 25/200, Models A/B (lmer) and STAR). Non-intercept, normal-method coefficient coverage of S_m (mean/min over terms): split-CR2 0.94-0.95/0.91-0.94 at g = 15 vs old (CR2 estimate, CR0 scores) 0.91-0.92/0.85-0.90; at g = 100 split 0.943-0.949 vs old 0.936-0.944. QF ANOVA split 0.944-0.956 vs old 0.919-0.950. But the CR0 estimate is biased upward at small g: median relative bias +23% at g = 15 (old +8%, model-based -1% to -3%) and +2-3% at g = 100 (old +1%). STAR g = 15, m = 200 has a few huge CR2-score SEs (mean SE 0.91 vs MC SD 0.52 for yrs; median width fine). Default not yet confirmed | Pending Simon | 2026-12-09 |
| Mixed default kept as split-CR2 (CR0 estimate, CR2 CI scores) after the CR2-CR2 comparison (`split_eval/*_cr2cr2*`, STAR rerun `*_cr2fix*`; A/B/STAR, 1000 reps). At g = 15: split coverage mean .939-.957 (min >= .912), median bias +13% to +26%; CR2-CR2 bias +6% to +10% but min coverage .876-.899; model-based bias about 0, coverage >= .915. At g = 100 all equivalent (bias <= 3%). Small-g bias documented in `?resi` with alternatives (`resi.vcovfunc = stats::vcov`, `resi.vcov.args = list(type = "CR2")`). STAR SE outliers were a bug: the fast CR2 floored singular G_s eigenvalues (a cluster alone at a schtype3 level, leverage 1) instead of using clubSandwich's generalized inverse; fixed in RESI 73769e7 with a regression test (split SE ratio 5.0/16.4 -> 0.92/0.89, coverage unchanged) | Simon chose "Keep split-CR2" | 2026-12-11 |
| qf CIs for multi-df terms depend slightly on the term's parameterization (bam vs gam basis, contrast coding, square-root choice), via the Sigma-hat-dependent rotation of R (orthogonal to R; second order, difference O(1/n) vs width O(n^-1/2)). Normal CIs and point estimates are invariant. Documented; an invariant qf (drop the rotation part of Sigma_R) is optional future work | Explained to Simon; no change requested | 2026-12-11 |
