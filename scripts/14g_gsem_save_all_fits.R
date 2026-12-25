# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 14 (Multi-trait GenomicSEM): Saved record of every model fit in Table S12
# Manuscript: Sec 3.1, 3.10; Tables S3, S12
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/genomic_sem/gsem_fit_indices.tsv, gsem_parameter_estimates.tsv,
#               gsem_ldsc_matrix.tsv, gsem_ldsc_sampling_covariance.tsv,
#               gsem_rg_difference_tests.tsv, gsem_unconstrained_stopping_points.tsv
#               (LDSC log: results/genomic_sem/5trait_ldsc_record_ldsc.log)
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
## Step 14g (R1, 2026-12-24): 14 and 14e print some numbers of Table S12 without saving them:
## the unconstrained M4 fit and the fit indices of M4-fixed. This script fits the models of
## Table S12 from the same input and saves all estimates and fit indices. It also saves the
## LDSC matrix and its sampling covariance matrix, from which every model can be refitted.
##
## Model names: M4 in the scripts is M3 in Table S12, and M4-fixed is M3-fixed. M3 in the
## scripts (AD loading on both factors) is no longer in the paper.
##
## usermodel() returns nothing when the standardized solution does not converge, which is the
## case for the unconstrained M4; it only prints the unstandardized estimates. fit_model()
## repeats the unstandardized step of usermodel() (DWLS estimates, sandwich standard errors,
## chi-square, CFI, SRMR) and returns the numbers. The script stops if the two disagree for a
## model that has a standardized solution.
##
## M2-direct and M4-direct estimate the AD-PD covariance directly instead of through a factor
## with two indicators. M2-direct is equivalent to M2. M4-direct has the same number of
## parameters as M4 and is identified without fixed values.
##
## The last part refits the unconstrained M4 after very small changes of the input. The best
## fit of M4 lies at an infinite loading of AD on F_neuro, so the loading, its SE and the
## negative residual variance only show where the optimizer stopped. The fits take 1 to 3
## minutes each.

suppressPackageStartupMessages({library(GenomicSEM); library(lavaan)})
ROOT <- "C:/AD_Schizo"
source(file.path(ROOT, "config.R"))
RESULTS <- file.path(ROOT, "results", "genomic_sem")
TRAITS <- c(
  file.path(ROOT, "data", "processed", "AD_munged.sumstats.gz"),
  file.path(ROOT, "data", "processed", "SCZ_munged.sumstats.gz"),
  file.path(ROOT, "data", "external_munged", "MDD.sumstats.gz"),
  file.path(ROOT, "data", "external_munged", "Parkinson.sumstats.gz"),
  file.path(ROOT, "data", "external_munged", "ASD.sumstats.gz"))

save_tsv <- function(x, name) {
  write.table(x, file.path(RESULTS, name), sep = "\t", row.names = FALSE, quote = FALSE)
  cat("Saved:", name, "\n")
}

ldsc_out <- ldsc(
  traits = TRAITS,
  sample.prev = c(N_AD_CASE, N_SCZ_CASE, 59851, 33674, 18381) / c(N_AD, N_SCZ, 173005, 482730, 46350),
  population.prev = c(K_AD, K_SCZ, 0.15, 0.004, 0.015),
  ld = file.path(ROOT, "reference", "eur_w_ld_chr"),
  wld = file.path(ROOT, "reference", "eur_w_ld_chr"),
  trait.names = c("AD", "SCZ", "MDD", "PD", "ASD"),
  ldsc.log = file.path(RESULTS, "5trait_ldsc_record"),
  stand = TRUE
)

# ---- 1. LDSC matrix (liability scale) and its sampling covariance matrix ---------------------
S <- as.matrix(ldsc_out$S); rownames(S) <- colnames(S)
V <- as.matrix(ldsc_out$V)
lt <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)      # the rows of V are in this order
trait1 <- colnames(S)[lt[, 2]]; trait2 <- colnames(S)[lt[, 1]]
cov_se <- sqrt(diag(V))
save_tsv(data.frame(trait1, trait2, genetic_cov = S[lt], genetic_cov_se = cov_se,
  z = S[lt] / cov_se, p = 2 * pnorm(-abs(S[lt] / cov_se)),
  rg = as.matrix(ldsc_out$S_Stand)[lt], rg_se = sqrt(diag(as.matrix(ldsc_out$V_Stand))),
  ldsc_intercept = as.matrix(ldsc_out$I)[lt]), "gsem_ldsc_matrix.tsv")
pair <- paste(trait1, trait2, sep = "_")
save_tsv(cbind(pair, setNames(as.data.frame(V), pair)), "gsem_ldsc_sampling_covariance.tsv")

# Difference between the AD-SCZ genetic correlation and the other correlations of AD, with the
# sampling covariance of the two estimates (Sec 3.1, legend of Table S3)
rg <- as.matrix(ldsc_out$S_Stand)[lt]; Vrg <- as.matrix(ldsc_out$V_Stand)
diff_test <- function(pair2, pair1 = "AD_SCZ") {
  a <- which(pair == pair1); b <- which(pair == pair2)
  d <- rg[a] - rg[b]; se <- sqrt(Vrg[a, a] + Vrg[b, b] - 2 * Vrg[a, b])
  data.frame(pair1, pair2, rg1 = rg[a], rg2 = rg[b], difference = d, se, z = d / se, p = 2 * pnorm(-abs(d / se)))
}
diffs <- rbind(diff_test("AD_ASD"), diff_test("AD_MDD"), diff_test("AD_PD"))
save_tsv(diffs, "gsem_rg_difference_tests.tsv")
print(diffs, digits = 4, row.names = FALSE)

# ---- 2. The unstandardized step of usermodel() -----------------------------------------------
lower <- function(m) m[lower.tri(m, diag = TRUE)]
dwls <- function(model, W, ...) suppressWarnings(sem(model, sample.cov = S, estimator = "DWLS",
  WLS.V = W, se = "standard", sample.nobs = 2, std.lv = TRUE, optim.dx.tol = 0.01,
  optim.force.converged = TRUE, ...))
fit_model <- function(model) {
  k   <- ncol(S)
  ord <- GenomicSEM:::.rearrange(k = k, fit = dwls(model, solve(V), control = list(iter.max = 1)),
                                 names = colnames(S))
  Vr  <- V[ord, ord]                                        # V in the order used by lavaan
  fit <- dwls(model, solve(diag(diag(Vr))))
  D   <- lavInspect(fit, "delta")
  WD  <- lavInspect(fit, "WLS.V") %*% D
  B   <- solve(t(D) %*% WD, tol = NULL)
  se  <- sqrt(diag(B %*% t(WD) %*% Vr %*% WD %*% B))
  pt  <- parTable(fit); pt <- pt[pt$free > 0, ]
  est <- data.frame(lhs = pt$lhs, op = pt$op, rhs = pt$rhs, est = pt$est, se = se,
                    z = pt$est / se, p = 2 * pnorm(-abs(pt$est / se)))
  res    <- S - fitted(fit)$cov[colnames(S), colnames(S)]
  indep  <- S; diag(indep) <- 0                             # residuals of the independence model
  chisq  <- drop(t(lower(res)) %*% solve(V) %*% lower(res))
  chisq0 <- drop(t(lower(indep)) %*% solve(V) %*% lower(indep))
  df     <- unname(lavInspect(fit, "fit")["df"]); df0 <- k * (k - 1) / 2
  list(est = est, fit = data.frame(
    chisq = chisq, df = df, p = pchisq(chisq, df, lower.tail = FALSE),
    CFI = min(1, ((chisq0 - df0) - (chisq - df)) / (chisq0 - df0)),
    SRMR = unname(lavInspect(fit, "fit")["srmr"]), AIC = chisq + 2 * nrow(pt),
    free_parameters = nrow(pt), iterations = lavInspect(fit, "optim")$iterations))
}
genomic_sem <- function(model) suppressWarnings(
  usermodel(covstruc = ldsc_out, model = model, CFIcalc = TRUE, std.lv = TRUE))

# ---- 3. The models ---------------------------------------------------------------------------
M2 <- "F_psych =~ SCZ + MDD + ASD\nF_neuro =~ AD + PD\nF_psych ~~ F_neuro"
m2 <- fit_model(M2)$est
variance <- function(trait) m2$est[m2$lhs == trait & m2$op == "~~" & m2$rhs == trait]
M2d <- "F_psych =~ SCZ + MDD + ASD + AD + PD\nAD ~~ PD"
models <- rbind(
  c("M1", "M1", "F1 =~ AD + SCZ + MDD + PD + ASD"),
  c("M1, AD loading 0", "AD-loading test (within M1)", "F1 =~ 0*AD + SCZ + MDD + PD + ASD"),
  c("M2", "M2", M2),
  c("M4", "M3 (unconstrained)", paste0(M2, "\nAD ~~ SCZ")),
  c("M4-fixed", "M3-fixed", sprintf("%s\nAD ~~ SCZ\nAD ~~ %.6f*AD\nPD ~~ %.6f*PD", M2, variance("AD"), variance("PD"))),
  c("M2-direct", "additional check", M2d),
  c("M4-direct", "additional check", paste0(M2d, "\nAD ~~ SCZ")))

fits <- list(); estimates <- list()
for (i in seq_len(nrow(models))) {
  nm <- models[i, 1]; g <- genomic_sem(models[i, 3]); f <- fit_model(models[i, 3])
  if (!is.null(g)) {
    r <- g$results[seq_len(nrow(f$est)), ]
    d <- max(abs(f$fit$chisq - g$modelfit$chisq), abs(f$fit$CFI - g$modelfit$CFI),
             abs(f$fit$SRMR - g$modelfit$SRMR), abs(f$est$est - as.numeric(r$Unstand_Est)),
             abs(f$est$se - as.numeric(r$Unstand_SE)))
    cat(sprintf("%s: largest difference between usermodel() and fit_model() %.1e\n", nm, d))
    stopifnot(d < 1e-6)
  }
  resid_var <- f$est$est[f$est$op == "~~" & f$est$lhs == f$est$rhs]
  fits[[i]] <- data.frame(model = nm, table_s12 = models[i, 2], f$fit,
    standardized_solution = if (is.null(g)) "did not converge" else "converged",
    negative_residual_variance = if (any(resid_var < 0)) "yes" else "no",
    syntax = gsub("\n", "; ", models[i, 3]))
  estimates[[i]] <- data.frame(model = nm, table_s12 = models[i, 2], f$est)
}
fits <- do.call(rbind, fits); estimates <- do.call(rbind, estimates)
save_tsv(fits, "gsem_fit_indices.tsv")
save_tsv(estimates, "gsem_parameter_estimates.tsv")

options(width = 200)
print(fits[, 1:12], digits = 5, row.names = FALSE)
cat("\nResidual AD-SCZ covariance\n")
print(estimates[estimates$lhs == "SCZ" & estimates$rhs == "AD" & estimates$op == "~~", ], digits = 5, row.names = FALSE)
lrt <- function(a, b) {
  x <- fits[fits$model == a, ]; y <- fits[fits$model == b, ]
  d <- x$chisq - y$chisq; n <- x$df - y$df
  cat(sprintf("%s vs. %s: chi-square difference %.4f, df %d, P %.3g\n", b, a, d, n, pchisq(d, n, lower.tail = FALSE)))
}
cat("\nLikelihood-ratio tests\n")
lrt("M1", "M2"); lrt("M1, AD loading 0", "M1"); lrt("M2-direct", "M4-direct")

# ---- 4. Stopping points of the unconstrained M4 ------------------------------------------------
# Every element of S is multiplied by 1 + relative_change * (standard normal random number).
set.seed(20261224)
S_ldsc <- S
M4 <- models[models[, 1] == "M4", 3]
stops <- list()
for (relative_change in c(0, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6)) {
  E <- matrix(rnorm(length(S_ldsc)), nrow(S_ldsc))
  S <- S_ldsc * (1 + relative_change * (E + t(E)) / 2)
  f <- fit_model(M4)
  g <- function(lhs, op, rhs) f$est[f$est$lhs == lhs & f$est$op == op & f$est$rhs == rhs, ]
  ad <- g("F_neuro", "=~", "AD"); pd <- g("F_neuro", "=~", "PD"); r <- g("SCZ", "~~", "AD")
  stops[[length(stops) + 1]] <- data.frame(relative_change, iterations = f$fit$iterations,
    ad_loading = ad$est, ad_loading_se = ad$se, pd_loading = pd$est, pd_loading_se = pd$se,
    ad_residual_variance = g("AD", "~~", "AD")$est, pd_residual_variance = g("PD", "~~", "PD")$est,
    residual_cov_ad_scz = r$est, residual_cov_se = r$se, residual_cov_z = r$z, residual_cov_p = r$p,
    chisq = f$fit$chisq)
}
S <- S_ldsc
stops <- do.call(rbind, stops)
save_tsv(stops, "gsem_unconstrained_stopping_points.tsv")
print(stops, digits = 5, row.names = FALSE)
