# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 07 (Causal inference): MR-PRESSO in matrix form; read by 08c and 08d
# Manuscript: Sec 2.5, 3.6; Table S7
# Run on: Local (Windows; R 4.5.3)
# Main outputs: none (defines mr_presso_matrix() and the function mr_presso_run() used by 08c and 08d)
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# mr_presso_matrix(): the calculation of MRPRESSO::mr_presso() (version 1.0, commit 3e3c92d) for one exposure, in
# matrix form. Same model, same tests and the same order of the random draws, so the same seed gives the same output.
# The package fits every leave-one-out regression again in every simulated distribution with lm() and eigen(), which
# takes hours for 50,000 distributions; here the closed form of the weighted regression through the origin is used.
# With 1,000 distributions, 08c and 08d write identical files with either function. The attribute "margins" reports how
# close any simulated value came to the observed one: as long as the margins are far above rounding error (1e-12), the
# counts cannot differ from those of the package.
#
# To use the package function instead, set the environment variable MRPRESSO_ENGINE=package.
mr_presso_run <- function(...)
  if (Sys.getenv("MRPRESSO_ENGINE", "matrix") == "package") MRPRESSO::mr_presso(...) else mr_presso_matrix(...)

mr_presso_matrix <- function(BetaOutcome, BetaExposure, SdOutcome, SdExposure, data, OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
                             SignifThreshold = 0.05, NbDistribution = 1000, block = 2000L) {
  stopifnot(length(BetaExposure) == 1L, OUTLIERtest, DISTORTIONtest, all(!is.na(data)))
  data <- data[, c(BetaOutcome, BetaExposure, SdOutcome, SdExposure)]
  data[, c(BetaOutcome, BetaExposure)] <- data[, c(BetaOutcome, BetaExposure)] * sign(data[, BetaExposure[1]])
  data$Weights <- 1 / data[, SdOutcome]^2
  n <- nrow(data); if (n >= NbDistribution) stop("Not enough elements to compute empirical P-values, increase NbDistribution")
  y <- data[, BetaOutcome]; x <- data[, BetaExposure]; sy <- data[, SdOutcome]; sx <- data[, SdExposure]; w <- data$Weights
  form <- as.formula(paste0(BetaOutcome, " ~ -1 + ", BetaExposure))
  # observed residual sum of squares: the package's own arithmetic
  "%^%" <- function(x, n) with(eigen(x), vectors %*% (values^n * t(vectors)))
  dataW <- data[, c(BetaOutcome, BetaExposure)] * sqrt(data[, "Weights"])
  X <- as.matrix(dataW[, BetaExposure]); Y <- as.matrix(dataW[, BetaOutcome])
  loo <- sapply(1:n, function(i) (t(X[-i, ]) %*% X[-i, ])%^%(-1) %*% t(X[-i, ]) %*% Y[-i, ])
  RSSobs <- sum((Y - loo * X)^2, na.rm = TRUE)
  # predictions of the leave-one-out regressions
  pred <- sapply(1:n, function(i) predict(lm(form, weights = Weights, data = data[-i, ]), newdata = data[i, ]))
  Dif <- y - x * loo
  over <- numeric(n); global <- 0; margin_global <- Inf; margin_outlier <- Inf; done <- 0
  while (done < NbDistribution) {
    b <- min(block, NbDistribution - done)
    z <- matrix(rnorm(2 * n * b), nrow = 2 * n)                    # per simulation: n exposure draws, then n outcome draws
    xr <- x + sx * z[1:n, , drop = FALSE]; yr <- pred + sy * z[(n + 1):(2 * n), , drop = FALSE]
    sxy <- w * xr * yr; sxx <- w * xr^2
    lr <- (rep(colSums(sxy), each = n) - sxy) / (rep(colSums(sxx), each = n) - sxx)
    rss <- colSums(w * (yr - lr * xr)^2)
    global <- global + sum(rss > RSSobs); margin_global <- min(margin_global, abs(rss / RSSobs - 1))
    e2 <- (yr - xr * loo)^2
    over <- over + rowSums(e2 > Dif^2); margin_outlier <- min(margin_outlier, abs(e2 / Dif^2 - 1))
    done <- done + b
  }
  GlobalTest <- list(RSSobs = RSSobs, Pvalue = global / NbDistribution)
  mod_all <- lm(form, weights = Weights, data = data)
  MR <- cbind.data.frame(BetaExposure, "Raw", summary(mod_all)$coefficients)
  cn <- c("Exposure", "MR Analysis", "Causal Estimate", "Sd", "T-stat", "P-value"); colnames(MR) <- cn
  corrected <- NULL; margin_distortion <- NA
  if (GlobalTest$Pvalue < SignifThreshold) {
    raw <- over / NbDistribution
    OutlierTest <- data.frame(RSSobs = Dif^2, Pvalue = raw); row.names(OutlierTest) <- row.names(data)
    OutlierTest$Pvalue <- apply(cbind(OutlierTest$Pvalue * n, 1), 1, min)
    refOutlier <- which(OutlierTest$Pvalue <= SignifThreshold); k <- length(refOutlier)
    if (k > 0 && k < n) {
      non <- setdiff(1:n, refOutlier); m <- length(non); ball <- mod_all$coefficients[BetaExposure]
      a <- w * x * y; d <- w * x^2; a0 <- sum(a[refOutlier]); d0 <- sum(d[refOutlier])
      bias <- vapply(seq_len(NbDistribution), function(j) {
        i <- vapply(seq_len(m), function(q) sample.int(m)[1L], 1L)  # the package draws n - k variants and uses the first n - 2k
        i <- non[i[seq_len(m - k)]]; (a0 + sum(a[i])) / (d0 + sum(d[i])) }, 0)
      mod_no <- lm(form, weights = Weights, data = data[-refOutlier, ])
      BiasObs <- (ball - mod_no$coefficients[BetaExposure]) / abs(mod_no$coefficients[BetaExposure])
      BiasExp <- (ball - bias) / abs(bias); margin_distortion <- min(abs(abs(BiasExp) / abs(BiasObs) - 1))
      BiasTest <- list(`Outliers Indices` = refOutlier, `Distortion Coefficient` = 100 * BiasObs, Pvalue = sum(abs(BiasExp) > abs(BiasObs)) / NbDistribution)
      corrected <- cbind.data.frame(BetaExposure, "Outlier-corrected", summary(mod_no)$coefficients, row.names = NULL)
    } else BiasTest <- list(`Outliers Indices` = if (k > 0) "All SNPs considered as outliers" else "No significant outliers", `Distortion Coefficient` = NA, Pvalue = NA)
    OutlierTest$Pvalue <- replace(OutlierTest$Pvalue, OutlierTest$Pvalue == 0, paste0("<", n / NbDistribution))
    BiasTest$Pvalue <- ifelse(BiasTest$Pvalue == 0, paste0("<", 1 / NbDistribution), BiasTest$Pvalue)
  }
  GlobalTest$Pvalue <- ifelse(GlobalTest$Pvalue == 0, paste0("<", 1 / NbDistribution), GlobalTest$Pvalue)
  res <- if (exists("OutlierTest", inherits = FALSE)) list(`Global Test` = GlobalTest, `Outlier Test` = OutlierTest, `Distortion Test` = BiasTest) else list(`Global Test` = GlobalTest)
  if (is.null(corrected)) corrected <- cbind.data.frame(BetaExposure, "Outlier-corrected", t(rep(NA, 4)), row.names = NULL)
  colnames(corrected) <- cn; MR <- rbind.data.frame(MR, corrected); row.names(MR) <- NULL
  out <- list(`Main MR results` = MR, `MR-PRESSO results` = res)
  attr(out, "margins") <- c(global = margin_global, outlier = margin_outlier, distortion = margin_distortion)
  out
}
