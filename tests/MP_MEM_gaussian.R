library(MECfda)

# Reproduce the balanced Gaussian fixture that exposed the covariance ridge.
set.seed(1217)
n <- 40L
n_points <- 21L
n_repeats <- 4L
time_points <- seq(2, 4, length.out = n_points)
unit_points <- (time_points - 2) / 2
scores <- matrix(rnorm(n * 3L), nrow = n)
basis <- cbind(sin(2 * pi * unit_points), cos(2 * pi * unit_points),
               sin(4 * pi * unit_points))
latent <- scores %*% t(basis) / 3 +
  matrix(rnorm(n * n_points, sd = 0.2), nrow = n)
measurements <- array(NA_real_, dim = c(n, n_points, n_repeats))
for (j in seq_len(n_repeats)) {
  measurements[, , j] <- 5 + latent +
    matrix(rnorm(n * n_points, sd = 0.3), nrow = n)
  # Preserve the random-number sequence used in tests/MEM_FPC.R.
  invisible(rpois(n * n_points, lambda = exp(2 + latent)))
}
long_data <- data.frame(
  M = as.vector(measurements),
  seqn = rep(seq_len(n), n_points * n_repeats),
  time = rep(rep(seq_len(n_points), each = n), n_repeats)
)
check_fit <- function(expr, allow_gradient = FALSE) {
  withCallingHandlers(expr, warning = function(w) {
    # Default-control gradient warnings remain visible; Hessian and other
    # warnings fail the test. Calibration accuracy is checked independently.
    if (!allow_gradient || !grepl("max|grad|", conditionMessage(w), fixed = TRUE)) {
      stop(conditionMessage(w), call. = FALSE)
    }
  })
}

calibrated_by_d <- list()
max_reference_error <- numeric()
for (d in c(3L, 4L)) {
  calibrated <- check_fit(MEM_X_hat(
    data.W = measurements, method = "MP_MEM", family.W = "gaussian", d = d
  ), allow_gradient = TRUE)
  stopifnot(identical(dim(calibrated), c(n, n_points)), all(is.finite(calibrated)))
  reference <- matrix(NA_real_, nrow = n, ncol = n_points)
  for (s in seq_len(n_points)) {
    # Clamp a centered window to the observed interval, including both edges.
    start <- max(1L, min(s - floor((d - 1L) / 2L), n_points - d + 1L))
    window <- seq.int(start, length.out = d)
    data <- long_data[long_data$time %in% window, ]
    data$time.cat <- factor(as.character(data$time))

    # A correlated intercept and d-1 contrasts form a full-rank alternative
    # parameterization of the same unstructured subject covariance.
    fit <- check_fit(suppressMessages(lme4::lmer(
      M ~ (time.cat | seqn), data = data,
      control = lme4::lmerControl(optimizer = "bobyqa",
                                  optCtrl = list(maxfun = 200000, rhoend = 1e-9))
    )))
    time_levels <- levels(data$time.cat)
    design <- model.matrix(~ time.cat,
                            data.frame(time.cat = factor(time_levels, levels = time_levels)))
    covariance <- design %*% as.matrix(lme4::VarCorr(fit)[[1]]) %*% t(design)
    subject_means <- apply(measurements[, as.integer(time_levels), , drop = FALSE],
                            c(1, 2), mean)
    intercept <- unname(lme4::fixef(fit)[1])
    # E[X_i | replicate means] under the fitted Gaussian covariance model.
    conditional_means <- intercept + t(covariance %*% solve(
      covariance + diag(sigma(fit)^2 / n_repeats, d),
      t(subject_means - intercept)
    ))
    reference[, s] <- conditional_means[, match(as.character(s), time_levels)]
  }
  # Different covariance parameterizations and optimizers need numerical tolerance.
  error <- max(abs(calibrated - reference))
  stopifnot(error < 5e-4)
  calibrated_by_d[[as.character(d)]] <- calibrated
  max_reference_error[as.character(d)] <- error
}
