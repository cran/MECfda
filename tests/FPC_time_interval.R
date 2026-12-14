library(MECfda)

set.seed(1214)
n <- 40L
unit_points <- seq(0, 1, length.out = 31L)
scores <- matrix(rnorm(n * 3L), nrow = n)
basis <- cbind(sin(2 * pi * unit_points), cos(2 * pi * unit_points),
               sin(4 * pi * unit_points))
curves <- scores %*% t(basis) +
  matrix(rnorm(n * length(unit_points), sd = 0.05), nrow = n)
response <- data.frame(Y = scores[, 1] + rnorm(n, sd = 0.2))
scalar_covariates <- data.frame(Z1 = rnorm(n), Z2 = rnorm(n))

check_interval <- function(num_basis, time_points, t_0, period) {
  stopifnot(identical(num_basis@t_points, time_points),
            identical(num_basis@t_0, t_0),
            identical(num_basis@period, period))
}

intervals <- list(c(2, 3), c(2, 4), c(0, 0.5), c(0, 1))
for (interval in intervals) {
  t_0 <- interval[1]
  period <- diff(interval)
  time_points <- t_0 + period * unit_points
  fv <- functional_variable(curves, t_0 = t_0, period = period,
                            t_points = time_points)
  expansion <- FPC_basis_expansion(fv, 3L)
  num_basis <- attr(expansion, "numeric_basis")
  check_interval(num_basis, time_points, t_0, period)

  # Reusing the training basis must recover the original expansion scores.
  projected <- numeric_basis_expansion(fv, num_basis)
  stopifnot(identical(dim(projected), c(n, 3L)),
            isTRUE(all.equal(as.vector(projected), as.vector(expansion),
                             tolerance = 1e-8)))

  # An instrument on the same domain must project onto that basis as well.
  instrument <- functional_variable(1.2 * curves, t_0 = t_0, period = period,
                                    t_points = time_points)
  projected_instrument <- numeric_basis_expansion(instrument, num_basis)
  stopifnot(isTRUE(all.equal(as.vector(projected_instrument),
                             1.2 * as.vector(expansion), tolerance = 1e-8)))

  evaluation_points <- seq(interval[1], interval[2], length.out = 61L)
  for (fit_function in list(fcRegression, fcQR)) {
    fit <- fit_function(Y = response, FC = fv, Z = scalar_covariates,
                        basis.type = "FPC", basis.order = 3L)
    series <- fit$FC.BasisCoefficient[[1]]
    check_interval(series@numeric_basis, time_points, t_0, period)
    curve <- basis2fun(series, evaluation_points)
    stopifnot(length(curve) == length(evaluation_points),
              all(is.finite(curve)),
              inherits(try(basis2fun(series, t_0 - period / 10), silent = TRUE),
                       "try-error"),
              inherits(try(basis2fun(series, t_0 + 1.1 * period), silent = TRUE),
                       "try-error"))

    fitted_values <- as.vector(fitted(fit$regression_result))
    stopifnot(isTRUE(all.equal(
      as.vector(predict(fit, newData.FC = fv, newData.Z = scalar_covariates)),
      fitted_values, tolerance = 1e-8)))
    # Matrix predictions inherit the training grid and its non-default domain.
    rows <- 1:5
    stopifnot(isTRUE(all.equal(
      as.vector(predict(fit, newData.FC = curves[rows, , drop = FALSE],
                        newData.Z = scalar_covariates[rows, , drop = FALSE])),
      fitted_values[rows], tolerance = 1e-8)))
  }
}

# Exercise the complete SIMEX path, including its adjusted instrument projection.
instrument_curves <- curves + 5 +
  matrix(rnorm(length(curves), sd = 0.1), nrow = n)
for (interval in list(c(2, 3), c(2, 4))) {
  time_points <- seq(interval[1], interval[2], length.out = length(unit_points))
  set.seed(1215)
  simex_result <- ME.fcQR_IV.SIMEX(
    data.Y = response, data.W = curves + 5, data.Z = scalar_covariates,
    data.M = instrument_curves, t_interval = interval, t_points = time_points,
    basis.type = "FPC", basis.order = 3L
  )
  stopifnot(inherits(simex_result$coef.X, "numericBasis_series"),
            all(is.finite(simex_result$coef.X@coef)))
  check_interval(simex_result$coef.X@numeric_basis, time_points,
                 interval[1], diff(interval))
  evaluation_points <- seq(interval[1], interval[2], length.out = 61L)
  stopifnot(all(is.finite(basis2fun(simex_result$coef.X, evaluation_points))))
}
