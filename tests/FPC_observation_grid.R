library(MECfda)

set.seed(1216)
n <- 40L
n_points <- 31L
midpoints <- (seq_len(n_points) - 0.5) / n_points
endpoints <- seq(0, 1, length.out = n_points)
scores <- matrix(rnorm(n * 3L), nrow = n)
noise <- matrix(rnorm(n * n_points, sd = 0.05), nrow = n)
make_curves <- function(points) {
  basis <- cbind(sin(2 * pi * points), cos(2 * pi * points),
                 sin(4 * pi * points))
  scores %*% t(basis) + noise
}
curves <- make_curves(midpoints)
default_fv <- functional_variable(curves)
explicit_fv <- functional_variable(curves, t_points = midpoints)
endpoint_fv <- functional_variable(make_curves(endpoints), t_points = endpoints)
shifted_fv <- functional_variable(curves, t_0 = 2, period = 2)
stopifnot(identical(default_fv@t_points, midpoints),
          identical(default_fv, explicit_fv))
response <- data.frame(Y = scores[, 1] + rnorm(n, sd = 0.2))
scalar_covariates <- data.frame(Z1 = rnorm(n), Z2 = rnorm(n))

# Interior observations must keep their actual locations and declared domain.
for (fv in list(default_fv, explicit_fv, endpoint_fv, shifted_fv)) {
  expansion <- FPC_basis_expansion(fv, 3L)
  num_basis <- attr(expansion, "numeric_basis")
  stopifnot(identical(num_basis@t_points, fv@t_points),
            identical(num_basis@t_0, fv@t_0),
            identical(num_basis@period, fv@period),
            identical(dim(expansion), c(n, 3L)), all(is.finite(expansion)))
  projected <- numeric_basis_expansion(fv, num_basis)
  stopifnot(isTRUE(all.equal(as.vector(projected), as.vector(expansion),
                             tolerance = 1e-8)))
}

for (fit_function in list(fcRegression, fcQR)) {
  input_cases <- list(matrix = curves, data_frame = as.data.frame(curves),
                      default = default_fv, explicit = explicit_fv,
                      endpoints = endpoint_fv, shifted = shifted_fv)
  reference_coefficients <- NULL
  for (case in names(input_cases)) {
    fv <- switch(case, endpoints = endpoint_fv, shifted = shifted_fv, default_fv)
    fit <- fit_function(Y = response, FC = input_cases[[case]],
                        Z = scalar_covariates, basis.type = "FPC", basis.order = 3L)
    series <- fit$FC.BasisCoefficient[[1]]
    stopifnot(identical(fit$data$fc_list[[1]]@t_points, fv@t_points),
              identical(series@numeric_basis@t_points, fv@t_points),
              identical(series@numeric_basis@t_0, fv@t_0),
              identical(series@numeric_basis@period, fv@period))

    # Matrix, data-frame and equivalent object inputs describe the same data.
    if (case == "matrix") reference_coefficients <- coef(fit$regression_result)
    if (case %in% c("data_frame", "default", "explicit")) {
      stopifnot(isTRUE(all.equal(coef(fit$regression_result), reference_coefficients,
                                tolerance = 1e-8)))
    }

    fitted_values <- as.vector(fitted(fit$regression_result))
    stopifnot(isTRUE(all.equal(
      as.vector(predict(fit, newData.FC = fv, newData.Z = scalar_covariates)),
      fitted_values, tolerance = 1e-8)))
    rows <- 1:5
    stopifnot(isTRUE(all.equal(
      as.vector(predict(fit, newData.FC = fv@X[rows, , drop = FALSE],
                        newData.Z = scalar_covariates[rows, , drop = FALSE])),
      fitted_values[rows], tolerance = 1e-8)))

    # Curve evaluation includes the domain endpoints even for midpoint data.
    evaluation_points <- seq(fv@t_0, fv@t_0 + fv@period, length.out = 61L)
    curve <- basis2fun(series, evaluation_points)
    stopifnot(length(curve) == length(evaluation_points), all(is.finite(curve)))

    # Prediction still requires the training grid, not just the same column count.
    different_grid <- functional_variable(fv@X, t_0 = fv@t_0, period = fv@period,
                                           t_points = fv@t_points + fv@period / 1000)
    stopifnot(inherits(try(predict(fit, newData.FC = different_grid,
                                   newData.Z = scalar_covariates), silent = TRUE),
                       "try-error"))
  }
}

# Removing the endpoint requirement must retain rejection of out-of-domain data.
for (point in c(-0.01, 1.01)) {
  invalid_points <- midpoints
  if (point < 0) invalid_points[1] <- point else invalid_points[n_points] <- point
  invalid_fv <- functional_variable(curves, t_points = invalid_points)
  stopifnot(inherits(try(FPC_basis_expansion(invalid_fv, 3L), silent = TRUE),
                     "try-error"))
}
