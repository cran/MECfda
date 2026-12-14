library(MECfda)

set.seed(1213)
n <- 60L
time_points <- seq(0, 1, length.out = 41L)
scores_first <- sweep(matrix(rnorm(n * 3L), nrow = n), 2, c(2, 1, 0.5), "*")
scores_second <- sweep(matrix(rnorm(n * 3L), nrow = n), 2, c(2, 1, 0.5), "*")
basis_first <- cbind(sin(2 * pi * time_points), cos(2 * pi * time_points),
                     sin(4 * pi * time_points))
basis_second <- cbind(cos(pi * time_points), sin(3 * pi * time_points),
                      cos(4 * pi * time_points))
curves_first <- scores_first %*% t(basis_first) +
  matrix(rnorm(n * length(time_points), sd = 0.03), nrow = n)
curves_second <- scores_second %*% t(basis_second) +
  matrix(rnorm(n * length(time_points), sd = 0.03), nrow = n)
functional_covariates <- list(
  first = functional_variable(curves_first, t_points = time_points),
  second = functional_variable(curves_second, t_points = time_points)
)
scalar_covariates <- data.frame(Z1 = rnorm(n))
response <- data.frame(Y = 1 + scores_first[, 1] - 0.7 * scores_second[, 2] +
                         0.4 * scalar_covariates$Z1 + rnorm(n, sd = 0.2))

check_fpc_fit <- function(fit_function, covariates, orders) {
  fit <- fit_function(Y = response, FC = covariates, Z = scalar_covariates,
                      basis.type = "FPC", basis.order = orders)
  stopifnot(identical(names(fit$FC.BasisCoefficient), names(covariates)))

  # Each coefficient curve must reproduce its own contribution to the model.
  design <- model.matrix(terms(fit$regression_result),
                         data = fit$regression_result$model)
  coefficients <- coef(fit$regression_result)
  for (i in seq_along(covariates)) {
    series <- fit$FC.BasisCoefficient[[i]]
    stopifnot(inherits(series, "numericBasis_series"),
              length(series@coef) == orders[i],
              ncol(series@numeric_basis@basis_function) == orders[i])
    curve <- basis2fun(series, time_points)
    stopifnot(length(curve) == length(time_points), all(is.finite(curve)))
    stopifnot(isTRUE(all.equal(fc.beta(fit, FC = i), curve, tolerance = 1e-12)),
              isTRUE(all.equal(fc.beta(fit, i, time_points), curve,
                               tolerance = 1e-12)))

    columns <- paste0(names(covariates)[i], ".FPC", seq_len(orders[i]))
    fitted_contribution <- as.vector(design[, columns, drop = FALSE] %*%
                                       coefficients[columns])
    curve_contribution <- as.vector(covariates[[i]]@X %*% curve) *
      covariates[[i]]@period / length(time_points)
    stopifnot(isTRUE(all.equal(curve_contribution, fitted_contribution,
                              tolerance = 1e-8)))
  }

  # Supplying the training curves must agree with the original fitted values.
  fitted_values <- as.vector(fitted(fit$regression_result))
  stopifnot(isTRUE(all.equal(as.vector(predict(fit)), fitted_values,
                            tolerance = 1e-8)),
            isTRUE(all.equal(as.vector(predict(fit, newData.FC = covariates,
                                              newData.Z = scalar_covariates)),
                             fitted_values, tolerance = 1e-8)))
}

for (fit_function in list(fcRegression, fcQR)) {
  # Keep the single-covariate behavior, and cover equal and unequal FPC counts.
  check_fpc_fit(fit_function, functional_covariates[1], 2L)
  for (orders in list(c(2L, 2L), c(2L, 3L), c(3L, 2L))) {
    check_fpc_fit(fit_function, functional_covariates, orders)
  }
}
