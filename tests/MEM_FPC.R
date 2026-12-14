library(MECfda)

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
gaussian_data <- array(NA_real_, dim = c(n, n_points, n_repeats))
poisson_data <- array(NA_real_, dim = c(n, n_points, n_repeats))
for (j in seq_len(n_repeats)) {
  gaussian_data[, , j] <- 5 + latent +
    matrix(rnorm(n * n_points, sd = 0.3), nrow = n)
  poisson_data[, , j] <- matrix(rpois(n * n_points, lambda = exp(2 + latent)),
                                nrow = n)
}
response <- data.frame(Y = scores[, 1] - scores[, 2] + rnorm(n, sd = 0.2))
scalar_covariates <- data.frame(Z1 = rnorm(n), Z2 = rnorm(n))
arguments <- list(data.Y = response, data.W = gaussian_data,
                  data.Z = scalar_covariates, t_interval = c(2, 4),
                  t_points = time_points, basis.type = "FPC", basis.order = 3L)

check_mem_fit <- function(fit, expected_order = 3L) {
  stopifnot(inherits(fit, "fcRegression"),
            identical(fit$function.basis.type, "FPC"),
            identical(fit$basis.order, expected_order))
  series <- fit$FC.BasisCoefficient[[1]]
  fv <- fit$data$fc_list[[1]]
  stopifnot(inherits(series, "numericBasis_series"),
            identical(dim(fv@X), c(n, n_points)), all(is.finite(fv@X)),
            length(series@coef) == expected_order, all(is.finite(series@coef)),
            identical(series@numeric_basis@t_points, time_points),
            identical(series@numeric_basis@t_0, 2),
            identical(series@numeric_basis@period, 2))
  curve <- basis2fun(series, time_points)
  stopifnot(length(curve) == n_points, all(is.finite(curve)))
  fitted_values <- as.vector(fitted(fit$regression_result))
  stopifnot(isTRUE(all.equal(
    as.vector(predict(fit, newData.FC = fv, newData.Z = scalar_covariates)),
    fitted_values, tolerance = 1e-8)))
}

# Omitted method and family.W must select UP_MEM and Gaussian measurements.
default_fit <- do.call(ME.fcRegression_MEM, arguments)
explicit_fit <- do.call(ME.fcRegression_MEM,
                        c(arguments, list(method = "UP_MEM", family.W = "gaussian")))
check_mem_fit(default_fit)
check_mem_fit(explicit_fit)
stopifnot(isTRUE(all.equal(default_fit$data$fc_list[[1]],
                           explicit_fit$data$fc_list[[1]], tolerance = 1e-8)),
          isTRUE(all.equal(coef(default_fit$regression_result),
                           coef(explicit_fit$regression_result), tolerance = 1e-8)))

# Exercise both Gaussian window branches with the library's default controls.
# Keep numerical warnings visible while checking FPC integration behavior.
for (d in c(3L, 4L)) {
  mp_fit <- do.call(ME.fcRegression_MEM,
                    c(arguments, list(method = "MP_MEM", family.W = "gaussian", d = d)))
  check_mem_fit(mp_fit)
}

average_fit <- do.call(ME.fcRegression_MEM,
                       c(arguments, list(method = "average", family.W = "gaussian")))
check_mem_fit(average_fit)
# The average path must regress on the specified log-scale replicate average.
expected_curves <- apply(log(gaussian_data + 1), c(1, 2), mean)
stopifnot(isTRUE(all.equal(average_fit$data$fc_list[[1]]@X, expected_curves)))
direct_fit <- fcRegression(
  Y = response,
  FC = functional_variable(expected_curves, t_0 = 2, period = 2,
                            t_points = time_points),
  Z = scalar_covariates, basis.type = "FPC", basis.order = 3L
)
stopifnot(isTRUE(all.equal(coef(average_fit$regression_result),
                           coef(direct_fit$regression_result), tolerance = 1e-8)))

poisson_arguments <- arguments
poisson_arguments$data.W <- poisson_data
poisson_fit <- do.call(ME.fcRegression_MEM,
                       c(poisson_arguments, list(method = "UP_MEM", family.W = "poisson")))
check_mem_fit(poisson_fit)

# NULL basis.order must use the wrapper's automatic basis count.
automatic_arguments <- arguments
automatic_arguments$basis.order <- NULL
automatic_fit <- do.call(ME.fcRegression_MEM,
                         c(automatic_arguments, list(method = "average")))
check_mem_fit(automatic_fit, as.integer(ceiling(n^(1/4)) + 2))

expect_choice_error <- function(expr) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(error, "error"),
            identical(conditionCall(error)[[1]], quote(match.arg)))
}
for (value in list("unknown", c("MP_MEM", "average"))) {
  expect_choice_error(do.call(ME.fcRegression_MEM,
                              c(arguments, list(method = value))))
}
for (value in list("unknown", c("poisson", "gaussian"))) {
  expect_choice_error(do.call(ME.fcRegression_MEM,
                              c(arguments, list(method = "average", family.W = value))))
}
