library(MECfda)

expect_choice_error <- function(expr) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  # Check that invalid options fail at validation, before model fitting.
  stopifnot(inherits(error, "error"),
            identical(conditionCall(error)[[1]], quote(match.arg)))
}

set.seed(1218)
n <- 40L
time_points <- seq(0, 1, length.out = 31L)
scores <- matrix(rnorm(n * 3L), nrow = n)
basis <- cbind(sin(2 * pi * time_points), cos(2 * pi * time_points),
               sin(4 * pi * time_points))
curves <- scores %*% t(basis) +
  matrix(rnorm(n * length(time_points), sd = 0.05), nrow = n)
fv <- functional_variable(curves, t_points = time_points)
response <- data.frame(Y = scores[, 1] + rnorm(n, sd = 0.2))
scalar_covariates <- data.frame(Z1 = rnorm(n), Z2 = rnorm(n))
basis_orders <- c(Fourier = 2L, Bspline = 5L, FPC = 3L)
series_classes <- c(Fourier = "Fourier_series", Bspline = "bspline_series",
                     FPC = "numericBasis_series")

for (fit_function in list(fcRegression, fcQR)) {
  arguments <- list(Y = response, FC = fv, Z = scalar_covariates, basis.order = 2L)
  default_fit <- do.call(fit_function, arguments)
  stopifnot(identical(default_fit$function.basis.type, "Fourier"))
  for (basis_type in names(basis_orders)) {
    selected <- arguments
    selected$basis.type <- basis_type
    selected$basis.order <- unname(basis_orders[basis_type])
    fit <- do.call(fit_function, selected)
    series <- fit$FC.BasisCoefficient[[1]]
    stopifnot(identical(fit$function.basis.type, basis_type),
              inherits(series, series_classes[[basis_type]]),
              all(is.finite(basis2fun(series, time_points))))
    if (basis_type == "Fourier") {
      stopifnot(isTRUE(all.equal(coef(default_fit$regression_result),
                                 coef(fit$regression_result), tolerance = 1e-8)))
    }
  }
  partial_fit <- do.call(fit_function, c(arguments, list(basis.type = "Fo")))
  stopifnot(isTRUE(all.equal(coef(default_fit$regression_result),
                             coef(partial_fit$regression_result), tolerance = 1e-8)))
  for (value in list("unknown", "F", c("Fourier", "FPC"))) {
    expect_choice_error(do.call(fit_function, c(arguments, list(basis.type = value))))
  }
}

instrument <- curves + 5 +
  matrix(rnorm(length(curves), sd = 0.1), nrow = n)
simex_arguments <- list(data.Y = response, data.W = curves + 5,
                        data.Z = scalar_covariates, data.M = instrument,
                        t_points = time_points, basis.order = 2L)
set.seed(1219)
default_simex <- do.call(ME.fcQR_IV.SIMEX, simex_arguments)
stopifnot(identical(default_simex$function.basis.type, "Fourier"))
for (basis_type in names(basis_orders)) {
  arguments <- simex_arguments
  arguments$basis.type <- basis_type
  arguments$basis.order <- unname(basis_orders[basis_type])
  set.seed(1219)
  fit <- do.call(ME.fcQR_IV.SIMEX, arguments)
  stopifnot(identical(fit$function.basis.type, basis_type),
            inherits(fit$coef.X, series_classes[[basis_type]]),
            all(is.finite(fit$coef.all)),
            all(is.finite(basis2fun(fit$coef.X, time_points))))
  if (basis_type == "Fourier") {
    stopifnot(isTRUE(all.equal(default_simex$coef.all, fit$coef.all,
                               tolerance = 1e-8)))
  }
}
for (value in list("unknown", "F", c("Fourier", "FPC"))) {
  expect_choice_error(do.call(ME.fcQR_IV.SIMEX,
                              c(simex_arguments, list(basis.type = value))))
}

# Generator defaults and exact options must choose the intended output format.
me_arguments <- list(N = 10L, J_W = 3L, n_t = 11L, seed = 1220L)
default_me <- do.call(MECfda_simDataGen_ME, me_arguments)
explicit_me <- do.call(MECfda_simDataGen_ME, c(me_arguments, list(forwhich = "MEM")))
stopifnot(identical(default_me, explicit_me))
for (option in c("MEM", "IV", "CLS", "IV.SIMEX")) {
  generated <- do.call(MECfda_simDataGen_ME, c(me_arguments, list(forwhich = option)))
  expected_dim <- if (option %in% c("MEM", "CLS")) c(10L, 11L, 3L) else c(10L, 11L)
  stopifnot(identical(dim(generated$W), expected_dim),
            nrow(generated$Y) == 10L, all(is.finite(generated$W)))
  if (option %in% c("IV", "IV.SIMEX")) {
    stopifnot(identical(dim(generated$M), c(10L, 11L)), all(is.finite(generated$M)))
  }
  stopifnot(identical("Z" %in% names(generated), option != "IV"))
}
for (value in list("unknown", "I", c("IV", "MEM"))) {
  expect_choice_error(do.call(MECfda_simDataGen_ME,
                              c(me_arguments, list(forwhich = value))))
}

reg_arguments <- list(N = 10L, n_t = 11L, seed = 1221L)
default_reg <- do.call(MECfda_simDataGen_fcReg, reg_arguments)
gaussian_reg <- do.call(MECfda_simDataGen_fcReg,
                        c(reg_arguments, list(distribution = "Gaussian")))
bernoulli_reg <- do.call(MECfda_simDataGen_fcReg,
                         c(reg_arguments, list(distribution = "Bernoulli")))
stopifnot(identical(default_reg, gaussian_reg),
          length(gaussian_reg$Y) == 10L, all(is.finite(gaussian_reg$Y)),
          is.logical(bernoulli_reg$Y), length(bernoulli_reg$Y) == 10L,
          all(bernoulli_reg$Y %in% c(FALSE, TRUE)),
          length(bernoulli_reg$FC) == 2L,
          all(vapply(bernoulli_reg$FC, function(x) all(is.finite(x@X)), logical(1))))
for (value in list("unknown", c("Bernoulli", "Gaussian"))) {
  expect_choice_error(do.call(MECfda_simDataGen_fcReg,
                              c(reg_arguments, list(distribution = value))))
}
