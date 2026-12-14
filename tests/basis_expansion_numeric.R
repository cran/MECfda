library(MECfda)

set.seed(1212)
n <- 40L
time_points <- seq(0, 1, length.out = 31L)
scores <- matrix(rnorm(n * 3L), nrow = n)
basis <- cbind(sin(2 * pi * time_points), cos(2 * pi * time_points),
               sin(4 * pi * time_points))
curves <- scores %*% t(basis) +
  matrix(rnorm(n * length(time_points), sd = 0.05), nrow = n)
fv <- functional_variable(curves, t_points = time_points)

fourier_numeric <- fourier_basis_expansion(fv, 3)
fourier_integer <- fourier_basis_expansion(fv, 3L)
fourier_fractional <- fourier_basis_expansion(fv, 3.9)
bspline_numeric <- bspline_basis_expansion(fv, 6, 3)
bspline_integer <- bspline_basis_expansion(fv, 6L, 3L)
bspline_fractional <- bspline_basis_expansion(fv, 6.9, 3)
stopifnot(identical(fourier_numeric, fourier_integer),
          identical(fourier_fractional, fourier_integer),
          identical(dim(fourier_numeric), c(n, 7L)),
          identical(bspline_numeric, bspline_integer),
          identical(bspline_fractional, bspline_integer),
          identical(dim(bspline_numeric), c(n, 6L)))

# The existing constructors also accept both representations of their counts.
fourier_series_numeric <- Fourier_series(
  cos = c(0.5, 1), sin = c(0.2, 0.3), k_cos = c(1, 2), k_sin = c(1, 2)
)
fourier_series_integer <- Fourier_series(
  cos = c(0.5, 1), sin = c(0.2, 0.3), k_cos = c(1L, 2L), k_sin = c(1L, 2L)
)
bspline_basis_numeric <- bspline_basis(df = 6, degree = 3)
bspline_basis_integer <- bspline_basis(df = 6L, degree = 3L)
bspline_basis_fractional <- bspline_basis(df = 6.9, degree = 3)
stopifnot(identical(fourier_series_numeric, fourier_series_integer),
          identical(bspline_basis_numeric, bspline_basis_integer),
          identical(bspline_basis_fractional, bspline_basis_integer),
          is.integer(fourier_series_numeric@k_cos),
          is.integer(fourier_series_numeric@k_sin),
          is.integer(bspline_basis_numeric@df),
          is.integer(bspline_basis_numeric@degree),
          is.null(bspline_basis()@df),
          validObject(bspline_basis_numeric), validObject(bspline_basis_integer))

# Exercise both public SIMEX paths with a numeric basis.order.
response <- data.frame(Y = scores[, 1] + rnorm(n, sd = 0.2))
scalar_covariates <- data.frame(Z1 = rnorm(n), Z2 = rnorm(n))
instrument <- curves + 5 +
  matrix(rnorm(length(curves), sd = 0.1), nrow = n)
for (basis_type in c("Fourier", "Bspline")) {
  basis_order <- if (basis_type == "Fourier") 3 else 6
  simex_result <- ME.fcQR_IV.SIMEX(
    data.Y = response,
    data.W = curves + 5,
    data.Z = scalar_covariates,
    data.M = instrument,
    basis.type = basis_type,
    basis.order = basis_order
  )
  expected_class <- if (basis_type == "Fourier") "Fourier_series" else "bspline_series"
  stopifnot(inherits(simex_result$coef.X, expected_class),
            all(is.finite(basis2fun(simex_result$coef.X, time_points))))
}
