library(MECfda)

set.seed(1209)
n <- 40L
time_points <- seq(0, 1, length.out = 31L)
scores <- matrix(rnorm(n * 3L), nrow = n)
basis <- cbind(sin(2 * pi * time_points), cos(2 * pi * time_points),
               sin(4 * pi * time_points))
curves <- scores %*% t(basis) +
  matrix(rnorm(n * length(time_points), sd = 0.05), nrow = n)
fv <- functional_variable(curves, t_points = time_points)

set.seed(1210)
numeric_result <- FPC_basis_expansion(fv, 3)
set.seed(1210)
integer_result <- FPC_basis_expansion(fv, 3L)
set.seed(1210)
fractional_result <- FPC_basis_expansion(fv, 3.9)
stopifnot(isTRUE(all.equal(numeric_result, integer_result)),
          isTRUE(all.equal(fractional_result, integer_result)),
          identical(dim(numeric_result), c(n, 3L)))

# Exercise the public SIMEX path with a numeric basis.order.
set.seed(1211)
response <- data.frame(Y = scores[, 1] + rnorm(n, sd = 0.2))
scalar_covariates <- data.frame(Z1 = rnorm(n), Z2 = rnorm(n))
instrument <- curves + 5 +
  matrix(rnorm(length(curves), sd = 0.1), nrow = n)
simex_result <- ME.fcQR_IV.SIMEX(
  data.Y = response,
  data.W = curves + 5,
  data.Z = scalar_covariates,
  data.M = instrument,
  basis.type = "FPC",
  basis.order = 3
)
stopifnot(inherits(simex_result$coef.X, "numericBasis_series"),
          length(simex_result$coef.X@coef) == 3L,
          all(is.finite(simex_result$coef.X@coef)))
