library(MECfda)

time_points <- seq(0, 1, length.out = 11L)
series <- list(
  Fourier = Fourier_series(double_constant = 2, cos = 0.5, sin = 0.25,
                           k_cos = 1, k_sin = 1, t_0 = 0, period = 1),
  Bspline = bspline_series(
    coef = 1 + (0:3) / 3,
    bspline_basis = bspline_basis(Boundary.knots = c(0, 1), df = 4L)
  ),
  Numeric = numericBasis_series(
    coef = c(0.5, -1, 2),
    numeric_basis = numeric_basis(
      basis_function = cbind(1, time_points, time_points^2),
      t_points = time_points, t_0 = 0, period = 1
    )
  )
)
expected <- list(
  Fourier = function(x) 1 + 0.5 * cos(2 * pi * x) + 0.25 * sin(2 * pi * x),
  Bspline = function(x) 1 + x,
  Numeric = function(x) 0.5 - x + 2 * x^2
)
expect_curve <- function(actual, target) {
  stopifnot(isTRUE(all.equal(actual, target, tolerance = 1e-12)))
}
expect_error <- function(expr) {
  stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
}
check_plot <- function(plot_function, object) {
  output <- tempfile(fileext = ".pdf")
  grDevices::pdf(output)
  on.exit({
    grDevices::dev.off()
    unlink(output)
  })
  plot_function(object, y = stop("The y argument must be ignored"),
                 xlim = c(0, 1), ylim = c(-2, 4), xaxs = "i", yaxs = "i",
                 type = "l", col = "navy", main = "Dispatch regression")
  stopifnot(isTRUE(all.equal(graphics::par("usr"), c(0, 1, -2, 4))))
}
plot_functions <- list(default = plot, S3 = graphics::plot, S4 = MECfda::plot)

# Check each S4 method against an analytic curve, including integer inputs and
# inherited methods for a subclass of each supported series class.
for (name in names(series)) {
  object <- series[[name]]
  expect_curve(MECfda::basis2fun(object, time_points), expected[[name]](time_points))
  expect_curve(MECfda::basis2fun(object, 0:1), expected[[name]](0:1))

  subclass <- paste0("MECfdaDispatch", name)
  methods::setClass(subclass, contains = class(object)[1L], where = .GlobalEnv)
  slots <- setNames(lapply(methods::slotNames(object), function(slot_name) {
    methods::slot(object, slot_name)
  }), methods::slotNames(object))
  child <- do.call(methods::new, c(list(Class = subclass), slots))
  expect_curve(MECfda::basis2fun(child, time_points), expected[[name]](time_points))
  for (plot_function in plot_functions) {
    check_plot(plot_function, object)
    check_plot(plot_function, child)
  }
}

grid <- functional_variable(X = matrix(0, nrow = 1L, ncol = length(time_points)),
                            t_points = time_points)
fit <- list(data = list(fc_list = rep(list(grid), length(series))),
            FC.BasisCoefficient = series)
subset_points <- time_points[c(1L, 4L, 9L)]

# These fixtures contain the coefficient curves and observation grids consumed
# by fc.beta, without requiring a model fit to test method registration.
for (model_class in c("fcRegression", "fcQR")) {
  for (prefix in list(character(), "MECfdaDispatchFit")) {
    class(fit) <- c(prefix, model_class, "Fourier_basis",
                    if (model_class == "fcQR") "rq" else "lm")
    expect_curve(MECfda::fc.beta(fit), expected[[1L]](time_points))
    for (i in seq_along(series)) {
      expect_curve(MECfda::fc.beta(fit, FC = i), expected[[i]](time_points))
      expect_curve(MECfda::fc.beta(fit, i, time_points), expected[[i]](time_points))
      expect_curve(MECfda::fc.beta(fit, FC = i, t_points = subset_points),
                   expected[[i]](subset_points))
    }
    expect_error(MECfda::fc.beta(fit, t_points = -0.1))
    expect_error(MECfda::fc.beta(fit, t_points = 1.1))
  }
}

expect_error(MECfda::basis2fun(list(), time_points))
expect_error(MECfda::basis2fun(series[[1L]], "invalid"))
expect_error(MECfda::fc.beta(list()))
stopifnot(methods::is(MECfda::basis2fun, "standardGeneric"),
          !methods::is(MECfda::fc.beta, "standardGeneric"))

