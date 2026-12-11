#' @method plot bspline_series
#' @rdname plot-bspline_series-method
#' @title Plot b-splines basis summation series.
#' @description S3 and S4 methods for plotting a B-spline basis summation series.
#' Both \code{plot(x)} and \code{graphics::plot(x)} use the same implementation.
#' @include classDefintions.R
#'
#' @param x A \code{\link{bspline_series}} object.
#' @param y Ignored. Present for consistency with the generic \code{plot()} function.
#' @param ... other parameters to be passed through to plotting functions.
#'
#' @importFrom utils modifyList
#' @author Heyang Ji
#' @export
#' @examples
#' bsb = bspline_basis(
#' Boundary.knots = c(0,24),
#' intercept      = TRUE,
#' df             = NULL,
#' degree         = 3
#' )
#' bss = bspline_series(
#' coef = c(2,1,1.5,3),
#' bspline_basis = bsb
#' )
#' plot(bss)

plot.bspline_series <- function(x, y, ...) {
  t <- x@bspline_basis@Boundary.knots[1] +
    diff(x@bspline_basis@Boundary.knots) * (0:1000 / 1000)
  y <- bsplineSeries2fun(x, t)
  defaults <- list(
    x = t,
    y = y,
    xlab = "Domain",
    ylab = "Series value",
    main = "B-splines Series"
  )
  final_args <- utils::modifyList(defaults, list(...))
  do.call(plot, final_args)
}

#' @rdname plot-bspline_series-method
#' @export
setMethod("plot", signature(x = "bspline_series"), plot.bspline_series)
