#' @method plot numericBasis_series
#' @rdname plot-numericBasis_series-method
#' @title Plot numeric basis function summation series.
#' @description S3 and S4 methods for plotting a numeric basis summation series.
#' Both \code{plot(x)} and \code{graphics::plot(x)} use the same implementation.
#' @include classDefintions.R
#'
#' @param x A \code{\link{numericBasis_series}} object.
#' @param y Ignored. Present for consistency with the generic \code{plot()} function.
#' @param ... other parameters to be passed through to plotting functions.
#'
#' @importFrom utils modifyList
#' @author Heyang Ji
#' @export
#' @examples
#' t_0 = 0
#' period = 1
#' t_points = seq(0.05,0.95,length.out = 19)
#' nb = numeric_basis(
#'   basis_function = cbind(1/2,cos(2*pi*t_points),sin(2*pi*t_points)),
#'   t_points       = t_points,
#'   t_0            = t_0,
#'   period         = period
#' )
#' ns = numericBasis_series(coef = c(0.8,1.2,1.6),numeric_basis = nb)
#' plot(ns)

plot.numericBasis_series <- function(x, y, ...) {
  t <- x@numeric_basis@t_0 + x@numeric_basis@period * (0:1000 / 1000)
  y <- numericBasisSeries2fun(x, t)
  defaults <- list(
    x = t,
    y = y,
    xlab = "Domain",
    ylab = "Series value",
    main = "Numeric Basis Function Series"
  )
  final_args <- utils::modifyList(defaults, list(...))
  do.call(plot, final_args)
}

#' @rdname plot-numericBasis_series-method
#' @export
setMethod("plot", signature(x = "numericBasis_series"), plot.numericBasis_series)
