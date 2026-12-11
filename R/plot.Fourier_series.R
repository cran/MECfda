#' @method plot Fourier_series
#' @rdname plot-Fourier_series-method
#' @title Plot Fourier basis summation series.
#' @description S3 and S4 methods for plotting a Fourier basis summation series.
#' Both \code{plot(x)} and \code{graphics::plot(x)} use the same implementation.
#' @include classDefintions.R
#'
#' @param x A \code{\link{Fourier_series}} object.
#' @param y Ignored. Present for consistency with the generic \code{plot()} function.
#' @param ... other parameters to be passed through to plotting functions.
#'
#' @importFrom utils modifyList
#' @author Heyang Ji
#' @export
#' @examples
#' fsc = Fourier_series(
#' double_constant = 0.5,
#' cos = c(0,0.3),
#' sin = c(1,0.7),
#' k_cos = 1:2,
#' )
#' plot(fsc)

plot.Fourier_series <- function(x, y, ...) {
  t <- x@t_0 + x@period * (0:1000 / 1000)
  y <- FourierSeries2fun(x, t)
  defaults <- list(
    x = t,
    y = y,
    xlab = "Domain",
    ylab = "Series value",
    main = "Fourier Series"
  )
  final_args <- utils::modifyList(defaults, list(...))
  do.call(plot, final_args)
}

#' @rdname plot-Fourier_series-method
#' @export
setMethod("plot", signature(x = "Fourier_series"), plot.Fourier_series)
