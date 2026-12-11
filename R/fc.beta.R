#' @title Extract the value of coefficient parameter function
#' @description
#' S3 generic function to extract the value of coefficient parameter function of the covariates
#' from linear model with functional covariates at some certain points.
#' @details Methods are provided for \code{fcRegression} and \code{fcQR} objects
#' and their S3 subclasses.
#' @param object An object that represents a functional covariates linear model.
#' @param FC An integer, represent the ordinal number of the functional covariate.
#' Default is 1, which is take the first functional covariate.
#' @param t_points Sequence of the measurement (time) points.
#' @param ... Additional arguments for methods.
#' @return A numeric atomic vector
#' @export
#' @author Heyang Ji
fc.beta <- function(object, ...) UseMethod("fc.beta")

#' @rdname fc.beta
#' @method fc.beta fcRegression
#' @export
fc.beta.fcRegression <- function(object, FC = 1, t_points = NULL, ...) {
  if (is.null(t_points)) {
    t_points <- object$data$fc_list[[FC]]@t_points
  } else if (!(all(t_points >= object$data$fc_list[[FC]]@t_0) &
               all(t_points <= object$data$fc_list[[FC]]@t_0 +
                     object$data$fc_list[[FC]]@period))) {
    stop("t_points out of boundary")
  }
  return(basis2fun(object$FC.BasisCoefficient[[FC]], t_points))
}

#' @rdname fc.beta
#' @method fc.beta fcQR
#' @export
fc.beta.fcQR <- function(object, FC = 1, t_points = NULL, ...) {
  if (is.null(t_points)) {
    t_points <- object$data$fc_list[[FC]]@t_points
  } else if (!(all(t_points >= object$data$fc_list[[FC]]@t_0) &
               all(t_points <= object$data$fc_list[[FC]]@t_0 +
                     object$data$fc_list[[FC]]@period))) {
    stop("t_points out of boundary")
  }
  return(basis2fun(object$FC.BasisCoefficient[[FC]], t_points))
}
