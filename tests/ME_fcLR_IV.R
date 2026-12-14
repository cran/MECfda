library(MECfda)

set.seed(661)
n <- 100L
points <- seq(0, 1, length.out = 21L)
W <- matrix(rnorm(n * length(points)), n)
M <- W + matrix(rnorm(length(W), sd = 0.5), n)
Y <- as.vector(W %*% sin(points * pi) + rnorm(n))

# Independently solve the IV equations using the existing standardization
# and equal-weight projection convention. At n = 100 the basis count is five.
reference <- function(instrument, k = 5L) {
  basis <- splines::bs(points, df = k, intercept = TRUE)
  W_scores <- scale(W %*% basis / length(points))
  M_scores <- scale(instrument %*% basis / length(points))
  coefficients <- solve(crossprod(M_scores, W_scores),
                        crossprod(M_scores, scale(Y)))
  as.vector(basis %*% coefficients)
}

result <- ME.fcLR_IV(Y, W, M)
stopifnot(is.list(result), identical(names(result), "beta_tW"),
          identical(dim(result$beta_tW), c(length(points), 1L)),
          isTRUE(all.equal(as.vector(result$beta_tW), reference(M))),
          max(abs(reference(M) - reference(M, 4L))) > 1e-3)

# Non-equivalent instruments must affect the returned IV curve.
other_M <- M + outer(Y, sin(points * pi) + 1)
other <- ME.fcLR_IV(Y, W, other_M)
stopifnot(isTRUE(all.equal(as.vector(other$beta_tW), reference(other_M))),
          max(abs(result$beta_tW - other$beta_tW)) > 1e-3)

for (response in list(matrix(Y, ncol = 1L), data.frame(Y))) {
  fit <- ME.fcLR_IV(response, W, M)
  stopifnot(isTRUE(all.equal(as.vector(fit$beta_tW), as.vector(result$beta_tW))))
}
