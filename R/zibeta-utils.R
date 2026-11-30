#' Zero-Inflated Beta Quantile Transform
#'
#' @param u Uniform quantile(s) in `[0,1]`.
#' @param p Zero-inflation probability.
#' @param mu Beta mean.
#' @param phi Beta precision.
#' @return Zero-inflated beta quantile(s).
#' @importFrom stats qbeta
#' @export
dzibeta <- function(u, p, mu, phi){
  suppressWarnings(
    ifelse((u > p) & (p != 1), qbeta((u-p)/(1-p), shape1 = mu*phi, shape2 = (1-mu)*phi), 0)
  )
}

#' Zero-Inflated Beta CDF
#'
#' @param x Observation(s) in `[0,1]`.
#' @inheritParams dzibeta
#' @return Marginal CDF values.
#' @importFrom stats pbeta
#' @export
pzibeta <- function(x, p, mu, phi){
  ifelse(x <= 0, p, ifelse(x >= 1, 1, p + (1-p)*pbeta(x, shape1 = mu*phi, shape2 = (1-mu)*phi)))
}
