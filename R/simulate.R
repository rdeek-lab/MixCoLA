#' Simulate a Zero-Inflated Beta Pair with Frank Dependence
#'
#' @param n Number of subjects.
#' @param Z Numeric covariate vector of length `n`.
#' @param par_i,par_j Lists with numeric length-two components `rho`, `delta`, `kappa` for zero inflation, beta mean, and beta precision.
#' @param tau Copula regression coefficients `(tau0, tau1)`.
#' @return Data frame with `xi`, `xj`, and `z`.
#' @export
simpair <- function(n = 100, Z, par_i, par_j, tau) {
  if (length(Z) != n || any(!is.finite(Z))) stop("Z must be finite and have length n.")
  if (length(tau) != 2L) stop("tau must have length two.")
  for (pa in list(par_i, par_j)) {
    if (!all(c("rho", "delta", "kappa") %in% names(pa)) ||
        any(lengths(pa[c("rho", "delta", "kappa")]) != 2L)) {
      stop("Each marginal parameter list must contain length-two rho, delta, kappa.")
    }
  }
  for (i in seq_len(10000L)) {
    u <- stats::runif(n)
    b <- stats::runif(n)
    theta <- tau[1] + tau[2] * Z
    v <- b
    nonzero <- theta != 0
    if (any(nonzero)) {
      th <- theta[nonzero]; uu <- u[nonzero]; bb <- b[nonzero]
      v[nonzero] <- -log1p(bb * expm1(-th) / (bb + exp(-th * uu) * (1 - bb))) / th
    }
    pi <- stats::plogis(par_i$rho[1] + par_i$rho[2] * Z)
    mui <- stats::plogis(par_i$delta[1] + par_i$delta[2] * Z)
    phii <- exp(par_i$kappa[1] + par_i$kappa[2] * Z)
    pj <- stats::plogis(par_j$rho[1] + par_j$rho[2] * Z)
    muj <- stats::plogis(par_j$delta[1] + par_j$delta[2] * Z)
    phij <- exp(par_j$kappa[1] + par_j$kappa[2] * Z)
    xi <- dzibeta(u, pi, mui, phii)
    xj <- dzibeta(v, pj, muj, phij)
    if (all(is.finite(xi)) && all(is.finite(xj)) &&
        sum(xi == 0) <= floor(n * 0.95) &&
        sum(xj == 0) <= floor(n * 0.95) &&
        sum(xi > 0 & xj > 0) >= 5L) {
      return(data.frame(xi = xi, xj = xj, z = Z))
    }
  }
  stop("Unable to generate a pair satisfying the zero-count constraints in 10000 draws.")
}
