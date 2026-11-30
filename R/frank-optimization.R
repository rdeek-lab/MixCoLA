#' Optimize the Frank Copula Regression Coefficients
#'
#' Standalone optimization layer, reusable without calling the full
#' `fit_frankcopula()` fitter or its two-stage Wald inference.
#'
#' @inheritParams frank_loglik
#' @param method `"BFGS"` (unconstrained) or `"L-BFGS-B"` (bounded).
#' @param grad Whether to use [frank_gradient()] analytically.
#' @param lim0,lim1 Lower/upper bounds for tau0 and tau1 respectively. Used only for `L-BFGS-B`.
#' @param start Initial `(tau0, tau1)` values.
#' @return A standard `optim()` result with estimated `par` in `(tau0, tau1)` order.
#' @export
optimize_frankcopula <- function(xi, xj, z, margin_i, margin_j,
                                 method = c("BFGS", "L-BFGS-B"),
                                 grad = TRUE,
                                 lim0 = c(-10, 10), lim1 = c(-10, 10),
                                 start = c(0, 0)) {
  method <- match.arg(method)
  if (length(start) != 2L || any(!is.finite(start))) {
    stop("start must be a finite length-two vector.")
  }
  objective <- function(par) {
    -frank_loglik(par, xi, xj, z, margin_i, margin_j)
  }
  gradient <- if (isTRUE(grad)) {
    function(par) -unname(frank_gradient(par, xi, xj, z, margin_i, margin_j))
  } else NULL

  args <- list(par = unname(start), fn = objective, gr = gradient,
               method = method, control = list(maxit = 500, reltol = 1e-8))
  if (method == "L-BFGS-B") {
    if (length(lim0) != 2L || length(lim1) != 2L ||
        any(!is.finite(c(lim0, lim1))) || lim0[1] >= lim0[2] ||
        lim1[1] >= lim1[2]) stop("Invalid coefficient bounds.")
    lower <- c(lim0[1], lim1[1])
    upper <- c(lim0[2], lim1[2])
    if (any(start < lower | start > upper)) {
      stop("start must lie within the L-BFGS-B coefficient bounds.")
    }
    args$lower <- lower; args$upper <- upper
    args$control <- list(maxit = 500, factr = 1e7, pgtol = 1e-8)
  }
  do.call(stats::optim, args)
}
