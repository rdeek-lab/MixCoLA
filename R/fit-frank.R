#' Fit a Covariate-Dependent Frank Copula for Two BEZI Margins
#'
#' Estimate tau0 and tau1 using a two-stage Frank copula likelihood.
#' `BFGS` is unconstrained; `L-BFGS-B` applies `lim0` and `lim1`.
#'
#' @param xi,xj Numeric abundance vectors in `[0,1)`.
#' @param z Numeric covariate vector, with nonzero variance.
#' @param margin_i,margin_j Outputs of [fit_zibeta()].
#' @param method Either `"BFGS"` or `"L-BFGS-B"`.
#' @param grad Use the analytic gradient. If `FALSE`, `optim()` computes a numerical gradient.
#' @param lim0,lim1 Length-two coefficient bounds for L-BFGS-B only.
#' @param test Whether to compute a two-stage Wald test.
#' @param start Initial values `(tau0, tau1)`.
#' @seealso [optimize_frankcopula()], [frank_loglik()], [frank_gradient()]
#' @return A `mixcola` model object.
#' @export
fit_frankcopula <- function(xi, xj, z, margin_i, margin_j,
                            method = c("BFGS", "L-BFGS-B"), grad = TRUE,
                            lim0 = c(-100, 100), lim1 = c(-100, 100),
                            test = TRUE, start = c(0, 0)) {
  method <- match.arg(method)
  n <- length(z)
  if (length(xi) != n || length(xj) != n ||
      length(margin_i$u) != n || length(margin_j$u) != n ||
      length(margin_i$p) != n || length(margin_j$p) != n) {
    stop("Abundance, covariate, and marginal vectors must have equal lengths.")
  }
  if (!is.numeric(z) || any(!is.finite(z)) || n < 3L ||
      stats::sd(z) == 0) stop("z must be finite and have nonzero variance.")
  if (any(!is.finite(xi)) || any(!is.finite(xj)) ||
      any(xi < 0 | xi >= 1) || any(xj < 0 | xj >= 1)) {
    stop("Abundances must be finite and in [0,1).")
  }
  if (any(!is.finite(c(margin_i$u, margin_j$u,
                       margin_i$p, margin_j$p))) ||
      any(c(margin_i$p, margin_j$p) <= 0) ||
      any(c(margin_i$p, margin_j$p) >= 1) ||
      any(c(margin_i$u, margin_j$u) <= 0) ||
      any(c(margin_i$u, margin_j$u) > 1)) {
    stop("Marginal CDFs must lie in (0,1] and zero probabilities in (0,1).")
  }
  opt <- optimize_frankcopula(
    xi, xj, z, margin_i, margin_j, method = method, grad = grad, lim0 = lim0, lim1 = lim1, start = start
  )
  tau <- stats::setNames(opt$par, c("tau0", "tau1"))
  at_boundary <- FALSE
  if (method == "L-BFGS-B") {
    lower <- c(lim0[1], lim1[1])
    upper <- c(lim0[2], lim1[2])
    boundary_tol <- sqrt(.Machine$double.eps) * (1 + abs(c(lower, upper)))
    at_boundary <- any(abs(c(tau - lower, tau - upper)) <= boundary_tol)
  }
  margins_ok <- !isFALSE(margin_i$converged) && !isFALSE(margin_j$converged)
  infer <- if (isTRUE(test) && opt$convergence == 0L) {
    wald_twostage_tau1(tau, xi, xj, z, margin_i, margin_j)
  } else {
    infer_status <- if (!isTRUE(test)) "not_requested" else if (opt$convergence != 0L) {
      "optimization_not_converged"
    } 
    list(status = infer_status,
         se_tau1 = NA_real_, wald = NA_real_, p_val = NA_real_,
         vcov_tau = matrix(NA_real_, 2, 2, dimnames = list(c("tau0", "tau1"), c("tau0", "tau1"))),
         vcov_full = NULL, rcond_A = NA_real_)
  }
  theta <- as.vector(tau[1] + tau[2] * z)
  rho <- .frank_spearman_rho(theta)
  structure(list(coefficients = tau,
                 loglik = -opt$value,
                 convergence = opt$convergence,
                 optimization = opt,
                 method = method,
                 inference = infer,
                 se_tau1 = infer$se_tau1,
                 p_value = infer$p_val,
                 wald = infer$wald,
                 vcov = infer$vcov_tau,
                 theta = theta,
                 mean_rho = mean(rho),
                 margin_i = margin_i, margin_j = margin_j,
                 z = z, covariate = "z", call = match.call()),
            class = "mixcola")
}
