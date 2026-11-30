# Parameters are consistently ordered (tau0, tau1, gamma_i, gamma_j).
.recompute_margin <- function(margin, gamma) {
  np <- length(margin$rho)
  nm <- length(margin$delta)
  nk <- length(margin$kappa)
  ir <- seq_len(np)
  im <- np + seq_len(nm)
  ik <- np + nm + seq_len(nk)
  p <- stats::plogis(drop(margin$Xp %*% gamma[ir]))
  mu <- stats::plogis(drop(margin$Xmu %*% gamma[im]))
  phi <- exp(drop(margin$Xphi %*% gamma[ik]))
  list(p = p, mu = mu, phi = phi,
       u = pzibeta(margin$x, p, mu, phi))
}

#' Two-Stage Stacked Estimating-Equation Matrix
#'
#' Each row contains copula scores followed by marginal BEZI scores.
#' The first two columns correspond to tau0 and tau1, respectively.
#'
#' @param eta Parameter vector (tau0, tau1, gamma_i, gamma_j).
#' @param xi,xj,z Observed responses and covariate.
#' @param margin_i,margin_j Marginal model outputs from [fit_zibeta()].
#' @return An n-by-d score matrix.
#' @keywords internal
psi_mat_twostage <- function(eta, xi, xj, z, margin_i, margin_j) {
  gi_len <- length(margin_i$rho) + length(margin_i$delta) + length(margin_i$kappa)
  gj_len <- length(margin_j$rho) + length(margin_j$delta) + length(margin_j$kappa)
  if (length(eta) != 2L + gi_len + gj_len) {
    stop("eta does not match the fitted marginal parameter dimensions.")
  }
  gi <- eta[2L + seq_len(gi_len)]
  gj <- eta[2L + gi_len + seq_len(gj_len)]
  mi <- .recompute_margin(margin_i, gi)
  mj <- .recompute_margin(margin_j, gj)
  dldt <- frank_dloglik_dtheta_vec(eta[1], eta[2], z, mi$u, mj$u, mi$p, mj$p, xi, xj)
  si <- zibeta_score_mat(margin_i$x, mi$p, mi$mu, mi$phi, margin_i$Xp, margin_i$Xmu, margin_i$Xphi)
  sj <- zibeta_score_mat(margin_j$x, mj$p, mj$mu, mj$phi, margin_j$Xp, margin_j$Xmu, margin_j$Xphi)
  ans <- cbind(tau0 = dldt, tau1 = z * dldt, si, sj)
  colnames(ans) <- c("tau0", "tau1", paste0("i_", seq_len(ncol(si))), paste0("j_", seq_len(ncol(sj))))
  ans
}

#' Two-Stage Sandwich Wald Test for the Frank Copula Slope
#'
#' Uses A = -d mean(psi)/d eta and B = mean(psi-centered)^T
#' (psi-centered), and Var(eta-hat) = A^{-1} B A^{-T}/n.
#' Returns missing inference if the estimating-equation Jacobian
#' is numerically singular; no generalized inverse is substituted.
#'
#' @param tau_hat Length-two estimate `(tau0, tau1)`.
#' @param xi,xj,z Observations and covariate.
#' @param margin_i,margin_j Fitted BEZI margins.
#' @param tau1_0 Null value of tau1, default zero.
#' @param rcond_min Smallest acceptable reciprocal condition number.
#' @return A list with `status`, `se_tau1`, `wald`, `p_val`,
#'   `vcov_tau`, `vcov_full`, and `rcond_A`.
#' @export
wald_twostage_tau1 <- function(tau_hat, xi, xj, z, margin_i, margin_j,
                               tau1_0 = 0, rcond_min = 1e-10) {
  eta_hat <- c(unname(tau_hat),
               unname(c(margin_i$rho, margin_i$delta, margin_i$kappa)),
               unname(c(margin_j$rho, margin_j$delta, margin_j$kappa)))
  fail <- function(status, rcond_A = NA_real_) {
    list(status = status, se_tau1 = NA_real_, wald = NA_real_,
         p_val = NA_real_, vcov_tau = matrix(NA_real_, 2, 2,
                                             dimnames = list(c("tau0", "tau1"), c("tau0", "tau1"))),
         vcov_full = NULL, rcond_A = rcond_A)
  }
  if (any(!is.finite(eta_hat))) return(fail("nonfinite_estimates"))
  psi <- tryCatch(psi_mat_twostage(eta_hat, xi, xj, z,
                                   margin_i, margin_j),
                  error = function(e) NULL)
  if (is.null(psi)) return(fail("score_evaluation_failed"))
  n <- nrow(psi)
  if (n <= ncol(psi)) return(fail("insufficient_sample"))
  if (any(!is.finite(psi))) return(fail("nonfinite_scores"))
  
  Sbar <- function(eta) {
    colMeans(psi_mat_twostage(eta, xi, xj, z, margin_i, margin_j))
  }
  A <- tryCatch(-numDeriv::jacobian(Sbar, eta_hat, method = "Richardson"),
                error = function(e) NULL)
  if (is.null(A) || any(!is.finite(A))) return(fail("jacobian_failed"))
  rc <- tryCatch(rcond(A), error = function(e) NA_real_)
  if (!is.finite(rc) || rc <= rcond_min) return(fail("singular_information", rc))
  
  A_inv <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(A_inv)) return(fail("singular_information", rc))
  psi_centered <- scale(psi, center = TRUE, scale = FALSE)
  B <- crossprod(psi_centered) / n
  vcov_full <- A_inv %*% B %*% t(A_inv) / n
  if (any(!is.finite(vcov_full)) || vcov_full[2, 2] <= 0) {
    return(fail("invalid_covariance", rc))
  }
  vcov_tau <- vcov_full[1:2, 1:2, drop = FALSE]
  dimnames(vcov_tau) <- list(c("tau0", "tau1"), c("tau0", "tau1"))
  wald <- (tau_hat[2] - tau1_0)^2 / vcov_tau[2, 2]
  list(status = "ok", se_tau1 = sqrt(vcov_tau[2, 2]),
       wald = unname(wald),
       p_val = stats::pchisq(wald, df = 1, lower.tail = FALSE),
       vcov_tau = vcov_tau, vcov_full = vcov_full, rcond_A = rc)
}
