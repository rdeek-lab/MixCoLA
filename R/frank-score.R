#' Observation-Level Frank Copula Score for Theta
#'
#' Computes the same copula score used by both Frank optimization
#' and the two-stage sandwich estimator.
#'
#' @param tau0,tau1 Frank regression intercept and slope.
#' @param z Numeric covariate.
#' @param u,v Marginal CDF values.
#' @param pi,pj Marginal zero-inflation probabilities.
#' @param xi,xj Observed microbial abundances.
#' @return One score `d log L_l / d theta_l` per subject.
frank_dloglik_dtheta_vec <- function(tau0, tau1, z, u, v, pi, pj, xi, xj) {
  .frank_obs_terms(tau0 + tau1 * z, xi, xj, u, v, pi, pj)$score
}

#' BEZI Observation-Level Scores
#'
#' @param x Abundance vector.
#' @param p,mu,phi Fitted BEZI parameters.
#' @param Xp,Xmu,Xphi Design matrices ordered as corresponding coefficients.
#' @return Matrix with marginal regression scores in rho, delta, kappa order.
#' @keywords internal
zibeta_score_mat <- function(x, p, mu, phi, Xp, Xmu, Xphi) {
  is0 <- x == 0
  dldeta_p <- ifelse(is0, 1 - p, -p)
  dldeta_mu <- dldeta_phi <- numeric(length(x))
  idx <- which(!is0)
  if (length(idx)) {
    a <- mu[idx] * phi[idx]
    b <- (1 - mu[idx]) * phi[idx]
    lx <- log(x[idx])
    l1x <- log1p(-x[idx])
    dldeta_mu[idx] <- phi[idx] * (lx - l1x - digamma(a) + digamma(b)) * mu[idx] * (1 - mu[idx])
    dldeta_phi[idx] <- phi[idx] * (mu[idx] * (lx - digamma(a) + digamma(a + b)) + (1 - mu[idx]) * (l1x - digamma(b) + digamma(a + b)))
  }
  cbind(Xp * dldeta_p, Xmu * dldeta_mu, Xphi * dldeta_phi)
}
