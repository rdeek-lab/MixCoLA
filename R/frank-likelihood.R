# Frank copula log-likelihood and score.
# The four observation types are evaluated separately. 
.frank_obs_terms <- function(theta, xi, xj, u, v, pi, pj) {
  ll <- score <- numeric(length(theta))
  
  s1 <- which(xi != 0 & xj != 0)
  s2 <- which(xi == 0 & xj != 0)
  s3 <- which(xi != 0 & xj == 0)
  s4 <- which(xi == 0 & xj == 0)
  
  # s1: both observations are positive.
  if (length(s1) > 0L) {
    iz <- s1[theta[s1] == 0]
    inonzero <- s1[theta[s1] != 0]
    
    if (length(iz) > 0L) {
      ll[iz] <- 0
      score[iz] <- (1 - 2 * u[iz]) * (1 - 2 * v[iz]) / 2
    }
    if (length(inonzero) > 0L) {
      th <- theta[inonzero]
      uu <- u[inonzero]
      vv <- v[inonzero]
      den <- expm1(-th) + expm1(-th * uu) * expm1(-th * vv)
      
      ll[inonzero] <- -th * (uu + vv) + log(-th * expm1(-th) / den^2)
      
      score[inonzero] <- -uu - vv + (expm1(-th) - th * exp(-th)) / (th * expm1(-th)) + 2 * (exp(-th) + uu * exp(-th * uu) * expm1(-th * vv) + vv * exp(-th * vv) * expm1(-th * uu)) / den
    }
  }
  
  # s2: first observation is zero, second is positive.
  if (length(s2) > 0L) {
    iz <- s2[theta[s2] == 0]
    inonzero <- s2[theta[s2] != 0]
    
    if (length(iz) > 0L) {
      ll[iz] <- log(pi[iz])
      score[iz] <- (1 - pi[iz]) * (1 - 2 * v[iz]) / 2
    }
    if (length(inonzero) > 0L) {
      th <- theta[inonzero]
      pp <- pi[inonzero]
      vv <- v[inonzero]
      den <- expm1(-th) + expm1(-th * pp) * expm1(-th * vv)
      
      ll[inonzero] <- -th * vv + log(expm1(-th * pp) / den)
      
      score[inonzero] <- -vv -
        pp * exp(-th * pp) / expm1(-th * pp) + (exp(-th) + pp * exp(-th * pp) * expm1(-th * vv) + vv * exp(-th * vv) * expm1(-th * pp)) / den
    }
  }
  
  # s3: first observation is positive, second is zero.
  if (length(s3) > 0L) {
    iz <- s3[theta[s3] == 0]
    inonzero <- s3[theta[s3] != 0]
    
    if (length(iz) > 0L) {
      ll[iz] <- log(pj[iz])
      score[iz] <- (1 - pj[iz]) * (1 - 2 * u[iz]) / 2
    }
    if (length(inonzero) > 0L) {
      th <- theta[inonzero]
      pp <- pj[inonzero]
      uu <- u[inonzero]
      den <- expm1(-th) + expm1(-th * pp) * expm1(-th * uu)
      
      ll[inonzero] <- -th * uu + log(expm1(-th * pp) / den)
      
      score[inonzero] <- -uu - pp * exp(-th * pp) / expm1(-th * pp) +  (exp(-th) +  pp * exp(-th * pp) * expm1(-th * uu) + uu * exp(-th * uu) * expm1(-th * pp)) / den
    }
  }
  
  # s4: both observations are zero.
  if (length(s4) > 0L) {
    iz <- s4[theta[s4] == 0]
    inonzero <- s4[theta[s4] != 0]
    
    if (length(iz) > 0L) {
      ll[iz] <- log(pi[iz] * pj[iz])
      score[iz] <- (1 - pi[iz]) * (1 - pj[iz]) / 2
    }
    
    if (length(inonzero) > 0L) {
      th <- theta[inonzero]
      pp <- pi[inonzero]
      qq <- pj[inonzero]
      
      e0 <- expm1(-th)
      ei <- expm1(-th * pp)
      ej <- expm1(-th * qq)
      
      a <- ei * ej / e0
      L <- log1p(a)
      
      # Original log-likelihood
      ll[inonzero] <- log(-L / th)
      
      # Algebraically equivalent score
      xp <- th * pp
      xq <- th * qq
      
      gp <- -(expm1(xp) - xp) / (th * expm1(xp))
      gq <- -(expm1(xq) - xq) / (th * expm1(xq))
      g1 <- -(expm1(th) - th) / (th * expm1(th))
      
      dlogr <- gp + gq - g1
      
      r <- -a / th
      da <- -r * (1 + th * dlogr)
      
      score[inonzero] <- dlogr +
        da * (a - (1 + a) * L) /
        (a * (1 + a) * L)
    }
    
  }
  
  list(loglik = ll, score = score)
}

#' Frank Copula Log-Likelihood
#'
#' Returns the joint (copula component) log-likelihood for a pair of
#' zero-inflated beta outcomes. Both margins are treated as fitted.
#'
#' @param tau Length-two vector `(tau0, tau1)`.
#' @param xi,xj Observed relative abundances in `[0,1)`.
#' @param z Numeric covariate vector.
#' @param margin_i,margin_j Outputs of [fit_zibeta()].
#' @return Scalar log-likelihood.
#' @export
frank_loglik <- function(tau, xi, xj, z, margin_i, margin_j) {
  theta <- tau[1] + tau[2] * z
  sum(.frank_obs_terms(theta, xi, xj, margin_i$u, margin_j$u, margin_i$p, margin_j$p)$loglik)
}

#' Frank Copula Score with Respect to Regression Coefficients
#'
#' @inheritParams frank_loglik
#' @return Named gradient of the log-likelihood in `(tau0, tau1)` order.
#' @export
frank_gradient <- function(tau, xi, xj, z, margin_i, margin_j) {
  theta <- tau[1] + tau[2] * z
  s <- .frank_obs_terms(theta, xi, xj, margin_i$u, margin_j$u, margin_i$p, margin_j$p)$score
  c(tau0 = sum(s), tau1 = sum(z * s))
}

#' Spearman's rho for a Frank copula, including exact independence.
#' @keywords internal
.frank_spearman_rho <- function(theta) {
  out <- numeric(length(theta))
  nonzero <- theta != 0
  out[nonzero] <- vapply(theta[nonzero], function(th) {
    copula::rho(copula::frankCopula(th))
  }, numeric(1))
  out
}
