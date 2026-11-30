#' @export
coef.mixcola <- function(object, ...) object$coefficients

#' @export
vcov.mixcola <- function(object, ...) object$vcov

#' @export
print.mixcola <- function(x, ...) {
  cat("MixCoLA: covariate-dependent Frank copula\n")
  print(x$coefficients)
  cat("Optimization:", if (x$convergence == 0L) "converged" else "not converged", "\n")
  cat("Inference:", x$inference$status, "\n")
  invisible(x)
}

#' @export
summary.mixcola <- function(object, ...) {
  se <- if (all(is.finite(object$vcov))) {
    sqrt(pmax(0, diag(object$vcov)))
  } else rep(NA_real_, 2L)
  tab <- cbind(Estimate = unname(object$coefficients),
               `Std. Error` = se)
  rownames(tab) <- c("tau0", "tau1")
  ans <- list(coefficients = tab,
              wald = object$wald, p_value = object$p_value,
              inference_status = object$inference$status,
              loglik = object$loglik,
              convergence = object$convergence,
              mean_rho = object$mean_rho,
              call = object$call)
  class(ans) <- "summary.mixcola"
  ans
}

#' @export
print.summary.mixcola <- function(x, ...) {
  cat("MixCoLA model summary\n")
  print(x$coefficients)
  cat("Log-likelihood:", x$loglik, "\n")
  cat("Mean fitted Spearman's rho:", x$mean_rho, "\n")
  cat("Inference status:", x$inference_status, "\n")
  if (x$inference_status == "ok") {
    cat("Wald statistic (H0: tau1 = 0):", x$wald, "\n")
    cat("Wald p-value:", x$p_value, "\n")
  }
  invisible(x)
}
