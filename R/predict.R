#' Predict Dependence from a MixCoLA Model
#'
#' @param object Fitted `mixcola` model.
#' @param newdata Data frame with the fitted covariate name, or a numeric vector of covariate values. Defaults to original observations.
#' @param type Return Frank `theta` or Spearman's `rho`.
#' @return Numeric vector of predicted dependence parameters.
#' @export
predict.mixcola <- function(object, newdata = NULL, type = c("rho", "theta")) {
  type <- match.arg(type)
  z <- if (is.null(newdata)) object$z else if (is.numeric(newdata)) {
    newdata
  } else {
    newdata[[object$covariate]]
  }
  if (is.null(z) || !is.numeric(z) || any(!is.finite(z))) {
    stop("newdata must contain a finite numeric covariate.")
  }
  theta <- unname(object$coefficients["tau0"] +
                    object$coefficients["tau1"] * z)
  if (type == "theta") return(theta)
  .frank_spearman_rho(theta)
}
