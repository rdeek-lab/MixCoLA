#' Fit the MixCoLA Model
#'
#' Runs BEZI marginal regression for two microbial variables, followed by joint Frank copula estimation and optional two-stage sandwich Wald inference for the tau1
#'
#' @param data Data frame containing two abundance columns and one covariate.
#' @param x,y Names of the two microbial abundance columns.
#' @param z Name of a numeric covariate column.
#' @param formula_p Formula for zero-inflation probability. Default `~ z`, using the covariate name supplied in `z`.
#' @param formula_mu Formula for beta mean (default `~ z`).
#' @param formula_phi Formula for beta precision (default `~ 1`).
#' @inheritParams fit_frankcopula
#' @return An object of class `mixcola` containing parameter estimates, fitted margins, optimization details, and Wald inference.
#' @export
fit_mixcola <- function(data, x, y, z,
                        formula_p = NULL, formula_mu = NULL, formula_phi = ~ 1,
                        method = c("BFGS", "L-BFGS-B"), grad = TRUE,
                        lim0 = c(-10, 10), lim1 = c(-10, 10),
                        test = TRUE, start = c(0, 0)) {
  data <- as.data.frame(data)
  vars <- c(x, y, z)
  if (length(vars) != 3L || any(!vars %in% names(data)) || length(unique(vars)) != 3L) {
    stop("x, y, z must identify three distinct columns in data.")
  }
  if (is.null(formula_p)) formula_p <- stats::reformulate(z)
  if (is.null(formula_mu)) formula_mu <- stats::reformulate(z)
  formula_p <- stats::as.formula(formula_p)
  formula_mu <- stats::as.formula(formula_mu)
  formula_phi <- stats::as.formula(formula_phi)
  if (length(formula_mu) != 2L) {
    stop("formula_mu must be one-sided, e.g. ~ z.")
  }
  mu_i <- stats::as.formula(call("~", as.name(x), formula_mu[[2L]]),
                            env = environment(formula_mu))
  mu_j <- stats::as.formula(call("~", as.name(y), formula_mu[[2L]]),
                            env = environment(formula_mu))
  if (anyNA(data[, vars, drop = FALSE])) {
    stop("Abundances and covariate cannot contain missing values.")
  }
  mi <- fit_zibeta(data, formula_p, mu_i, formula_phi)
  mj <- fit_zibeta(data, formula_p, mu_j, formula_phi)
  fit <- fit_frankcopula(data[[x]], data[[y]], data[[z]], mi, mj,
                         method = match.arg(method), grad = grad,
                         lim0 = lim0, lim1 = lim1, test = test, start = start)
  fit$covariate <- z
  fit$x_name <- x
  fit$y_name <- y
  fit$call <- match.call()
  fit
}
