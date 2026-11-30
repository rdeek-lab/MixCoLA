#' Fit a Zero-Inflated Beta Marginal Model
#'
#' Fits BEZI marginal models for the probability of zero, beta mean, and beta precision using `gamlss`.
#'
#' @param df A data frame.
#' @param formula_p Formula for the zero probability.
#' @param formula_mu Formula with microbial abundance response.
#' @param formula_phi Formula for beta precision.
#' @return A list with marginal coefficients `rho`, `delta`, `kappa`, fitted `p`, `mu`, `phi`, marginal CDF `u`, design matrices, and the fitted `gamlss` object.
#' @export
fit_zibeta <- function(df, formula_p = ~ 1, formula_mu = y ~ 1, formula_phi = ~ 1) {
  df <- as.data.frame(df)
  formula_mu <- stats::as.formula(formula_mu)
  formula_p <- stats::as.formula(formula_p)
  formula_phi <- stats::as.formula(formula_phi)

  response <- all.vars(formula_mu[[2L]])

  x <- df[[response]]
  if (!is.numeric(x) || anyNA(x) || any(x < 0 | x >= 1)) {
    stop("Marginal observations must be numeric in [0,1), without missing values.")
  }
  
  model <- gamlss::gamlss(
    formula = formula_mu,
    sigma.formula = formula_phi,
    nu.formula = formula_p,
    family = gamlss.dist::BEZI,
    data = df,
    control = gamlss::gamlss.control(n.cyc = 40, trace = FALSE)
  )
  if (!isTRUE(model$converged)) {
    model <- gamlss::refit(model)
  }
  if (!isTRUE(model$converged)) {
    warning("BEZI marginal model did not converge.", call. = FALSE)
  }
  p <- as.vector(stats::fitted(model, "nu"))
  mu <- as.vector(stats::fitted(model, "mu"))
  phi <- as.vector(stats::fitted(model, "sigma"))
  if (length(p) != nrow(df) || length(mu) != nrow(df) || length(phi) != nrow(df)) {
    stop("Marginal fit changed observation count; check missing covariates.")
  }
  coef <- gamlss::coefAll(model)
  rho <- coef$nu; delta <- coef$mu; kappa <- coef$sigma
  
  align <- function(mat, cf) {
    if (is.null(names(cf)) || !all(names(cf) %in% colnames(mat))) {
      stop("Marginal design matrix does not match estimated coefficients.")
    }
    mat[, names(cf), drop = FALSE]
  }
  Xp <- align(stats::model.matrix(formula_p, data = df), rho)
  Xmu <- align(stats::model.matrix(formula_mu, data = df), delta)
  Xphi <- align(stats::model.matrix(formula_phi, data = df), kappa)
  
  list(rho = rho, delta = delta, kappa = kappa,
       p = p, mu = mu, phi = phi,
       u = pzibeta(x, p, mu, phi),
       Xp = Xp, Xmu = Xmu, Xphi = Xphi,
       x = x, x_name = response, model = model,
       converged = isTRUE(model$converged))
}
