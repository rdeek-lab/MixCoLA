# MixCoLA

A zero-inflated beta / covariate-dependent Frank copula R package for pairwise microbial associations. 

## Installation 

```r
install.packages(c("gamlss", "gamlss.dist", "copula", "numDeriv", "devtools", "roxygen2"))
devtools::document("/path/to/MixCoLA")
devtools::install("/path/to/MixCoLA")
```

## Example

```r
library(MixCoLA)
set.seed(123)
z <- rnorm(300)
p_i <- list(rho = c(-2, 0.4), delta = c(-0.5, 0.2), kappa = c(1.5, 0))
p_j <- list(rho = c(-2, -0.2), delta = c(-0.4, -0.2), kappa = c(1.5, 0))
dat <- simpair(n = 300, Z = z, par_i = p_i, par_j = p_j, tau = c(0.5, 0.8))
fit <- fit_mixcola(dat, x = "xi", y = "xj", z = "z",
                   formula_p = ~ z, formula_mu = ~ z, formula_phi = ~ 1)
summary(fit)
predict(fit, newdata = data.frame(z = c(-1, 0, 1)), type = "rho")
```

Optimization methods: `BFGS` (unconstrained) and `L-BFGS-B` (separate coefficient
bounds). Wald inference is available only with a sufficiently well-conditioned
stacked estimating-equation Jacobian.