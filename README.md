# MixCoLA

A zero-inflated beta and covariate-dependent Frank copula R package for pairwise microbial associations. 

## Installation 

```r
# Install remotes if needed
install.packages("remotes")
# Install MixCoLA from GitHub
remotes::install_github("rdeek-lab/MixCoLA")
# Load the package
library(MixCoLA)
```

## Example

```r
library(MixCoLA)
set.seed(1)
z <- rnorm(500)
p_i <- list(rho = c(-2, 0.4), delta = c(-0.5, 0.2), kappa = c(1.5, 0))
p_j <- list(rho = c(-2, -0.2), delta = c(-0.4, -0.2), kappa = c(1.5, 0))
dat <- simpair(n = 500, Z = z, par_i = p_i, par_j = p_j, tau = c(1, 0.5))
fit <- fit_mixcola(dat, x = "xi", y = "xj", z = "z",
                   formula_p = ~ z, formula_mu = ~ z, formula_phi = ~ 1)
summary(fit)
predict(fit, newdata = data.frame(z = c(-1, 0, 1)), type = "rho")
```

Optimization methods: `BFGS` (unconstrained) and `L-BFGS-B` (separate coefficient
bounds). Wald inference is available only with a sufficiently well-conditioned
stacked estimating-equation Jacobian.
