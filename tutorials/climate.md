viord: Climate Policy Support Case Study
================
Emanuele Aliverti

Install or load the package.

``` r
#pak::pkg_install("github::emanuelealiverti/EPCP/viord@newton-thresholds") # Current beta version on the branch
library(viord)
```

## Data Loading

Load the TISP data (Mede and Cologna 2023), downloading them from
[OSF](https://osf.io/download/xjc4p) or from a local cache, if
available.

``` r
url_data   <- "https://osf.io/download/xjc4p"
cache_file <- "tisp.rds"   # local cache

if (file.exists(cache_file)) {
  dd <- readRDS(cache_file)
} else {
  tmp_file <- tempfile(fileext = ".csv")
  curl::curl_download(url_data, tmp_file)
  dd <- read.csv2(tmp_file)
  unlink(tmp_file)
  saveRDS(dd, cache_file)
}
```

## Response Variable: Climate Policy Support

List the five climate-policy items, treat “Not applicable” (value 4) as
missing, and build the support score as their sum.

``` r
items <- grep("^CLIM_POLSUPPORT_", names(dd), value = TRUE)
items
```

    ## [1] "CLIM_POLSUPPORT_fueltax"         "CLIM_POLSUPPORT_publictransport"
    ## [3] "CLIM_POLSUPPORT_sustenergy"      "CLIM_POLSUPPORT_protection"     
    ## [5] "CLIM_POLSUPPORT_foodtax"

``` r
for (v in items) dd[[v]][dd[[v]] == 4] <- NA
dd$clim_sum <- rowSums(dd[, items])
```

## Covariate Preparation

Select the covariates and drop incomplete cases.

``` r
vars_keep <- c("DEM_AGE", "DEM_INCOME_USD_log",
               "COUNTRY_CODE",
               "DEM_GENDER_male",
               "DEM_EDU",
               "DEM_POL_right",
               "DEM_RELIGIOUS",
               "DEM_RESIDENCE")
df <- na.omit(dd[, c(vars_keep, "clim_sum")])
```

Create the ordinal outcome with `K = 5` equal-width categories.

``` r
K     <- 5
df$Yt <- cut(df$clim_sum, breaks = K, include.lowest = TRUE,
             ordered_result = TRUE)
```

## Nonlinear Effects via Penalized Splines

Build penalized spline bases for age and log-income in mixed-model form,
reyling on `mgcv` internal utilities to separate the null-space from the
penalized part. All inputs are rescaled following Gelman (2008)

``` r
library(mgcv)

age    <- df$DEM_AGE
income <- df$DEM_INCOME_USD_log

# Gelman (2008): centre and divide by two standard deviations
rescale2 <- function(x, ref = x) (x - mean(ref)) / (2 * sd(ref))
age_s    <- rescale2(age)
income_s <- rescale2(income)

# penalized basis in mixed-model form: Xf spans the penalty null space
# (fixed effect), Xr the penalized part (random effects)
make_smooth <- function(x, k = 15) {
  sm <- smoothCon(s(x, bs = "tp", k = k), data = data.frame(x = x),
                  absorb.cons = TRUE)[[1]]
  re <- smooth2random(sm, "", type = 2)
  list(sm = sm, trans = re$trans.U %*% diag(re$trans.D),
       n_rand = ncol(re$rand$Xr))
}

# evaluate a smooth at new points, with the same transformation
eval_smooth <- function(S, x) {
  M <- PredictMat(S$sm, data.frame(x = x)) %*% S$trans
  list(Xr = M[, seq_len(S$n_rand), drop = FALSE],
       Xf = M[, -seq_len(S$n_rand), drop = FALSE])
}

S_age <- make_smooth(age_s)
S_inc <- make_smooth(income_s)

B_age <- eval_smooth(S_age, age_s)
B_inc <- eval_smooth(S_inc, income_s)
```

Evaluate the bases on prediction grids.

``` r
age_grid    <- seq(min(age),    max(age),    length.out = 200)
income_grid <- seq(min(income), max(income), length.out = 200)

Bn_age <- eval_smooth(S_age, rescale2(age_grid,    age))
Bn_inc <- eval_smooth(S_inc, rescale2(income_grid, income))
```

## Fixed-Effects Design Matrix

Build the fixed-effects design matrix, with an intercept and the
remaining covariates rescaled in the same way.

``` r
X_other <- model.matrix(~ DEM_GENDER_male + DEM_EDU + DEM_POL_right +
                           DEM_RELIGIOUS + DEM_RESIDENCE,
                         data = df)[, -1]
X_other <- apply(X_other, 2, rescale2)

X <- cbind(1, B_age$Xf, B_inc$Xf, X_other)
colnames(X)[1:3] <- c("(Intercept)", "age_lin", "inc_lin")
```

## Random Effects

Build the random-effects design matrix and its variance groups.

``` r
country   <- factor(df$COUNTRY_CODE)
Z_country <- model.matrix(~ country - 1)
colnames(Z_country) <- levels(country)

Z       <- cbind(B_age$Xr, B_inc$Xr, Z_country)
Z_group <- c(rep("age",     ncol(B_age$Xr)),
             rep("income",  ncol(B_inc$Xr)),
             rep("country", ncol(Z_country)))
colnames(Z) <- c(paste0("age_z", seq_len(ncol(B_age$Xr))),
                 paste0("inc_z", seq_len(ncol(B_inc$Xr))),
                 levels(country))
```

## Model Fitting

Run the model with `PMF_mixed` and save the fit. The country indicators
sum to one, so the location of the latent scale could be carried either
by the thresholds or by the country effects. With `fix_alpha1 = TRUE`
the first threshold is fixed at zero and the intercept carries the
location. The fixed-effects design matrix `X` include a column of ones
exactly for this purpose. In the `summary` output, the fixed threshold
is marked as `alpha[1]*`.

``` r
p     <- ncol(X)
prior <- list(mu0 = rep(0, p), Q0 = diag(1 / 10, p), s_sigma = 1)

fit <- viord(Y       = df$Yt,
             X       = X,
             Z       = Z,
             Z_group = Z_group,
             prior   = prior,
             algorithm = "PMF_mixed",
             control   = viord.control(tol_inner   = 1e-7,
                                       tol_outer   = 1e-7,
                                       maxit_inner = 200,
                                       maxit_outer = 500,
                                       fix_alpha1  = TRUE))
saveRDS(fit, "climate/fit.rds")
summary(fit)
```

    ## 
    ## Summary of VI Ordinal Model
    ## Inference algorithm: PMF_mixed 
    ## 
    ## Posterior estimates:
    ##                 Estimate Std. Error
    ## (Intercept)      2.1190   0.0328   
    ## age_lin         -0.0234   0.0346   
    ## inc_lin          0.0259   0.1641   
    ## DEM_GENDER_male  0.0056   0.0105   
    ## DEM_EDU          0.2158   0.0113   
    ## DEM_POL_right   -0.3761   0.0110   
    ## DEM_RELIGIOUS    0.0622   0.0121   
    ## DEM_RESIDENCE    0.1447   0.0109   
    ## 
    ## Threshold parameters (cutpoints):
    ##           Estimate
    ## alpha[1]* 0.0000  
    ## alpha[2]  0.6971  
    ## alpha[3]  1.6826  
    ## alpha[4]  2.7917  
    ## 
    ## Random-effect variance posterior:
    ##                   a       b       Mean    E[1/sigma2]
    ## sigma_u2[age]      7.0000  0.0872  0.0145 80.3158    
    ## sigma_u2[income]   7.0000 32.7457  5.4576  0.2138    
    ## sigma_u2[country] 33.5000  2.2595  0.0695 14.8263    
    ## 
    ## VEM converged after 38 iterations (tol_outer = 1e-07); latest inner loop converged in 2 iterations.
    ## Approx. log marginal likelihood: -54421

## Smooth Effects of Age and Log-Income

Compute and plot the smooth effects with 95% credible intervals.

``` r
m_all <- fit$est$m_joint
S_all <- fit$est$S_joint

# Posterior mean and pointwise sd of a centred smooth
smooth_post <- function(W_grid, W_obs, idx) {
  C  <- sweep(W_grid, 2, colMeans(W_obs))
  f  <- drop(C %*% m_all[idx])
  se <- sqrt(rowSums((C %*% S_all[idx, idx]) * C))
  list(f = f, se = se)
}

idx_age <- c(which(colnames(X) == "age_lin"),
             p + which(Z_group == "age"))
idx_inc <- c(which(colnames(X) == "inc_lin"),
             p + which(Z_group == "income"))

sm_age <- smooth_post(cbind(Bn_age$Xf, Bn_age$Xr),
                      cbind(B_age$Xf, B_age$Xr), idx_age)
sm_inc <- smooth_post(cbind(Bn_inc$Xf, Bn_inc$Xr),
                      cbind(B_inc$Xf, B_inc$Xr), idx_inc)

z95 <- qnorm(0.975)

plot_smooth <- function(grid, sm, xlab, main, rug_x) {
  lwr <- sm$f - z95 * sm$se
  upr <- sm$f + z95 * sm$se
  plot(grid, sm$f, type = "n", ylim = range(lwr, upr),
       xlab = xlab, ylab = "Linear predictor", main = main)
  polygon(c(grid, rev(grid)), c(upr, rev(lwr)),
          col = adjustcolor("steelblue", alpha.f = 0.25), border = NA)
  lines(grid, sm$f, col = "steelblue", lwd = 2)
  lines(grid, lwr,  col = "steelblue", lwd = 1, lty = 2)
  lines(grid, upr,  col = "steelblue", lwd = 1, lty = 2)
  rug(rug_x, col = "dodgerblue")
}

par(mfrow = c(1, 2))
plot_smooth(age_grid,    sm_age, xlab = "Age",
            main = "Smooth effect of age",        rug_x = age)
plot_smooth(income_grid, sm_inc, xlab = "Log-income (USD)",
            main = "Smooth effect of log-income", rug_x = income)
par(mfrow = c(1, 1))
```

<img src="climate/smooth_effects.png" alt="" width="2400" />

## Country Random Effects

Map the country random effects.

``` r
library(ggplot2)
library(maps)

u_all <- ranef(fit)$country

country_effects <- data.frame(COUNTRY_CODE = names(u_all),
                              effect       = as.numeric(u_all))

world     <- subset(map_data("world"), region != "Antarctica")
world$iso <- iso.alpha(world$region, n = 3)
# iso.alpha() matches by partial name, so "Nigeria" is mapped to Niger (NER)
world$iso[world$region == "Nigeria"] <- "NGA"
world     <- merge(world, country_effects,
                   by.x = "iso", by.y = "COUNTRY_CODE", all.x = TRUE)
world     <- world[order(world$order), ]

ggplot(world, aes(long, lat, group = group, fill = effect)) +
  geom_polygon(color = "gray80", linewidth = 0.15) +
  coord_quickmap() +
  scale_fill_gradient2(low = "#2166ac", mid = "lightyellow", high = "#d6604d",
                       midpoint = 0, na.value = "gray92",
                       name = "Country\neffect") +
  theme_minimal() +
  theme(panel.grid    = element_blank(),
        axis.text     = element_blank(),
        axis.ticks    = element_blank(),
        axis.title    = element_blank(),
        panel.background = element_rect(fill = "#ddeeff", color = NA)) +
  labs(title = "Country random effects on climate policy support")
```

<img src="climate/country_map.png" alt="" width="3200" />

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-main" class="csl-entry">

Aliverti, Emanuele. 2025. “Approximate Bayesian Inference for Cumulative
Probit Regression Models.” *arXiv Preprint arXiv:2511.06967*.

</div>

<div id="ref-gelman:2008" class="csl-entry">

Gelman, Andrew. 2008. “Scaling Regression Inputs by Dividing by Two
Standard Deviations.” *Statistics in Medicine* 27 (15): 2865–73.

</div>

<div id="ref-tisp" class="csl-entry">

Mede, Niels G., and Viktoria Cologna. 2023. *The TISP Dataset*. OSF.
<https://doi.org/10.17605/OSF.IO/5C3QD>.

</div>

</div>
