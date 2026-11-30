viord: Trust in Science Case Study
================
Emanuele Aliverti

Load the package.

``` r
library(viord)
```

## Data Loading

Load the TISP data (Mede and Cologna 2023), from a local cache if
available.

## Response Variable: Trust in Scientists

List the trust-in-scientists items and their missing values.

``` r
items <- grep("^TRUST_SCI_", names(dd), value = TRUE)
items
```

    ##  [1] "TRUST_SCI_expert"     "TRUST_SCI_honest"     "TRUST_SCI_concerned" 
    ##  [4] "TRUST_SCI_open"       "TRUST_SCI_intellig"   "TRUST_SCI_ethical"   
    ##  [7] "TRUST_SCI_improve"    "TRUST_SCI_trans"      "TRUST_SCI_qualified" 
    ## [10] "TRUST_SCI_sincere"    "TRUST_SCI_otherint"   "TRUST_SCI_otherviews"

``` r
colSums(is.na(dd[, items]))
```

    ##     TRUST_SCI_expert     TRUST_SCI_honest  TRUST_SCI_concerned 
    ##                   28                   33                   33 
    ##       TRUST_SCI_open   TRUST_SCI_intellig    TRUST_SCI_ethical 
    ##                   36                   32                   29 
    ##    TRUST_SCI_improve      TRUST_SCI_trans  TRUST_SCI_qualified 
    ##                   33                   29                   34 
    ##    TRUST_SCI_sincere   TRUST_SCI_otherint TRUST_SCI_otherviews 
    ##                   34                   46                   45

Check unidimensionality: eigenvalues and Cronbach’s alpha.

``` r
R <- cor(dd[, items], use = "pairwise.complete.obs")
round(eigen(R, only.values = TRUE)$values[1:4], 2)
```

    ## [1] 6.69 0.98 0.59 0.55

``` r
cronbach <- function(x) {
  x <- x[complete.cases(x), ]
  k <- ncol(x)
  k / (k - 1) * (1 - sum(apply(x, 2, var)) / var(rowSums(x)))
}
round(cronbach(dd[, items]), 3)
```

    ## [1] 0.927

Build the trust score as the mean of the twelve items.

``` r
dd$trust_sci <- rowMeans(dd[, items])
summary(dd$trust_sci)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.     NAs 
    ##   1.000   3.167   3.667   3.631   4.083   5.000     169

``` r
hist(dd$trust_sci, breaks = 48, main = "Trust-in-scientists score",
     xlab = "Mean of the 12 items", col = "gray80", border = "white")
```

![](trust_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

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
colSums(is.na(dd[, c(vars_keep, "trust_sci")]))
```

    ##            DEM_AGE DEM_INCOME_USD_log       COUNTRY_CODE    DEM_GENDER_male 
    ##                  0               5073                  0                  0 
    ##            DEM_EDU      DEM_POL_right      DEM_RELIGIOUS      DEM_RESIDENCE 
    ##                  0              15327                242                  0 
    ##          trust_sci 
    ##                169

``` r
df <- na.omit(dd[, c(vars_keep, "trust_sci")])
c(n = nrow(df), countries = length(unique(df$COUNTRY_CODE)))
```

    ##         n countries 
    ##     50833        68

Cut the score at its quintiles into `K = 5` ordered categories.

``` r
K  <- 5
br <- quantile(df$trust_sci, probs = seq(0, 1, length.out = K + 1))
df$Yt <- cut(df$trust_sci, breaks = br, include.lowest = TRUE,
             ordered_result = TRUE)
table(df$Yt)
```

    ## 
    ##    [1,3.17] (3.17,3.58] (3.58,3.92] (3.92,4.25]    (4.25,5] 
    ##       11367       10963       10396        8965        9142

## Nonlinear Effects via Penalized Splines

Build penalized spline bases for age and log-income in mixed-model form.

``` r
library(mgcv)

age    <- df$DEM_AGE
income <- df$DEM_INCOME_USD_log

std <- function(x, ref = x) (x - mean(ref)) / sd(ref)
age_s    <- std(age)
income_s <- std(income)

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

Bn_age <- eval_smooth(S_age, std(age_grid,    age))
Bn_inc <- eval_smooth(S_inc, std(income_grid, income))
```

## Fixed-Effects Design Matrix

Build the fixed-effects design matrix.

``` r
X_other <- model.matrix(~ DEM_GENDER_male + DEM_EDU + DEM_POL_right +
                           DEM_RELIGIOUS + DEM_RESIDENCE,
                         data = df)[, -1]

X <- cbind(age_lin = B_age$Xf, inc_lin = B_inc$Xf, X_other)
colnames(X)[1:2] <- c("age_lin", "inc_lin")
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

Run the model with `PMF_mixed` and save the fit.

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
                                       maxit_outer = 500))
saveRDS(fit, "trust_fit.rds")

summary(fit)
```

    ## 
    ## Summary of VI Ordinal Model
    ## Inference algorithm: PMF_mixed 
    ## 
    ## Posterior estimates:
    ##                 Estimate Std. Error
    ## age_lin          0.1476   0.0974   
    ## inc_lin          0.0059   0.1712   
    ## DEM_GENDER_male -0.0532   0.0095   
    ## DEM_EDU          0.0838   0.0080   
    ## DEM_POL_right   -0.0308   0.0046   
    ## DEM_RELIGIOUS    0.0666   0.0039   
    ## DEM_RESIDENCE    0.0935   0.0113   
    ## 
    ## Threshold parameters (cutpoints):
    ##          Estimate
    ## alpha[1] -0.4027 
    ## alpha[2]  0.2436 
    ## alpha[3]  0.8095 
    ## alpha[4]  1.4109 
    ## 
    ## Random-effect variance posterior:
    ##                   a       b       Mean    E[1/sigma2]
    ## sigma_u2[age]      7.0000  1.2904  0.2151  5.4245    
    ## sigma_u2[income]   7.0000 27.0011  4.5002  0.2592    
    ## sigma_u2[country] 34.5000  5.0555  0.1509  6.8243    
    ## 
    ## Converged in 2 iterations. Approx. log marginal likelihood: -78360

## Smooth Effects of Age and Log-Income

Compute and plot the smooth effects with 95% credible intervals.

``` r
m_all <- fit$est$m_joint
S_all <- fit$est$S_joint

# Posterior mean and pointwise sd of a centred smooth, given the positions
# of its coefficients in the joint vector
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

<img src="trust_smooth_effects.png" alt="" width="2400" />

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
  labs(title = "Country random effects on trust in scientists")
```

<img src="trust_country_map.png" alt="" width="3200" />

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-main" class="csl-entry">

Aliverti, Emanuele. 2025. “Approximate Bayesian Inference for Cumulative
Probit Regression Models.” *arXiv Preprint arXiv:2511.06967*.

</div>

<div id="ref-tisp" class="csl-entry">

Mede, Niels G., and Viktoria Cologna. 2023. *The TISP Dataset*. OSF.
<https://doi.org/10.17605/OSF.IO/5C3QD>.

</div>

</div>
