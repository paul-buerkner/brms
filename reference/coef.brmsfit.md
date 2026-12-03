# Extract Model Coefficients

Extract model coefficients, which are the sum of population-level
effects and corresponding group-level effects

## Usage

``` r
# S3 method for class 'brmsfit'
coef(object, summary = TRUE, robust = FALSE, probs = c(0.025, 0.975), ...)
```

## Arguments

- object:

  An object of class `brmsfit`.

- summary:

  Should summary statistics be returned instead of the raw values?
  Default is `TRUE`.

- robust:

  If `FALSE` (the default) the mean is used as the measure of central
  tendency and the standard deviation as the measure of variability. If
  `TRUE`, the median and the median absolute deviation (MAD) are applied
  instead. Only used if `summary` is `TRUE`.

- probs:

  The percentiles to be computed by the `quantile` function. Only used
  if `summary` is `TRUE`.

- ...:

  Further arguments passed to
  [`fixef.brmsfit`](https://paulbuerkner.com/brms/reference/fixef.brmsfit.md)
  and
  [`ranef.brmsfit`](https://paulbuerkner.com/brms/reference/ranef.brmsfit.md).

## Value

A list of 3D arrays (one per grouping factor). If `summary` is `TRUE`,
the 1st dimension contains the factor levels, the 2nd dimension contains
the summary statistics (see
[`posterior_summary`](https://paulbuerkner.com/brms/reference/posterior_summary.md)),
and the 3rd dimension contains the group-level effects. If `summary` is
`FALSE`, the 1st dimension contains the posterior draws, the 2nd
dimension contains the factor levels, and the 3rd dimension contains the
group-level effects.

## Examples

``` r
# \dontrun{
fit <- brm(count ~ zAge + zBase * Trt + (1+Trt|visit),
           data = epilepsy, family = gaussian(), chains = 2)
#> Compiling Stan program...
#> Start sampling
#> 
#> SAMPLING FOR MODEL 'anon_model' NOW (CHAIN 1).
#> Chain 1: 
#> Chain 1: Gradient evaluation took 3.9e-05 seconds
#> Chain 1: 1000 transitions using 10 leapfrog steps per transition would take 0.39 seconds.
#> Chain 1: Adjust your expectations accordingly!
#> Chain 1: 
#> Chain 1: 
#> Chain 1: Iteration:    1 / 2000 [  0%]  (Warmup)
#> Chain 1: Iteration:  200 / 2000 [ 10%]  (Warmup)
#> Chain 1: Iteration:  400 / 2000 [ 20%]  (Warmup)
#> Chain 1: Iteration:  600 / 2000 [ 30%]  (Warmup)
#> Chain 1: Iteration:  800 / 2000 [ 40%]  (Warmup)
#> Chain 1: Iteration: 1000 / 2000 [ 50%]  (Warmup)
#> Chain 1: Iteration: 1001 / 2000 [ 50%]  (Sampling)
#> Chain 1: Iteration: 1200 / 2000 [ 60%]  (Sampling)
#> Chain 1: Iteration: 1400 / 2000 [ 70%]  (Sampling)
#> Chain 1: Iteration: 1600 / 2000 [ 80%]  (Sampling)
#> Chain 1: Iteration: 1800 / 2000 [ 90%]  (Sampling)
#> Chain 1: Iteration: 2000 / 2000 [100%]  (Sampling)
#> Chain 1: 
#> Chain 1:  Elapsed Time: 0.345 seconds (Warm-up)
#> Chain 1:                0.208 seconds (Sampling)
#> Chain 1:                0.553 seconds (Total)
#> Chain 1: 
#> 
#> SAMPLING FOR MODEL 'anon_model' NOW (CHAIN 2).
#> Chain 2: 
#> Chain 2: Gradient evaluation took 2.3e-05 seconds
#> Chain 2: 1000 transitions using 10 leapfrog steps per transition would take 0.23 seconds.
#> Chain 2: Adjust your expectations accordingly!
#> Chain 2: 
#> Chain 2: 
#> Chain 2: Iteration:    1 / 2000 [  0%]  (Warmup)
#> Chain 2: Iteration:  200 / 2000 [ 10%]  (Warmup)
#> Chain 2: Iteration:  400 / 2000 [ 20%]  (Warmup)
#> Chain 2: Iteration:  600 / 2000 [ 30%]  (Warmup)
#> Chain 2: Iteration:  800 / 2000 [ 40%]  (Warmup)
#> Chain 2: Iteration: 1000 / 2000 [ 50%]  (Warmup)
#> Chain 2: Iteration: 1001 / 2000 [ 50%]  (Sampling)
#> Chain 2: Iteration: 1200 / 2000 [ 60%]  (Sampling)
#> Chain 2: Iteration: 1400 / 2000 [ 70%]  (Sampling)
#> Chain 2: Iteration: 1600 / 2000 [ 80%]  (Sampling)
#> Chain 2: Iteration: 1800 / 2000 [ 90%]  (Sampling)
#> Chain 2: Iteration: 2000 / 2000 [100%]  (Sampling)
#> Chain 2: 
#> Chain 2:  Elapsed Time: 0.353 seconds (Warm-up)
#> Chain 2:                0.236 seconds (Sampling)
#> Chain 2:                0.589 seconds (Total)
#> Chain 2: 
#> Warning: There were 11 divergent transitions after warmup. See
#> https://mc-stan.org/misc/warnings.html#divergent-transitions-after-warmup
#> to find out why this is a problem and how to eliminate them.
#> Warning: Examine the pairs() plot to diagnose sampling problems
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess
## extract population and group-level coefficients separately
fixef(fit)
#>              Estimate Est.Error       Q2.5     Q97.5
#> Intercept   8.3716279 1.0028999  6.2087230 10.190321
#> zAge        1.6245994 0.5282701  0.5455688  2.643661
#> zBase       7.0501842 0.7572983  5.5616908  8.546452
#> Trt1       -0.5927007 1.2218190 -2.9970946  1.738375
#> zBase:Trt1  4.7618957 1.0195038  2.7144485  6.726039
ranef(fit)
#> $visit
#> , , Intercept
#> 
#>     Estimate Est.Error      Q2.5    Q97.5
#> 1  0.3102856 0.8995246 -1.360894 2.446982
#> 2  0.0801343 0.8601508 -1.725855 2.095115
#> 3  0.1392769 0.8853900 -1.434887 2.171628
#> 4 -0.2047956 0.9154643 -2.204669 1.579486
#> 
#> , , Trt1
#> 
#>      Estimate Est.Error      Q2.5    Q97.5
#> 1  0.17105282  1.122687 -2.020024 2.910870
#> 2  0.22931775  1.122036 -1.707828 2.823479
#> 3  0.06168533  1.037131 -2.217565 2.427720
#> 4 -0.27960752  1.068951 -3.028197 1.664268
#> 
#> 
## extract combined coefficients
coef(fit)
#> $visit
#> , , Intercept
#> 
#>   Estimate Est.Error     Q2.5    Q97.5
#> 1 8.681914 0.9689050 6.678896 10.60484
#> 2 8.451762 0.9640951 6.470299 10.30163
#> 3 8.510905 0.9379206 6.604017 10.36025
#> 4 8.166832 0.9804468 6.061248 10.01828
#> 
#> , , Trt1
#> 
#>     Estimate Est.Error      Q2.5    Q97.5
#> 1 -0.4216479  1.281070 -2.906681 2.291069
#> 2 -0.3633830  1.301537 -2.805155 2.297225
#> 3 -0.5310154  1.272230 -2.980399 2.002401
#> 4 -0.8723083  1.323127 -3.566915 1.683035
#> 
#> , , zAge
#> 
#>   Estimate Est.Error      Q2.5    Q97.5
#> 1 1.624599 0.5282701 0.5455688 2.643661
#> 2 1.624599 0.5282701 0.5455688 2.643661
#> 3 1.624599 0.5282701 0.5455688 2.643661
#> 4 1.624599 0.5282701 0.5455688 2.643661
#> 
#> , , zBase
#> 
#>   Estimate Est.Error     Q2.5    Q97.5
#> 1 7.050184 0.7572983 5.561691 8.546452
#> 2 7.050184 0.7572983 5.561691 8.546452
#> 3 7.050184 0.7572983 5.561691 8.546452
#> 4 7.050184 0.7572983 5.561691 8.546452
#> 
#> , , zBase:Trt1
#> 
#>   Estimate Est.Error     Q2.5    Q97.5
#> 1 4.761896  1.019504 2.714448 6.726039
#> 2 4.761896  1.019504 2.714448 6.726039
#> 3 4.761896  1.019504 2.714448 6.726039
#> 4 4.761896  1.019504 2.714448 6.726039
#> 
#> 
# }
```
