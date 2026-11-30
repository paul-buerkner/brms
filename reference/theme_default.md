# Default bayesplot Theme for ggplot2 Graphics

This theme is imported from the bayesplot package. See
[`theme_default`](https://mc-stan.org/bayesplot/reference/theme_default.html)
for a complete documentation.

## Usage

``` r
theme_default(
  base_size = getOption("bayesplot.base_size", 12),
  base_family = getOption("bayesplot.base_family", "serif")
)
```

## Arguments

- base_size:

  base font size

- base_family:

  base font family

## Value

A `theme` object used in ggplot2 graphics.
