# plot function for SpatSimObj

plot function for SpatSimObj

## Usage

``` r
# S3 method for class 'SpatSimObj'
plot(x, ..., nrow = NULL, ncol = NULL, which = NULL, what = "Patterns")
```

## Arguments

- x:

  of class `SpatSimObj`

- ...:

  additional arguments (currently unused; kept for S3 compatibility)

- nrow, ncol:

  Optional number of rows and columns when plotting multiple patterns;
  passed to
  [`ggpubr::ggarrange`](https://rpkgs.datanovia.com/ggpubr/reference/ggarrange.html).

- which:

  Integer index or indices of patterns to plot; defaults to all
  patterns.

- what:

  Currently only `"Patterns"` is supported.

## Value

basic x-y ggplot object
