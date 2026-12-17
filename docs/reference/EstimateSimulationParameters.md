# Estimate multitype simulation parameters from observed data

Fits univariate clustering strength (`sigma`), cluster scale (`phi`),
and pairwise shifts of the M-LGCP engine to an observed marked point
pattern. The default statistic is the pair correlation function
(`"pcf"`), which had the best combined parameter recovery in staging.
`"K"` and `"L"` are also available. Pairs where one type is not
univariately clustered use hotspot-exclusion detection from L(r).

## Usage

``` r
EstimateSimulationParameters(
  data,
  foreground_types = NULL,
  background_label = "Background",
  win = NULL,
  r_max = NULL,
  n_r = 40,
  sig_threshold = 0.2,
  rho_threshold = 0.12,
  stat = c("pcf", "K", "L"),
  correction = "trans",
  use_cpp = TRUE,
  extra_scales = NULL,
  extra_loading_bounds = c(-2.5, 2.5)
)
```

## Arguments

- data:

  A `ppp` or data.frame with `x`, `y`, and `cell_type`.

- foreground_types:

  Cell types to model. Defaults to all marks except `background_label`.

- background_label:

  Label of the background class.

- win:

  Optional `owin` for a data.frame input.

- r_max:

  Maximum radius. Defaults to 20 percent of the smaller window side.

- n_r:

  Number of radii.

- sig_threshold:

  Minimum estimated sigma to treat a type as clustered.

- rho_threshold:

  Minimum absolute correlation to keep a pairwise shift.

- stat:

  Statistic used for fitting: `"pcf"` (default), `"K"`, or `"L"`.

- correction:

  Edge correction passed to spatstat; aliases such as `"isot"` and
  `"best"` are supported.

- use_cpp:

  Logical; use compiled L-curve quadrature when available.

- extra_scales:

  Optional numeric vector of user-chosen Gaussian correlation scales (in
  window units) for multi-scale covariance factors. When supplied, one
  rank-one `extra_factors` loading vector per scale is estimated jointly
  with `sigma` and `phi`, keeping the base correlation matrix `R` fixed
  at the base-model estimate. The selected `stat` is fitted across all
  unique univariate and bivariate curves, each normalized by its
  observed RMS. Scales are not automatically chosen and duplicate scales
  are not allowed. Loadings for types estimated with `sigma = 0` are
  held at zero, and exclusive-label hotspot pairs (one flat type and one
  clustered type with nonzero base correlation) are excluded from the
  loading fit because they have no analytic Gaussian-Cox target.

- extra_loading_bounds:

  Length-2 finite numeric vector giving the lower and upper bounds for
  each estimated loading. Defaults to `c(-2.5, 2.5)`.

## Value

A list with estimated `lambda` (rounded to 4 significant digits),
`abundances`, `univar_strength`, `cluster_scale`, `shift_mat`, `R`,
`cell_names`, `extra_factors` (`NULL` unless `extra_scales` is
supplied), `min_dist` (observed minimum nearest-neighbour distance among
all cells, or `NA` when fewer than two cells are present), empirical
statistics, and the method used. `min_dist` is returned for the user to
apply explicitly to
[`GenerateCellTypes()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md);
it is not applied automatically. In `empirical_stats`, theoretical
L/K/pcf values are `NA` for exclusive-label hotspot pairs, whose target
is not represented by the analytic Gaussian-Cox curves.
