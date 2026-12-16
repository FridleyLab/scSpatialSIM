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
  use_cpp = TRUE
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

## Value

A list with estimated `lambda` (rounded to 4 significant digits),
`abundances`, `univar_strength`, `cluster_scale`, `shift_mat`,
`cell_names`, empirical statistics, and the method used.
