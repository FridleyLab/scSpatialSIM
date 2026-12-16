# Changelog

## scSpatialSIM 0.2.0

### Breaking changes

- Renamed the multitype API to the generic cell-type API:
  [`GenerateCellTypes()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md),
  [`GenerateCellTypeCores()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypeCores.md),
  [`DrawCellTypeCounts()`](https://fridleylab.github.io/scSpatialSIM/reference/DrawCellTypeCounts.md),
  and the `CellTypes` slot. The old `GenerateMultitypePattern()`,
  `GenerateMultitypeCores()`, `DrawMultitypeCounts()`, and `Multitype`
  slot are removed.

### New features

- Added `label_mode = "independent"` for non-exclusive marked
  superpositions, fixed counts and exact `n_cells`, hard-core `min_dist`
  thinning, and multi-core cropping.
- Added
  [`CalculateSpatialStats()`](https://fridleylab.github.io/scSpatialSIM/reference/CalculateSpatialStats.md)
  with theoretical and exact permutation-free references for K, L, and
  G, and expanded the Shiny explorer
  ([`CellTypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/CellTypeApp.md)
  /
  [`RunCellTypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/RunCellTypeApp.md)).
- Added `extra_factors` for user-specified multi-scale covariance
  components, with matching theoretical L/K/pcf curves and optional
  estimation of rank-one loadings at fixed scales via
  `EstimateSimulationParameters(extra_scales = ...)`. The estimator also
  returns the observed `min_dist`, which users can apply explicitly.

### Bug fixes and documentation

- Corrected `shift_mat` and `extra_shift_mat` documentation: negative
  values (including `-1`) are independence, `0` is strongest
  colocalization, `0.5` is independence, and `1` is strongest
  segregation.
- [`CalculateSpatialStats()`](https://fridleylab.github.io/scSpatialSIM/reference/CalculateSpatialStats.md)
  now returns `NA` theoretical L/K/pcf values for exclusive-label
  hotspot pairs (one `sigma = 0` type with nonzero cross-shift), whose
  simulation rule is outside the analytic Gaussian-Cox model. Exact K/L
  requests now report `reference_used = "theoretical"` when the exact
  reference cannot be computed instead of claiming it was used.
- [`EstimateSimulationParameters()`](https://fridleylab.github.io/scSpatialSIM/reference/EstimateSimulationParameters.md)
  now uses the requested edge correction in its returned
  `empirical_stats`, validates absent foreground types, normalizes fully
  classified abundances to sum to 1, and keeps zero-`sigma` loadings at
  zero.
  [`GenerateCellTypes()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md)
  automatically uses independent labels when the requested abundances
  sum to 1 and `label_mode` was not supplied.
- `GenerateSpatialPattern(overwrite = TRUE)` now clears downstream
  tissue, holes, cell types, and `Spatial Files`;
  [`UpdateSimulationWindow()`](https://fridleylab.github.io/scSpatialSIM/reference/UpdateSimulationWindow.md)
  rejects objects that already contain generated spatial content.
  Default [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a
  `SpatSimObj` now works, gridded patterns respect circular windows,
  invalid `stats` arguments error, and
  [`CreateSpatialList()`](https://fridleylab.github.io/scSpatialSIM/reference/CreateSpatialList.md)
  reports empty `Spatial Files` cleanly.
- Fixed `CreateSpatialList(multihit_action = "random")` for cells
  positive for more than two types.
- Fixed edge-correction alias handling for `isot`/`isotropic`,
  `trans`/`translate`, `none`, and `best` in spatial statistics and
  parameter estimation.
- Fixed independent-mode zero-`sigma` handling and post-label hard-core
  thinning.
- Fixed overwrite/default-parameter handling:
  `GenerateSpatialPattern(overwrite = TRUE)` resets valid default
  `CellTypes` parameters,
  [`GenerateCellTypes()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md)
  safely handles empty stored parameters, and overwrite checks also
  guard downstream content created from `base_pts`.
- Propagated `label_mode` into app and
  [`PlotSimulation()`](https://fridleylab.github.io/scSpatialSIM/reference/PlotSimulation.md)
  theoretical targets, stored `R` in `CellTypes` parameters, corrected
  the simulation count in
  [`summary()`](https://rdrr.io/r/base/summary.html) when
  `store_grids = FALSE`, and made K/G plot curves use the documented
  theoretical residual.
- [`ExtractParameters()`](https://fridleylab.github.io/scSpatialSIM/reference/ExtractParameters.md)
  and
  [`CalculateDensity()`](https://fridleylab.github.io/scSpatialSIM/reference/CalculateDensity.md)
  now default to `steps = "All"`; invalid windows error cleanly, and
  unknown
  [`PlotSimulation()`](https://fridleylab.github.io/scSpatialSIM/reference/PlotSimulation.md)
  types report a clear error.
- Added an online-only Vectra workflow article and a CRAN-compatible
  test suite.
- Updated copyright and maintainer metadata, and corrected `sf` usage in
  the cell-attributes vignette.
