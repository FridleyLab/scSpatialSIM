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

- Fixed edge-correction alias handling for `isot`/`isotropic`,
  `trans`/`translate`, `none`, and `best` in spatial statistics and
  parameter estimation.
- Fixed independent-mode zero-`sigma` handling and post-label hard-core
  thinning.
- Added an online-only Vectra workflow article and a CRAN-compatible
  test suite.
- Updated copyright and maintainer metadata, and corrected `sf` usage in
  the cell-attributes vignette.
