# Counts, Cores, and Experimental Multi-Scale Features

## One engine for univariate and multitype simulations

The multitype engine also handles a single cell type (`K = 1`). There is
no separate kernel-based path for univariate simulations: use
`CreateSimulationObject(cell_types = 1)` and pass length-1 `abundances`,
`univar_strength`, `cluster_scale`, and `cell_names`. Univariate
clustering is controlled by `univar_strength` (clustering strength) and
`cluster_scale` (cluster size/scale).

``` r

set.seed(1)
win <- spatstat.geom::owin(c(0, 10), c(0, 10))
uni <- CreateSimulationObject(sims = 2, cell_types = 1, window = win)
uni <- GenerateCellTypes(uni, n_cells = 300, abundances = 0.2,
  univar_strength = 1.2, cluster_scale = 0.65, cell_names = "Tumor",
  n_grid = 64, seed = 1)
head(uni@`Spatial Files`[[1]])
#>          x         y  cell_type Cell 1 Probability Cell 1 Assignment Tumor
#> 1 2.655087 6.7371223      Tumor         0.29418047          Positive     1
#> 2 3.721239 0.9485786 Background         0.23675491          Negative     0
#> 3 5.728534 4.9259612 Background         0.30237076          Negative     0
#> 4 9.082078 4.6155184 Background         0.03933762          Negative     0
#> 5 2.016819 3.7521653      Tumor         1.00000000          Positive     1
#> 6 8.983897 9.9109922 Background         0.02543314          Negative     0
```

## Specifying cells by intensity or exact total count

The backend always simulates a Poisson point process from `lambda`
(intensity per unit area). At the user-facing level, provide either
`lambda` or `n_cells` (exact total number of base cells). If no patterns
exist yet, `n_cells` is generated directly; the window can be any
`owin`, including a circular TMA-like core. For example, a circle of
diameter 1 has area `pi * 0.5^2`:

``` r

core_win <- spatstat.geom::disc(radius = 0.5, centre = c(0, 0))
core <- CreateSimulationObject(sims = 2, cell_types = 2, window = core_win)
core <- GenerateCellTypes(core, n_cells = 200,
  abundances = c(0.15, 0.05), univar_strength = c(1.2, 0),
  cluster_scale = c(0.1, 0.1), shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
  cell_names = c("Tumor", "Immune"), n_grid = 64, seed = 1)
sapply(core@`Spatial Files`, nrow)
#> [1] 200 200
```

Alternatively, give `lambda` explicitly when working with an existing
point pattern: `GenerateSpatialPattern(sim, lambda = 30)` fixes the base
pattern, and multitype labels are assigned on those points.

## Exact counts and bounded count distributions

`counts` sets exact foreground counts. It can be a length-K vector
(reused for all simulations) or a `Sims x K` matrix. Remaining cells
become Background; if you omit `n_cells` when there are no existing base
points, the total cells equal the row sums and there is no Background.
[`DrawCellTypeCounts()`](https://fridleylab.github.io/scSpatialSIM/reference/DrawCellTypeCounts.md)
draws bounded integer targets, e.g. a rare type averaging 8 cells with a
minimum of 3 and a maximum of 10. This is useful before benchmarking,
because spatial statistics have minimum point-count requirements.

``` r

count_targets <- DrawCellTypeCounts(3,
  list(Tumor = 50, Immune = list(min = 3, max = 10, mean = 8)),
  total_cells = 200, seed = 2)
count_targets
#>       Tumor Immune
#> Sim_1    50      9
#> Sim_2    50      8
#> Sim_3    50     10
#> attr(,"total_cells")
#> [1] 200 200 200
by_count <- CreateSimulationObject(sims = 3, cell_types = 2, window = win)
by_count <- GenerateCellTypes(by_count, counts = count_targets,
  univar_strength = c(1.2, 0), cluster_scale = c(0.65, 0.65),
  cell_names = c("Tumor", "Immune"),
  shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2), n_grid = 64, seed = 2)
lapply(by_count@`Spatial Files`, function(d) table(d$cell_type))
#> [[1]]
#> 
#> Background     Immune      Tumor 
#>        141          9         50 
#> 
#> [[2]]
#> 
#> Background     Immune      Tumor 
#>        142          8         50 
#> 
#> [[3]]
#> 
#> Background     Immune      Tumor 
#>        140         10         50
```

## Cropping a larger field into cores

[`GenerateCellTypeCores()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypeCores.md)
takes a simulated larger field and extracts core samples. The parent
field carries large-scale heterogeneity; cores are cropped and
translated to a common local window. This is the recommended way to
study core-to-core heterogeneity from a larger tissue field. Cores from
one parent are not independent Monte Carlo replicates, because they
share the parent field.

``` r

large_win <- spatstat.geom::owin(c(0, 20), c(0, 20))
large <- CreateSimulationObject(sims = 1, cell_types = 2, window = large_win)
large <- GenerateCellTypes(large, n_cells = 1500,
  abundances = c(0.15, 0.05), univar_strength = c(1.2, 0),
  cluster_scale = c(1, 1), shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
  cell_names = c("Tumor", "Immune"), n_grid = 64, seed = 3)
cores <- GenerateCellTypeCores(large, core_size = 5, n_cores = 4, seed = 4)
cores@CellTypes@Diagnostics$cores
#>   core source_sim  center_x  center_y n_points
#> 1    1          1 11.287005  2.634187       81
#> 2    2          1 13.366088 16.091382      109
#> 3    3          1 16.735603  3.597167       88
#> 4    4          1  4.000803 16.811032      113
```

`core_size` is the side length for `shape = "square"` or the diameter
for `shape = "circle"`. Tissue, hole, probability, and assignment
columns are retained from the parent; tissue/hole kernels are not
recomputed for the cores.

## Experimental extensions

### Independent-Cox (non-exclusive) mode

`label_mode = "independent"` combines correlated Cox fields as a
non-exclusive marked superposition. It has no Background competition and
no label-saturation/capping. The name describes the labeling (no
competition), not statistical independence: types can be associated
through `shift_mat` or `extra_factors` (or the legacy `extra_shift_mat`)
whenever both have `univar_strength > 0`. A type with
`univar_strength = 0` has flat intensity and is homogeneous; the
hotspot-exclusion rule is not applied in this mode. It requires a fresh
object (no existing Patterns/Spatial Files) and does not accept
`n_cells`, `counts`, or `base_pts`. `abundances` may sum to one when
there is no Background.

``` r

ind <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
ind <- GenerateCellTypes(ind, abundances = c(0.6, 0.4),
  univar_strength = c(1.2, 0.8), cluster_scale = c(0.65, 0.65),
  shift_mat = matrix(c(0, 0.2, 0.2, 0), 2, 2),
  cell_names = c("A", "B"), n_grid = 64, seed = 5,
  label_mode = "independent")
prop.table(table(ind@`Spatial Files`[[1]]$cell_type))
#> 
#>         A         B 
#> 0.6053537 0.3946463
```

### Hard-core inhibition (`min_dist`)

`min_dist` applies a sequential hard-core thinning so no two accepted
cells are closer than that distance. In exclusive mode base points are
thinned before labels; in independent mode labeled cells are thinned
after the marked superposition is drawn, which avoids starving counts by
thinning oversampled candidates first. This is an approximation to a
minimum nuclear exclusion distance; it reduces realized cell count
relative to `lambda` or `n_cells`, and the Gaussian-Cox analytic L/K
curves do not include the hard-core exclusion.

``` r

hc <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
hc <- GenerateCellTypes(hc, n_cells = 300, abundances = c(0.1, 0.05),
  univar_strength = c(1.2, 0), cluster_scale = c(0.65, 0.65),
  shift_mat = matrix(c(0, -1, -1, 0), 2, 2),
  cell_names = c("A", "B"), n_grid = 64, seed = 6, min_dist = 0.5)
min(stats::dist(hc@`Spatial Files`[[1]][, c("x", "y")]))
#> [1] 0.5014827
```

### User-specified multi-scale covariance (`extra_factors`)

`extra_factors` adds any number of user-chosen covariance components at
different spatial scales. Each component is a list with a positive
`scale` and either a length-K `loading` vector or a K x K symmetric
positive-semidefinite `covariance` matrix. A rank-one loading with
opposite signs gives short-range segregation; a positive loading gives
attraction. The covariance matrices are added to the base M-LGCP
covariance and the fields are standardised deterministically by the
total variance, so changing the number or scales of components does not
silently reweight the simulation by a per-realisation rescale. The
scales are Gaussian correlation lengths in window units, not hard
interaction radii; keep `n_grid` fine enough for the smallest scale.

``` r

ms_win <- spatstat.geom::owin(c(0, 20), c(0, 20))
ms <- CreateSimulationObject(sims = 1, cell_types = 2, window = ms_win)
ms <- GenerateCellTypes(ms, n_cells = 4000, abundances = c(0.2, 0.1),
  univar_strength = c(1.2, 1.2), cluster_scale = c(1.5, 1.5),
  shift_mat = matrix(c(0, 0.4, 0.4, 0), 2, 2),
  extra_factors = list(
    list(scale = 0.5, loading = c(-1, 1)),
    list(scale = 2, loading = c(0.5, 0.5))
  ),
  cell_names = c("Type_1", "Type_2"), n_grid = 96, seed = 7)
stats <- CalculateSpatialStats(ms@`Spatial Files`[[1]], stats = "L",
  cell_names = c("Type_1", "Type_2"), win = ms@Window, r_max = 3, n_r = 8)
stats[stats$kind == "Bivariate", c("r", "value")]
#>            r     value
#> 9  0.0000000 0.0000000
#> 10 0.4285714 0.3678112
#> 11 0.8571429 0.7803271
#> 12 1.2857143 1.2713440
#> 13 1.7142857 1.7610382
#> 14 2.1428571 2.2416806
#> 15 2.5714286 2.7078215
#> 16 3.0000000 3.1530174
```

More scales and full matrices are more flexible but harder to identify
from a single core; this interface is intended for simulation or
carefully constrained fitting.
`CalculateSpatialStats(..., params = ...)` uses the same covariance
components for the theoretical L/K/pcf curves when `params` includes
`extra_factors` and the base correlation matrix `R`.

### Legacy pair-specific extra scale (`extra_shift_mat`)

`extra_shift_mat` and `extra_scale` add an independent interaction
component at a second spatial scale. This is the original prototype and
is retained for backward compatibility; prefer `extra_factors`, which
guarantees a PSD covariance, uses deterministic total-variance
standardisation, and supports several scales. The legacy analytical
curves use an approximate variance standardisation. In the example
below, the base shift is weakly attractive (0.4) while the extra
component is strongly segregating (1) at the smaller scale 0.5.

``` r

ms_win <- spatstat.geom::owin(c(0, 20), c(0, 20))
ms <- CreateSimulationObject(sims = 1, cell_types = 2, window = ms_win)
ms <- GenerateCellTypes(ms, n_cells = 4000, abundances = c(0.2, 0.1),
  univar_strength = c(1.2, 1.2), cluster_scale = c(1.5, 1.5),
  shift_mat = matrix(c(0, 0.4, 0.4, 0), 2, 2),
  extra_shift_mat = matrix(c(0, 1, 1, 0), 2, 2), extra_scale = 0.5,
  cell_names = c("Type_1", "Type_2"), n_grid = 64, seed = 7)
stats <- CalculateSpatialStats(ms@`Spatial Files`[[1]], stats = "L",
  cell_names = c("Type_1", "Type_2"), win = ms@Window, r_max = 3, n_r = 8)
stats[stats$kind == "Bivariate", c("r", "value")]
#>            r     value
#> 9  0.0000000 0.0000000
#> 10 0.4285714 0.3586007
#> 11 0.8571429 0.7979068
#> 12 1.2857143 1.2801261
#> 13 1.7142857 1.7588253
#> 14 2.1428571 2.2222498
#> 15 2.5714286 2.6568450
#> 16 3.0000000 3.0730167
```

## Reproducibility

Passing the same `seed` to
[`GenerateCellTypes()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md),
`simulate_multitype_cells()`,
[`GenerateCellTypeCores()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypeCores.md),
or
[`DrawCellTypeCounts()`](https://fridleylab.github.io/scSpatialSIM/reference/DrawCellTypeCounts.md)
produces the same result within a session. With no `seed`, the functions
use the current R RNG state; call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before the pipeline
for a fully reproducible workflow. The multitype engine sets the seed it
is given per simulation; columns and row order are deterministic for a
fixed seed and input.

``` r

a <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
b <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
a <- GenerateCellTypes(a, n_cells = 200, abundances = c(0.15, 0.05),
  univar_strength = c(1.2, 0), cluster_scale = c(0.65, 0.65),
  cell_names = c("A", "B"), shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
  n_grid = 64, seed = 8)
b <- GenerateCellTypes(b, n_cells = 200, abundances = c(0.15, 0.05),
  univar_strength = c(1.2, 0), cluster_scale = c(0.65, 0.65),
  cell_names = c("A", "B"), shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
  n_grid = 64, seed = 8)
identical(a@`Spatial Files`, b@`Spatial Files`)
#> [1] TRUE
```

## Notes and limitations

- Independent-Cox mode uses an upper-bound candidate Poisson process;
  with very large `univar_strength` the upper bound can make candidate
  generation expensive.
- Hard-core thinning lowers the realized number of cells; resist the
  temptation to treat `n_cells` as exact when `min_dist` is used.
- `EstimateSimulationParameters(extra_scales = ...)` can estimate one
  rank-one loading vector per user-chosen scale, keeping the base `R`
  fixed and returning `extra_factors` and `R` for direct use in
  simulation and theoretical curves. Estimating several scales jointly
  from a single core is still a difficult, in-sample problem. The
  observed minimum nearest-neighbour distance is also returned as
  `min_dist`; applying it is opt-in through
  [`GenerateCellTypes()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md).
- Multiple cores from one parent share the parent field and therefore
  estimate heterogeneity but are not independent replicates for Monte
  Carlo error.
