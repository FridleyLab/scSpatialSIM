# Crop a simulated multitype field into core samples

Takes a `SpatSimObj` containing a larger simulated field (from
[`GenerateCellTypes`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md))
and extracts one or more core samples, returning a new `SpatSimObj`
whose simulations are the cores in a common local window. This models
core-to-core heterogeneity caused by sampling a larger tissue field and
avoids re-simulating each core from scratch.

## Usage

``` r
GenerateCellTypeCores(
  sim_object,
  core_size,
  n_cores = 1L,
  shape = c("square", "circle"),
  seed = NULL,
  non_overlap = TRUE,
  max_attempts = 1000L
)
```

## Arguments

- sim_object:

  A `SpatSimObj` with multitype assignments in `Spatial Files` (run
  [`GenerateCellTypes()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md)
  first).

- core_size:

  Side length for square cores or diameter for circular cores, in the
  units of the parent window.

- n_cores:

  Number of cores to extract. Defaults to 1.

- shape:

  Core shape: `"square"` or `"circle"`.

- seed:

  Optional integer seed for reproducible core placement.

- non_overlap:

  Logical; try to place cores without overlap within the same parent
  simulation. Falls back to allowing overlap with a warning if placement
  fails.

- max_attempts:

  Maximum placement attempts per core.

## Value

A new `SpatSimObj` with `Sims = n_cores`; each element of
`Spatial Files` is a core in local coordinates. Core metadata is stored
in `CellTypes@Diagnostics$cores`. Per-point columns from the parent
(tissue, holes, probabilities, assignments) are retained.

## Details

Cores are centered uniformly at random inside the parent window subject
to the full core fitting inside it. Parent simulations are cycled by
core index. Points are selected by the core shape and translated to a
common local window with lower-left corner (0, 0). The parent latent
fields are not re-simulated, so cores from the same parent share its
large-scale field structure; if parent simulations come from independent
seeds they are independent. Multiple cores from one parent are not
independent replicates for Monte Carlo error.

## Examples

``` r
win <- spatstat.geom::owin(c(0, 20), c(0, 20))
sim <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
sim <- GenerateCellTypes(sim, n_cells = 2000,
  abundances = c(0.15, 0.05), univar_strength = c(1.0, 0),
  cluster_scale = c(1, 1), shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
  cell_names = c("Tumor", "Immune"), n_grid = 64, seed = 1)
cores <- GenerateCellTypeCores(sim, core_size = 5, n_cores = 2, seed = 2)
summary(cores)
#> Spatial Simulation object for 2 simulated images. Currently, there are:
#>  Window: x (0,5); y (0,5)
#>  2 spatial point patterns
#>  0 tissue kernels
#>  0 hole kernels
#>  2 multitype simulations for 2 cell types
#>  Realized abundances (mean): Background=0.783, Tumor=0.156, Immune=0.061 
#>  Mean capping fraction: 0.005 
```
