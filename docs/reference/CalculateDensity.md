# Compute Simulation Heatmaps

Computes kernel-density probability heatmaps for the tissue and hole
components of a `SpatSimObj`. CellTypes probability grids are produced
directly by
[`GenerateCellTypes`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md)
when `store_grids = TRUE`.

## Usage

``` r
CalculateDensity(
  sim_object,
  steps = "All",
  which = "all",
  step_size = 1,
  cores = 1
)
```

## Arguments

- sim_object:

  object created with `CreateSimulationObject`

- steps:

  which simulation steps to compute heatmaps for (Tissue, Holes, or
  All). Defaults to `"All"`.

- which:

  which simulation to compute it for

- step_size:

  resolution of heatmap

- cores:

  number of cpu cores

## Value

a new `SpatSimObj` with probability densities calculated
