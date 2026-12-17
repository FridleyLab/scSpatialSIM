# Plot Simulation

Plot different aspects of a SpatSimObj, including multitype cell maps,
probability heatmaps, and K/G/L diagnostic curves.

## Usage

``` r
PlotSimulation(
  sim_object,
  nrow = 1,
  ncol = 1,
  which = 1,
  what = "tissue heatmap",
  theoretical = FALSE,
  r_max = NULL,
  n_r = 50
)
```

## Arguments

- sim_object:

  A `SpatSimObj`

- nrow:

  Number of rows of plots (only applicable when more than one plot is
  made)

- ncol:

  Number of columns of plots (only applicable when more than one plot is
  made)

- which:

  Index of the elements of the SpatSimObj to be plotted

- what:

  What to plot: "tissue heatmap", "hole heatmap", "tissue points", "hole
  points", "tissue hole points", "whole core", "multitype points",
  "multitype heatmap", "K curves", "G curves", or "L curves".

- theoretical:

  Logical; retained for backward compatibility.

- r_max:

  Optional maximum radius for K/G/L curves.

- n_r:

  Number of radii for K/G/L curves.

## Value

A plot or a grid of plots, depending on the input arguments

## Details

For multitype plots, `which` selects the simulation and the `CellTypes`
slot must have been populated by
[`GenerateCellTypes`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md).
For `whole core`, a single spatial file can be plotted at a time.

## Examples

``` r
sim_object <- CreateSimulationObject(sims = 2, cell_types = 1)
#> No `window` specified - defaulting to x (0, 10); y (0, 10)
sim_object = GenerateSpatialPattern(sim_object)
sim_object = GenerateTissue(sim_object, density_heatmap = TRUE, step_size = 1, cores = 1)
#> Computing density heatmap
#> Computing tissue probability
PlotSimulation(sim_object, which = 1, what = "tissue heatmap")
```
