# Draw per-simulation target cell counts

Helper for count-based multitype simulations. Each cell type's
specification is either a fixed non-negative integer count or a list
with `min`, `max`, optional `mean` (default midpoint), and optional
`concentration` (default 4). Bounded counts are drawn from a scaled Beta
distribution with the requested mean and support on `[min, max]`, then
rounded and clamped to the integer bounds. This is useful for
guaranteeing that rare types have enough cells for downstream spatial
statistics.

## Usage

``` r
DrawCellTypeCounts(n_sims, specs, total_cells = NULL, seed = NULL)
```

## Arguments

- n_sims:

  Number of simulations (rows of the returned matrix).

- specs:

  A list of K count specifications (see Details).

- total_cells:

  Optional total cell target per simulation; can be a scalar or
  length-`n_sims` vector. When supplied, it is checked against each row
  sum and stored as an attribute.

- seed:

  Optional integer seed.

## Value

An `n_sims x K` integer matrix of target foreground counts, with columns
named from `specs` when names are available. Pass it to
[`GenerateCellTypes`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md)`(counts = ..., n_cells = ...)`
to enforce exact foreground counts.

## Examples

``` r
counts <- DrawCellTypeCounts(5,
  list(Tumor = 900, Immune = list(min = 3, max = 10, mean = 8)),
  total_cells = 1000, seed = 1)
counts
#>       Tumor Immune
#> Sim_1   900      9
#> Sim_2   900      8
#> Sim_3   900      9
#> Sim_4   900      7
#> Sim_5   900      9
#> attr(,"total_cells")
#> [1] 1000 1000 1000 1000 1000
```
