# Get Simulation Parameters

Get Simulation Parameters

## Usage

``` r
ExtractParameters(sim_object, steps = "All")
```

## Arguments

- sim_object:

  simulation object created with
  [`CreateSimulationObject`](https://fridleylab.github.io/scSpatialSIM/reference/CreateSimulationObject.md)

- steps:

  which parameters to extract from the `SpatSimObj`. Defaults to
  `"All"`.

## Value

a list of S3 class `SimParams` containing parameters stored in the
`sim_object`

## Details

This function returns parameters stored in the simulation object for
`Tissue`, `Holes`, `CellTypes`, or `All`. If no simulation steps have
been run, the defaults are returned. The defaults are overwritten when
new parameters are provided at each step.

## Examples

``` r
# create simulation object
sim_obj = CreateSimulationObject()
#> No `window` specified - defaulting to x (0, 10); y (0, 10)
# extract default parameters for the Tissue simulation step
defs = ExtractParameters(sim_obj, "Tissue")
#>  Tissue has not yet been simulated
```
