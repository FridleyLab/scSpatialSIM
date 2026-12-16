# Update the simulation window in a SpatSimObj

This function updates the simulation window of a `SpatSimObj` by
replacing the existing window with a new one.

## Usage

``` r
UpdateSimulationWindow(sim_object, window = NULL)
```

## Arguments

- sim_object:

  A `SpatSimObj` object

- window:

  A new `owin` object representing the updated simulation window

## Value

The updated `SpatSimObj` object

## Details

The `UpdateSimulationWindow()` function checks that the input
`sim_object` is of class 'SpatSimObj', that the input `window` is not
null and is of class 'owin'. If these checks pass, the function updates
the simulation window in the input `sim_object` and returns the updated
`SpatSimObj` object. The window cannot be updated after point patterns,
tissue, holes, or cell types have been generated; create a new object
instead so stale coordinates are not reused.

## See also

[`CreateSimulationObject`](https://fridleylab.github.io/scSpatialSIM/reference/CreateSimulationObject.md)

## Examples

``` r
# Create a simulation object
sim_obj <- CreateSimulationObject()
#> No `window` specified - defaulting to x (0, 10); y (0, 10)

# Update the simulation window
new_window <- spatstat.geom::owin(c(0, 5), c(0, 5))
updated_sim_obj <- UpdateSimulationWindow(sim_obj, window = new_window)
```
