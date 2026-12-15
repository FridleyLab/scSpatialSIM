# Launch the cell-type Shiny explorer

Builds an interactive Shiny explorer for the cell-type M-LGCP engine.
The app supports one to five cell types, square or circular windows,
Poisson intensity or exact-total sampling, exclusive or independent-Cox
labelling, exact foreground counts, hard-core thinning, and automatic
latent-grid resolution. Pattern and probability-grid previews, abundance
and effective-shift tables, pairwise shift controls, presets, CSV
export, and uploaded `x, y, cell_type` data with estimated parameters
and empirical overlays are included. The plotted statistic can be
Besag's L(r)-r, Ripley's K(r), or nearest-neighbour G(r), with either a
theoretical CSR reference or an exact permutation-free reference. Exact
K/L use the all-cell K reference; exact G uses the closed-form
raw-G/Gcross permutation mean. Uploaded columns of background (if
present) are retained, and fully classified data switch to
independent-Cox labelling. The app uses a square bounding-box window for
uploaded data and is intended for exploration, not as a substitute for a
formal spatial model fit.

## Usage

``` r
CellTypeApp()

MultitypeApp()
```

## Value

A `shiny.appobj`.

## Details

`MultitypeApp()` and
[`RunMultitypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/RunCellTypeApp.md)
are retained as compatibility aliases.

## Examples

``` r
app <- CellTypeApp()
class(app)
#> [1] "shiny.appobj"
```
