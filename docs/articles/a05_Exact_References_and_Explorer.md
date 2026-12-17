# Exact References and the Shiny Explorer

## Two kinds of null reference

[`CalculateSpatialStats()`](https://fridleylab.github.io/scSpatialSIM/reference/CalculateSpatialStats.md)
returns both the observed curve and a reference contrast. For historical
reasons, the default theoretical reference treats the window as
homogeneous: `pi * r^2` for Ripley’s K, `r` for Besag’s L, and the
theoretical nearest-neighbour G curve for CSR. This is easy to
interpret, but it can be misleading when the sample itself is spatially
inhomogeneous.

The `reference = "exact"` option instead uses the **permutation null**:
point locations are held fixed and cell labels are randomly reassigned
while keeping the observed counts. For K and L, the expected null is the
all-cell K statistic and its Besag L transform. This is the KAMP
expectation (Wrobel and Song, 2024). For nearest-neighbour G, the
expected value has a closed-form expression over all label subsets
(Soupir et al., 2025). The implementation here uses the raw G/Gcross
estimator and matches the mean from the `PermFree-NearestNeighborG`
package: the univariate version selects a subset of size `n`, and the
bivariate version uses disjoint type labels of sizes `n_i` and `n_j`.

``` r

set.seed(10)
win <- spatstat.geom::owin(c(0, 10), c(0, 10))
sim <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
sim <- GenerateCellTypes(
  sim, n_cells = 600, abundances = c(0.15, 0.05),
  univar_strength = c(1.2, 0), cluster_scale = c(0.65, 0.65),
  shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
  cell_names = c("Tumor", "Immune"), n_grid = 64, seed = 11
)
exact <- CalculateSpatialStats(
  sim@`Spatial Files`[[1]], stats = c("K", "G", "L"),
  cell_names = c("Tumor", "Immune"), win = win,
  reference = "exact", n_r = 12, r_max = 2
)
exact[exact$r == exact$r[4] & exact$type_i == "Tumor",
      c("stat", "type_j", "reference_used", "csr", "clustering")]
#>    stat type_j reference_used       csr clustering
#> 4     K  Tumor          exact 0.9434866 1.33531250
#> 16    K Immune          exact 0.9434866 0.21497832
#> 40    G  Tumor          exact 0.5733777 0.22870565
#> 52    G Immune          exact 0.2506852 0.04098144
#> 76    L  Tumor          exact 0.5480156 0.30366759
#> 88    L Immune          exact 0.5480156 0.05923297
```

The default G correction is `"none"`, which is required for the exact G
reference. The exact reference currently provides the mean curve; it
does not provide the exact variance or an analytical p-value. Exact
references are not implemented for the pair correlation function.

## The Shiny explorer

[`CellTypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/CellTypeApp.md)
returns a `shiny.appobj`;
[`RunCellTypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/RunCellTypeApp.md)
launches it. The explorer is designed to make the simulation and
reference choices visible rather than hiding them behind a single
default:

- one to five cell types, square or circular windows, and a latent-grid
  resolution that auto-scales from the window and the smallest cluster
  scale;
- Poisson expectations, fixed total `n_cells`, exact foreground counts,
  exclusive labels with Background, independent-Cox labels, and
  hard-core `min_dist`;
- pattern and probability-grid previews, abundance and effective-shift
  tables, presets, CSV export, and CSV parameter extraction;
- L(r)-r, K(r), or G(r) with a theoretical or exact reference, an MC
  standard deviation band, an optional analytical M-LGCP curve where it
  is comparable, and an amber real-data overlay;
- uploaded `x, y, cell_type` data are mapped to T1-T5 on a square
  bounding-box window. Data with no Background switch to independent-Cox
  labelling; this is the appropriate configuration for fully classified
  samples.

``` r

app <- CellTypeApp()
class(app)
#> [1] "shiny.appobj"
```

The app is an exploratory interface, not a fitting engine. It uses the
same simulation engine as the package but does not expose tissue/hole
kernels or the experimental multi-scale interaction fields. The
uploaded-data overlay is an empirical comparison, not a spatialTIME
model fit.
[`MultitypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/CellTypeApp.md)
and
[`RunMultitypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/RunCellTypeApp.md)
remain compatibility aliases.

## What exact references do not solve

The permutation null removes the effect of the observed spatial
locations, but it is not a substitute for a model of cell-type
interactions. A bivariate pattern can still be scientifically mismatched
to the base M-LGCP model even when the exact reference is used. The
flexible multi-scale interaction model remains experimental and is not
recommended for real-data fitting. Use the reference selector when the
scientific question is “does this label pattern deviate from random
labels on these locations?”, and use the theoretical reference when the
question is about a homogeneous CSR baseline.
