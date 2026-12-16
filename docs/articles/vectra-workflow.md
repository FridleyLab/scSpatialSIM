# Estimating multi-scale parameters from VectraPolarisData

This article is built on the pkgdown site only. It is excluded from the
package tarball by `.Rbuildignore`, so it is not part of the CRAN build.
The code chunks are not evaluated when the site is built because
`VectraPolarisData` retrieves a large Bioconductor `ExperimentHub`
dataset. After installing `VectraPolarisData` and `SpatialExperiment`,
run the chunks locally with `eval = TRUE`.

The example uses one ovarian TMA core from
[`VectraPolarisData::HumanOvarianCancerVP()`](https://rdrr.io/pkg/VectraPolarisData/man/VectraPolarisData.html)
and shows the complete package workflow: classify phenotypes, estimate
base parameters, estimate multi-scale loadings at user-chosen scales,
simulate independent-label cores, and use the returned parameter object
for theoretical curves.

## Load and prepare one core

``` r

library(scSpatialSIM)
library(spatstat.geom)
library(VectraPolarisData)
library(SpatialExperiment)

spe <- VectraPolarisData::HumanOvarianCancerVP()
cd <- as.data.frame(colData(spe))
xy <- spatialCoords(spe)

core_id <- unique(cd$sample_id)[1]
keep <- cd$sample_id == core_id

ck <- cd$phenotype_ck[keep] > 0
cd3 <- cd$phenotype_cd3[keep] > 0
cd8 <- cd$phenotype_cd8[keep] > 0
cd68 <- cd$phenotype_cd68[keep] > 0

cell_type <- rep("Background", sum(keep))
cell_type[ck] <- "Tumor"
cell_type[!ck & cd3 & cd8] <- "CD8T"
cell_type[!ck & !(cd3 & cd8) & cd68] <- "Macrophage"

dat <- data.frame(
  x = xy[keep, 1],
  y = xy[keep, 2],
  cell_type = factor(cell_type, levels = c("Tumor", "CD8T", "Macrophage", "Background"))
)

center <- c(mean(dat$x), mean(dat$y))
radius <- max(sqrt((dat$x - center[1])^2 + (dat$y - center[2])^2)) * 1.01
win <- disc(radius = radius, centre = center, npoly = 512)
```

The classification maps CK to Tumor, CK-negative CD3+ CD8+ to CD8T,
CK-negative non-CD8T CD68+ to Macrophage, and all remaining cells to
Background. Any other phenotype scheme can be used instead; the point is
simply to create a data frame with `x`, `y`, and `cell_type`.

## Estimate base and multi-scale parameters

``` r

base <- EstimateSimulationParameters(
  dat, win = win, stat = "L", r_max = 350, n_r = 40,
  correction = "trans"
)

ms <- EstimateSimulationParameters(
  dat, win = win, stat = "L", r_max = 350, n_r = 40,
  correction = "trans",
  extra_scales = c(10, 50, 100, 250)
)

ms$extra_factors
ms$min_dist
```

`extra_scales` is the user’s choice of Gaussian correlation lengths in
window units. With four scales,
[`EstimateSimulationParameters()`](https://fridleylab.github.io/scSpatialSIM/reference/EstimateSimulationParameters.md)
estimates one rank-one loading vector per scale, jointly with `sigma`
and `phi` while keeping the base `R` fixed. It returns the ready-to-use
`extra_factors` list plus `R`. These values are in-sample estimates from
a single core; the scales should not be interpreted as biological length
classes without cross-core validation.

The estimator also returns `min_dist`, the minimum observed
nearest-neighbour distance among all cells. It is **not applied
automatically**. To use it as a hard-core floor, pass it explicitly to
[`GenerateCellTypes()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md):

``` r

set.seed(20261216)
sim <- CreateSimulationObject(
  window = win, sims = 5, cell_types = length(ms$cell_names)
)
sim <- GenerateCellTypes(
  sim,
  lambda = ms$lambda,
  abundances = ms$abundances,
  univar_strength = ms$univar_strength,
  cluster_scale = ms$cluster_scale,
  shift_mat = ms$shift_mat,
  extra_factors = ms$extra_factors,
  cell_names = ms$cell_names,
  label_mode = "independent",
  n_grid = 384,
  min_dist = ms$min_dist,  # opt-in; omit this line to leave min_dist unset
  seed = 1
)
```

## Theoretical target curves from the returned parameters

Because the estimator returns `R` and `extra_factors` in the shape
expected by
[`CalculateSpatialStats()`](https://fridleylab.github.io/scSpatialSIM/reference/CalculateSpatialStats.md),
the result can be passed directly as `params`:

``` r

targets <- CalculateSpatialStats(
  dat, stats = c("L", "K"), cell_names = ms$cell_names,
  win = win, r_max = 350, n_r = 40, params = ms
)
head(targets)

sim_stats <- CalculateSpatialStats(
  sim@`Spatial Files`, stats = c("L", "K"), cell_names = ms$cell_names,
  win = win, r_max = 350, n_r = 40, params = ms
)
```

`targets$theoretical` is the analytic curve for the fitted
base-plus-multi-scale covariance. `sim_stats` repeats the calculation
for each simulated core. The package does not currently ship an nRMSE or
coverage summary helper; those are straightforward comparisons of
`value` and `theoretical` across the shared `stat`, `pair`, and `r`
columns.

## Notes

- The online article is excluded from the CRAN tarball with
  `.Rbuildignore`.
- `VectraPolarisData` and `SpatialExperiment` are in `Suggests`.
- Multi-scale loading estimates are sensitive to the chosen scales, grid
  resolution, and finite-core bias. Use `stat = "L"` for direct
  comparison with the fitted curves, and validate on held-out cores
  before treating a multi-scale fit as a default workflow.
