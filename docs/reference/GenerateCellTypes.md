# Generate cell-type assignments for a spatial point pattern

Simulates cell-type labels for one or more cell types on the base point
pattern of a `SpatSimObj` using a multivariate log-Gaussian Cox process
(M-LGCP) with optional hotspot-focused exclusion/attraction. A single
cell type is the `K = 1` case of the same engine. This replaces the
previous Gaussian-kernel/Dirichlet cell-type model.

## Usage

``` r
GenerateCellTypes(
  sim_object,
  lambda = NULL,
  abundances = NULL,
  univar_strength = NULL,
  cluster_scale = NULL,
  shift_mat = NULL,
  cell_names = NULL,
  n_grid = NULL,
  hotspot_quantile = NULL,
  seed = NULL,
  overwrite = FALSE,
  base_pts = NULL,
  cores = 1,
  store_grids = TRUE,
  use_cpp = TRUE,
  label_mode = c("exclusive", "independent"),
  n_cells = NULL,
  counts = NULL,
  min_dist = NULL,
  extra_shift_mat = NULL,
  extra_scale = NULL,
  extra_factors = NULL
)
```

## Arguments

- sim_object:

  A `SpatSimObj` created with
  [`CreateSimulationObject`](https://fridleylab.github.io/scSpatialSIM/reference/CreateSimulationObject.md).

- lambda:

  Total cell intensity (points per unit area). Defaults to the stored
  multitype parameter, or 25 if that is not finite.

- abundances:

  Length-K vector of target foreground proportions. Each must be
  positive and the sum must be less than 1; the remainder becomes
  Background.

- univar_strength:

  Length-K (or scalar) non-negative univariate clustering strengths
  `sigma`. This is a dimensionless contrast parameter, not a
  probability: `sigma = 0` means no univariate clustering, and larger
  values make cells concentrate more strongly in hot regions (intensity
  multiplier `exp(sigma * Z)`).

- cluster_scale:

  Length-K (or scalar) positive cluster scales `phi` in the units of the
  simulation window. This controls the spatial correlation length
  (roughly the width of hot/cold patches); larger values give broader,
  smoother patches. It is isotropic and is the closest analogue to the
  standard deviation of the old Gaussian kernels.

- shift_mat:

  K x K symmetric matrix with entries in `[-1, 1]`. Entries below 0
  (including -1) encode independence (correlation 0). Entries between 0
  and 1 map to correlation `1 - 2 * shift`: 0 is strongest
  colocalization, 0.5 is independence, and 1 is strongest segregation.
  See Details.

- cell_names:

  Character vector of K unique cell-type names. Cannot include
  `"Background"`.

- n_grid:

  Integer latent-field grid resolution.

- hotspot_quantile:

  Quantile in (0, 1) defining hotspots of clustered types for
  hotspot-focused segregation. Used only in exclusive-label mode;
  ignored when `label_mode = "independent"`.

- seed:

  Optional integer seed.

- overwrite:

  Logical; replace existing multitype assignments if present.

- base_pts:

  Optional data.frame or list of data.frames with columns `x` and `y` to
  use as base points instead of the generated patterns.

- cores:

  Integer number of cores (reserved; currently single-threaded).

- store_grids:

  Logical; store probability grids for plotting.

- use_cpp:

  Logical; use compiled hot loops when available.

- label_mode:

  Either `"exclusive"` (default; mutually exclusive labels with a
  Background class) or `"independent"` (a non-exclusive marked
  superposition of the correlated Cox fields without Background
  competition or label saturation). Independent mode is not
  statistically independent across types when `shift_mat` or
  `extra_shift_mat` correlates fields and both types have `sigma > 0`; a
  type with `sigma = 0` has flat intensity and is homogeneous.
  Independent mode generates its own point locations, so it requires a
  fresh object without Patterns/Spatial Files and does not accept
  `n_cells`, `counts`, or `base_pts`. If `label_mode` is omitted and the
  supplied abundances sum to 1 (a fully classified sample with no
  Background), the function uses `"independent"` with a message;
  otherwise it uses `"exclusive"`.

- n_cells:

  Optional exact total number of base cells per simulation. Only used
  when no base points already exist (no Patterns/Spatial
  Files/base_pts). This is an alternative to the Poisson total governed
  by `lambda`; the window can be any `owin`, including a circular
  TMA-core window.

- counts:

  Optional exact foreground counts: a length-K vector (same targets for
  every simulation) or a Sims x K matrix, one row per simulation.
  Remaining cells become Background. Requires exclusive mode. When no
  base points exist and `n_cells` is omitted, the total cells equal the
  row sums (no Background); pass `n_cells` to leave a Background
  remainder.

- min_dist:

  Optional non-negative hard-core inhibition distance. Base points are
  thinned in random order so that no two accepted cells are closer than
  `min_dist`. In exclusive mode thinning occurs before labels; in
  independent mode it occurs after labels, so oversampled candidate
  points do not starve the realized counts. This reduces realized cell
  count relative to `lambda`/`n_cells`; count the actual cells in the
  result. The Gaussian-Cox analytic L/K curves do not include hard-core
  inhibition.

- extra_shift_mat:

  Optional K x K symmetric matrix for an additional short/spatial-scale
  interaction component, using the same convention as `shift_mat`
  (negative/-1 = independent, 0 = strongest attraction, 0.5 =
  independence, 1 = strongest segregation). This is an experimental
  multi-scale bivariate extension: a negative short-range component
  combined with a positive large-scale component allows cross-type L(r)
  curves that change sign with radius.

- extra_scale:

  Positive scalar or K x K matrix giving the spatial scale for the
  components in `extra_shift_mat`; required when that matrix is
  supplied.

- extra_factors:

  Optional list of user-specified multi-scale covariance components.
  Each component is a list with a positive `scale` (in the units of the
  simulation window) and either a length-K `loading` vector (rank-one
  component) or a K x K symmetric positive-semidefinite `covariance`
  matrix. Component covariance matrices at the same scale are summed.
  The total latent covariance is the base M-LGCP covariance plus \\B_s
  \exp(-r^2/(2 scale_s^2))\\, so opposite-signed loadings can produce
  negative short-range and positive long-range associations. Fields are
  standardised deterministically by the total variance; no
  per-realisation recentring or rescaling is used. Cannot be combined
  with `extra_shift_mat` or `extra_scale`. The scales are Gaussian
  correlation lengths, not hard interaction radii; small scales require
  a sufficiently large `n_grid`.

## Value

The updated `SpatSimObj` with multitype columns added to each element of
the `Spatial Files` slot and diagnostics in the `CellTypes` slot.

## Details

The engine builds K correlated stationary Gaussian random fields and
turns them into type-specific intensity multipliers. For a type with
`sigma > 0`, the multiplier is `exp(sigma * Z)`. When a non-clustered
type has a negative correlation with a clustered type, the clustered
type's hotspots are excluded from that type using the `hotspot_quantile`
threshold. Labels are assigned exclusively, with an explicit Background
class, and the calibration step matches the requested marginal
abundances. Because this hotspot-exclusion/attraction rule is not part
of the analytic Gaussian-Cox model, theoretical L/K/pcf curves for a
pair with one `sigma = 0` type and nonzero cross-correlation return `NA`
in exclusive mode. In independent mode the rule is bypassed, so those
theoretical curves are available (flat for the zero-sigma type).

In plain language, `phi` controls how wide the hot and cold regions are,
while `sigma` controls how strongly cells sort into the hot parts of
that terrain. With the target abundance held fixed, increasing `phi`
spreads the clustered cells over larger, more diffuse patches;
increasing `sigma` squeezes the same cells into denser cores with
emptier surroundings. If `sigma = 0`, `phi` has no visible effect on
that type's placement. Absolute hotspot probabilities also depend on the
target abundance; `sigma` sets the relative hot-versus-cold contrast,
not a probability ceiling. The engine has no direct equivalent of the
old fixed number of kernel centers `k`, and `phi` is isotropic rather
than separate x/y standard deviations.

Each simulated pattern gains column `cell_type`, one
`Cell k Probability` and `Cell k Assignment` pair, and one binary column
per cell type named by `cell_names`. Existing tissue and hole columns
are preserved.

A single cell type (`K = 1`) uses the same engine; there is no separate
kernel path for univariate simulations. The total point process is
controlled either by `lambda` (intensity) or `n_cells` (exact total), so
a user can supply e.g. a circular window of width 1 and either a target
count or an intensity. Counts can also be supplied per type (`counts`);
the exact-count allocator uses sequential weighted sampling without
replacement, so counts are guaranteed but the spatial pattern is
slightly different from the probability-based exclusive draw.
[`DrawCellTypeCounts`](https://fridleylab.github.io/scSpatialSIM/reference/DrawCellTypeCounts.md)
can draw bounded count targets for rare types, and
[`GenerateCellTypeCores`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypeCores.md)
can crop a larger field into multiple core samples.

In independent mode the intensity multiplier for type `k` is
`exp(sigma_k * Z_k)`; hotspot-exclusion rules are not applied. Thus a
type with `sigma = 0` is homogeneous and cross-type association arises
only when correlated fields act through positive `sigma` values. This
matches the package's analytic Gaussian-Cox L curves. Hard-core thinning
is applied to the labeled cells, after the marked superposition is
drawn.

`extra_factors` is the package's multi-scale covariance interface. It
accepts any number of user-specified scales, but each scale adds a K x K
covariance matrix (or a rank-one loading vector); more scales and full
matrices are more difficult to identify from a single core, so they are
intended for simulation or for carefully constrained fitting, not
automatic estimation. The legacy `extra_shift_mat`/`extra_scale`
prototype is retained for compatibility and is mutually exclusive with
`extra_factors`.

## Examples

``` r
sim <- CreateSimulationObject(sims = 2, cell_types = 2)
#> No `window` specified - defaulting to x (0, 10); y (0, 10)
sim <- GenerateSpatialPattern(sim, lambda = 30)
sim <- GenerateCellTypes(sim, abundances = c(0.15, 0.05),
  univar_strength = c(1.0, 0.0), cluster_scale = c(0.8, 0.8),
  cell_names = c("Tumor", "Immune"),
  shift_mat = matrix(c(0, 0.8, 0.8, 0), 2, 2))
summary(sim)
#> Spatial Simulation object for 2 simulated images. Currently, there are:
#>  Window: x (0,10); y (0,10)
#>  2 spatial point patterns
#>  0 tissue kernels
#>  0 hole kernels
#>  2 multitype simulations for 2 cell types
#>  Realized abundances (mean): Background=0.796, Tumor=0.151, Immune=0.052 
#>  Mean capping fraction: 0.00133 
```
