# Calculate spatial statistics for multitype patterns

Computes Ripley's K, nearest-neighbour G, Besag's L, and/or the pair
correlation function for a marked point pattern, a data frame with `x`,
`y`, and `cell_type` columns, or a list of such data frames. Theoretical
M-LGCP curves are added when `params` is supplied.

## Usage

``` r
CalculateSpatialStats(
  data,
  stats = c("K", "G"),
  cell_names = NULL,
  r_max = NULL,
  n_r = 50,
  correction_K = "trans",
  correction_G = "none",
  correction_L = "trans",
  correction_pcf = "trans",
  win = NULL,
  params = NULL,
  reference = c("theoretical", "exact")
)

CalculateK(data, ...)

CalculateG(data, ...)

CalculateL(data, ...)
```

## Arguments

- data:

  A `ppp`, a data.frame with `x`, `y`, and `cell_type`, or a list of
  data.frames from `Spatial Files`.

- stats:

  One or more of `"K"`, `"G"`, `"L"`, or `"pcf"`.

- cell_names:

  Foreground cell-type names. Defaults to all levels except
  `"Background"`.

- r_max:

  Maximum radius. Defaults to one quarter of the smaller window side.

- n_r:

  Number of radii.

- correction_K:

  Edge correction for K, passed to `spatstat.explore`. Aliases such as
  `"isot"` and `"best"` are supported.

- correction_G:

  Edge correction for G, passed to `spatstat.explore`.

- correction_L:

  Edge correction for L, passed to `spatstat.explore`. Aliases such as
  `"isot"` and `"best"` are supported.

- correction_pcf:

  Edge correction for the pair correlation function, passed to
  `spatstat.explore`. Aliases such as `"isot"` and `"best"` are
  supported.

- win:

  Optional `owin` window when `data` is a data.frame.

- params:

  Optional parameter list with `cell_names`, `univar_strength`,
  `cluster_scale`, and `R`. May also contain `extra_factors` or legacy
  `extra_shift_mat`/`extra_scale`, and `label_mode` (default
  `"exclusive"`; use `"independent"` to compute targets for
  independent-label simulations). For exclusive-label hotspot pairs (one
  `sigma = 0` type and one clustered type with nonzero
  cross-correlation), the analytic Gaussian-Cox target does not apply
  and theoretical L/K/pcf values are returned as `NA`.

- reference:

  Null reference for the degree-of-clustering contrast: `"theoretical"`
  (default) uses homogeneous-CSR values (\\\pi r^2\\ for K, \\r\\ for L,
  and the theoretical/empirical G CSR curve), while `"exact"` uses the
  permutation-null expectation with locations fixed and labels
  randomized. The exact K and L references are the all-cell K and its
  Besag L transform. The exact univariate G reference is the closed-form
  expectation over all label permutations, and the exact bivariate G
  reference is the corresponding disjoint-label cross-G expectation
  (Wrobel & Song, 2024; Soupir et al., 2025). Exact G requires raw radii
  (`correction_G = "none"`). See Details.

- ...:

  Additional arguments passed to `CalculateSpatialStats` by the
  `CalculateK()`, `CalculateG()`, and `CalculateL()` wrappers.

## Value

A data.frame with columns `stat`, `r`, `value`, `theoretical`, `csr`,
`clustering`, `diff`, `type_i`, `type_j`, `pair`, `kind`, `sim`,
`reference`, `reference_used`, `csr_theoretical`, and `csr_exact`. `csr`
is the selected reference, `clustering` is `value - csr`, and
`reference_used` records whether an exact reference was actually
available for that row.

## Details

The `reference` choice only changes the null contrast (`csr`,
`clustering`), not the observed statistic or the fitted M-LGCP
`theoretical` curve. Exact K/L references reuse the same edge correction
as the pair-specific statistic. Exact G currently requires
`correction_G = "none"` because the closed-form permutation mean is
defined for the raw nearest-neighbour estimator; it covers both
univariate G and disjoint-label bivariate Gcross. Exact references are
not implemented for `pcf`; requesting one issues a warning and uses the
theoretical reference instead. Exact K/L references also fall back to
the theoretical reference when they cannot be computed for a pair (for
example, with too few points); `reference_used` reports the fallback.

## References

Wrobel J, Song H. A robust, scalable K-statistic for quantifying immune
cell clustering in spatial proteomics data. arXiv:2412.08498.

Soupir AC, Manley BJ, Peres LC, Fridley BL, Wrobel J. Exact expectation
of complete spatial randomness for nearest neighbor G(r): a scalable
alternative to permutations. bioRxiv 2025.06.11.659088.
doi:10.1101/2025.06.11.659088.
