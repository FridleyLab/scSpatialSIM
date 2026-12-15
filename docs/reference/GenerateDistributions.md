# Generate Characteristic Distributions of Cells

Generate Characteristic Distributions of Cells

## Usage

``` r
GenerateDistributions(
  spatial_data,
  positive_mean = 10,
  negative_mean = 2,
  positive_sd = 2,
  negative_sd = 1
)
```

## Arguments

- spatial_data:

  object of either class `list` or `data.frame`. Can be created from
  `SpatSimObj` with
  [`CreateSpatialList`](https://fridleylab.github.io/scSpatialSIM/reference/CreateSpatialList.md)

- positive_mean, negative_mean:

  number for mean of which to center the distribution of the positive
  and negative cell types. Can be single number or vector with length
  matching number of cells.

- positive_sd, negative_sd:

  number for the standard deviation around the positive cell type mean.
  Can be single value or same length as number of cells.

## Value

object with a class that is the same as input `spatial_data` with new
columns containing distributions for positive/negative assigned cells

## Examples

``` r
#create simulation object
spatial_data = CreateSimulationObject(sims = 1, cell_types = 1) %>%
  #produce the point pattern
  GenerateSpatialPattern() %>%
  #make tissues
  GenerateTissue(density_heatmap = FALSE, step_size = 0.1, cores = 1) %>%
  #simulate multitype cell labels
  GenerateCellTypes(abundances = 0.1, univar_strength = 1.2,
                           cluster_scale = 0.65, cell_names = "CD3") %>%
  #convert to a list of spatial data frames
  CreateSpatialList(single_df = FALSE)
#> No `window` specified - defaulting to x (0, 10); y (0, 10)
#> Computing tissue probability
spat_data_distribution = GenerateDistributions(spatial_data)
```
