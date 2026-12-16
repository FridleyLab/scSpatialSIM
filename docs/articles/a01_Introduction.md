# Introduction

## Background

### Spatial Point Patterns

Spatial point patterns are the realization of spatial point process
models. They are points that represent some feature, in our case cells
but in ecological studies can be trees or plants, in space. Our space is
2-dimensional with an x and y axis with arbitrary units. Each point in
the spatial point pattern can have marks - characteristics that describe
information about the point. These marks can be things like whether it’s
positive or negative for a specific phenotype or tissue, perhaps the
size of the cell, or even the intensity of a fluorophore on the cells
surface. The spatial point pattern can provide us with a great deal of
information about a pathology when looking at cell spatial contexture.

In order to understand the cell contexture of a pathology, researchers
can employ different spatial statistic methods that describe some
feature of the spatial point pattern. A simple descriptive statistic of
a spatial point pattern is ***lambda*** which describes the *intensity*.
A large *lambda* means that there are a large number of points in a
given boundary, and a small *lambda* means for the same boundary area
there are less points. Another summary statistic is Ripley’s *K(r)*
which describes how many other points of interest are within *r* of an
anchor cell. This measurement can then be compared to different things
like a complete spatial randomness (CSR) measurement to estimate how far
the observed cell contexture deviates from random cell locations in the
sample. In addition to Ripley’s *K(r)*, there are several other methods
such as a nearest neighbor *G(r)* function and an interaction variable
developed by [Steinhart et.
al](https://doi.org/10.1158/1541-7786.MCR-21-0411).

### Simulating

In order to compare metrics for describing point patterns, we have
developed this simulation package:
[scSpatialSIM](https://fridleylab.github.io/scSpatialSIM/). Tissue
regions and holes are generated with Gaussian kernels, while cell
phenotypes are generated with a multivariate log-Gaussian Cox process
(M-LGCP). In the kernel components, a Gaussian kernel is described by a
center, a standard deviation in the x-direction, and a standard
deviation in the y-direction. For the cell-type component, each cell
type has a univariate clustering strength (`univar_strength`), a
clustering scale (`cluster_scale`), and pairwise interactions
(`shift_mat`), with marginal abundances matched explicitly.

The M-LGCP produces a continuous intensity surface for each cell type
from correlated Gaussian random fields. Labels are assigned exclusively
(one label per cell, including an explicit Background class), and a
calibration step matches the requested marginal abundances. This avoids
the old kernel/Dirichlet cell-type model, including its boundary
artifact for segregated cell types.

## Using `scSpatialSIM`

The process of simulating cell type data was streamlined in a similar
way to what one thinks of when thinking of real data. First, an S4
`SpatSimObj` object is initialized with all the slots that are needed to
proceed through the whole simulation process. Slots inside hold the
simulation window, tissue and hole kernels, multitype parameters, and
the tabular spatial files. With the
[`CreateSimulationObject()`](https://fridleylab.github.io/scSpatialSIM/reference/CreateSimulationObject.md)
ready, the base point patterns can be simulated (these act as a ‘master’
for the next parts). The point pattern has places for cells but no
identity yet. We then create tissue regions (tissue 1 and tissue 2,
interpretable as tumor and stroma) and optionally holes. Finally, cell
phenotypes are assigned by the multitype engine. If parameters are
changed from the initialized values, they are stored in the object for
later inspection.

Spatial statistics are usually interested in the amount of clustering
points with a single mark type have. For example, it has been shown that
[high abundance but low clustering of cytotoxic T cells is associated
with better overall survival than missing cytotoxic T cells in high
grade serous ovarian cancer
tumors](https://doi.org/10.1371/journal.pcbi.1009900). There are also
instances that colocalization of 2 different cell types might be of
interest such as T cell and B cells in tumors. With
[scSpatialSIM](https://fridleylab.github.io/scSpatialSIM/), the
multitype engine supports both univariate clustering and pairwise
colocalization/segregation. Univariate clustering is controlled by
`univar_strength` (0 = no clustering) and `cluster_scale`; pairwise
relationships are controlled by `shift_mat`, where values below 0
(including -1) mean independence, 0 means strongest colocalization, 0.5
means independence, and 1 means strongest segregation.

### Univariate Simulation

In order to get started simulating cell type samples, we need to import
the package.

``` r

library(scSpatialSIM)
#> scSpatialSIM Version:
#> 0.2.0
#>             _____             _   _       _  _____ _____ __  __
#>            / ____|           | | (_)     | |/ ____|_   _|  \/  |
#>   ___  ___| (___  _ __   __ _| |_ _  __ _| | (___   | | | \  / |
#>  / __|/ __|\___ \| '_ \ / _` | __| |/ _` | |\___ \  | | | |\/| |
#>  \__ \ (__ ____) | |_) | (_| | |_| | (_| | |____) |_| |_| |  | |
#>  |___/\___|_____/| .__/ \__,_|\__|_|\__,_|_|_____/|_____|_|  |_|
#>                  | |
#>                  |_|
#> 
#>  Fridley Lab Enjoy
set.seed(333) #reproducibility
```

To create a simulation object, we can call
[`CreateSimulationObject()`](https://fridleylab.github.io/scSpatialSIM/reference/CreateSimulationObject.md),
which takes in 3 arguments that will initialize the object for all
downstream functions:

1.  `window` - a `spatstat` owin object which is the boundary for which
    to simulate our points. The window acts as a mask so the functions
    know where to simulate points later on.
2.  `sims` - an integer value that is the number of samples that is
    wanting to be simulated
3.  `cell_types` - this is the number of different phenotypes to
    simulate, here we are only going to do a single cell type

If a window isn’t specified a built in 10x10 unit window will be used.
To make a custom window, we an use
[`spatstat.geom::owin`](https://rdrr.io/pkg/spatstat.geom/man/owin.html)

``` r

custom_window = spatstat.geom::owin(xrange = c(0, 10), yrange = c(0, 10))
```

Let’s create our simulation object.

``` r

sim_object = CreateSimulationObject(sims = 9, cell_types = 1, window = custom_window)
```

The simulation object has some attributes that are gradually filled in
as we progress. Using the
[`summary()`](https://rdrr.io/r/base/summary.html) method, we can see
what our simulation object has inside and what we need to do next. Here,
we have 9 simulations with the default window and are wanting to perform
this for a single cell type. This method is really useful when fine
tuning parameters to get the desired output because it shows you exactly
what has already been done when loading in the base object from an RDS
file.

``` r

summary(sim_object)
#> Spatial Simulation object for 9 simulated images. Currently, there are:
#>  Window: x (0,10); y (0,10)
#>  0 spatial point patterns
#>  0 tissue kernels
#>  0 hole kernels
#>  0 multitype simulations for 1 cell types
```

Now that we have our simulation object and parameters set within, we
need to create the point pattern. The
[`GenerateSpatialPattern()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateSpatialPattern.md)
function takes in the spatial simulation object and a `lambda`, or
intensity of the point pattern. **NOTE: with large windows and large
lambdas, the size of the spatial simulation object can grow fast so be
mindful.** Any other parameters that could be passed to
[`spatstat.random::rpoispp`](https://rdrr.io/pkg/spatstat.random/man/rpoispp.html)
can then be passed to
[`GenerateSpatialPattern()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateSpatialPattern.md)
at the end. Again, we can check how we are filling in our slots with
[`summary()`](https://rdrr.io/r/base/summary.html) and even see how our
new process looks like with
[`plot()`](https://rdrr.io/r/graphics/plot.default.html).

``` r

sim_object = GenerateSpatialPattern(sim_object)
summary(sim_object)
#> Spatial Simulation object for 9 simulated images. Currently, there are:
#>  Window: x (0,10); y (0,10)
#>  9 spatial point patterns
#>  0 tissue kernels
#>  0 hole kernels
#>  0 multitype simulations for 1 cell types
plot(sim_object, what = "Patterns", ncol = 1, nrow = 1, which = 1)#print only first point pattern
```

![](a01_Introduction_files/figure-html/unnamed-chunk-5-1.png)

Next we will generate some regions of different tissue. For the purpose
here, tissue 1 will be tumor and tissue 2 will be stroma. There are some
parameters that are initialized when building the spatial simulation
that tells downstream functions how to simulate things on a Gaussian
kernel -
[`GenerateTissue()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateTissue.md)
is one of those. If there is nothing supplied to the function when
calling, it will default to these values. Alternatively, can specify
them in the function call. These include regions within your window that
you would like tissue regions to be simulated, the number of regions,
the standard deviation range for how the probability falls off around
the region centers, etc. Something here is whether the ending kernel
should be converted to a heatmap and at what resolution. **NOTE: the
smaller the `step_size` used for the heatmap the longer it takes to run
so be mindful.**

After simulating the tissues we can look at the summary of the spatial
simulation object to see the newly filled slot.

``` r

sim_object = GenerateTissue(sim_object, density_heatmap = T, step_size = 0.1, cores = 1)
#> Computing density heatmap
#> Computing tissue probability
summary(sim_object)
#> Spatial Simulation object for 9 simulated images. Currently, there are:
#>  Window: x (0,10); y (0,10)
#>  9 spatial point patterns
#>  9 tissue kernels
#>  0 hole kernels
#>  0 multitype simulations for 1 cell types
```

The tissue kernel slot is now filled the number of kernels matching
number of spatial processes we have. Let’s take a look at the simulated
tissue kernels with
[`PlotSimulation()`](https://fridleylab.github.io/scSpatialSIM/reference/PlotSimulation.md).
If using negative ranges in the window, the function will use the
overlap between default
[`GenerateTissue()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateTissue.md)
range and the window. See documentation for
[`GenerateTissue()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateTissue.md)
for more details.

``` r

PlotSimulation(sim_object, which = 1:4, ncol = 2, nrow = 2, what = "tissue heatmap")
```

![](a01_Introduction_files/figure-html/unnamed-chunk-7-1.png)

The kernels are randomly laid about the simulation region and random
sizes within the constraints of the parameters provided. The number of
tissue regions simulated are fixed by the input `k` value, and not
sampled from a distribution centered at `k`. A larger `sdmin` and
`sdmax` would increase the sizes of the tissue regions. See
[`GenerateTissue()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateTissue.md)
for more information.

Generating holes can help assess the need for correcting metrics derived
spatial statistics. For example, if there is a pond in the center of a
field, crops are not able to be planted there yet measuring the amount
of field there is just by the outside border will say that lots of crops
should be able to fit. Sometimes, these things need to be adjusted for
such as when you have tissue sections that are being stained and the
second folds over or tears, leaving a large area where no longer cells
are present. Even if not using holes for assessing metrics, performing
them will just create a new column in the spatial files that can be
later ignored. If holes are not needed at all, this can be skipped.

The parameters that go into
[`GenerateHoles()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateHoles.md)
is similar to that of
[`GenerateTissue()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateTissue.md)
with one addition: `hole_prob` or the proportion range of the point
patterns that could become holes. All of these parameters had defaults
set when the spatial simulation object was created, but can be
overridden here is a particular area of the process is wanted to have
the holes and not the rest. The number of holes is random as long as the
sum of the area is within the proportions above.

``` r

sim_object = GenerateHoles(sim_object, density_heatmap = T, step_size = 0.1, cores = 1)
#> Computing density heatmap
#> Computing hole probability
summary(sim_object)
#> Spatial Simulation object for 9 simulated images. Currently, there are:
#>  Window: x (0,10); y (0,10)
#>  9 spatial point patterns
#>  9 tissue kernels
#>  9 hole kernels
#>  0 multitype simulations for 1 cell types
```

Let’s see how the kernels for holes look. The center of the holes have
the highest probability of being removed with a Bernoulli distribution
of ‘hole’ or ‘not a hole’.

``` r

PlotSimulation(sim_object, which = 1:8, ncol = 2, nrow = 2, what = "hole heatmap")
#> $`1`
```

![](a01_Introduction_files/figure-html/unnamed-chunk-9-1.png)

    #> 
    #> $`2`

![](a01_Introduction_files/figure-html/unnamed-chunk-9-2.png)

    #> 
    #> attr(,"class")
    #> [1] "list"      "ggarrange"

Next we assign cell phenotypes with
[`GenerateCellTypes()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md).
The `abundances` argument sets the target foreground proportions. Labels
are assigned exclusively, so an explicit Background class absorbs the
remaining cells. The requested marginal abundances are matched by a
calibration step, and the realized abundances and capping diagnostics
are stored in the object.

This single-type example uses `cell_types = 1` and the same
[`GenerateCellTypes()`](https://fridleylab.github.io/scSpatialSIM/reference/GenerateCellTypes.md)
function as the multitype examples; there is no separate Gaussian-kernel
cell-type path. The difference is only that `K = 1`, so `shift_mat` is
irrelevant.

The two univariate parameters are easy to confuse, so it is worth being
explicit about what they do:

- `cluster_scale` (`phi`) is the **cluster size/scale**, in the units of
  the simulation window. It is the spatial correlation length of the
  random field, so it controls how wide the hot and cold regions are.
  Larger `phi` gives broader, smoother patches; smaller `phi` gives
  finer, more fragmented patches. It is isotropic, and it is the closest
  analogue to the standard deviation of a Gaussian kernel in the old
  cell-type model.
- `univar_strength` (`sigma`) is the **clustering strength/contrast**,
  not a probability. A clustered type receives an intensity multiplier
  `exp(sigma * Z)`, where `Z` is a standardized random field.
  `sigma = 0` means no univariate clustering (spatial randomness apart
  from abundance), and larger `sigma` means cells concentrate more
  strongly in the hottest parts of the field and leave emptier gaps
  elsewhere. `sigma = 1` does **not** mean “all cells at the center are
  positive”; as a rough guide, for a typical hot region versus a cold
  region (roughly one standard deviation above and below average)
  `sigma = 1` makes the hot region about 7 times more likely per cell,
  and `sigma = 2` about 55 times more likely. The absolute probability
  at a hotspot center still depends on the target abundance.
- Holding abundance fixed, the two interact: increasing `phi` spreads
  the same clustered cells over larger, more diffuse areas; increasing
  `sigma` squeezes the same cells into denser cores with emptier
  surroundings, making clusters look tighter and sharper even when `phi`
  is unchanged. If `sigma = 0`, `phi` has no visible effect on that
  type’s placement.

The new engine does not place a fixed number of kernel centers like the
old `k`; clusters emerge from the random field, so there is no direct
one-to-one map from the old `k`/`sd.x`/`sd.y` controls. Use `phi` for
the cluster scale and `sigma` for how pronounced the clustering is. The
`shift_mat` argument controls pairwise relationships and is not used for
a single cell type.

``` r

sim_object = GenerateCellTypes(sim_object,
                                      abundances = 0.1,
                                      univar_strength = 1.2,
                                      cluster_scale = 1.0,
                                      cell_names = "Tumor",
                                      n_grid = 128,
                                      seed = 333)
summary(sim_object)
#> Spatial Simulation object for 9 simulated images. Currently, there are:
#>  Window: x (0,10); y (0,10)
#>  9 spatial point patterns
#>  9 tissue kernels
#>  9 hole kernels
#>  9 multitype simulations for 1 cell types
#>  Realized abundances (mean): Background=0.899, Tumor=0.101 
#>  Mean capping fraction: 0.00513
```

If we plot the simulation object now specifying we want to see the whole
core, we can see our cells. There are little pockets of positive cells
also with some noise.

``` r

PlotSimulation(sim_object, which = 1, what = "whole core")
```

![](a01_Introduction_files/figure-html/unnamed-chunk-11-1.png)

### Bivariate Simulation

The process for 2 or more cell types is the same, with the addition of a
symmetric `shift_mat` and a vector of `abundances`. Let’s create another
`SpatSimObj` and get to the phenotype step. A great feature of
[scSpatialSIM](https://fridleylab.github.io/scSpatialSIM/) is that it
works nicely with [magrittr](https://magrittr.tidyverse.org) and the
pipe function to immediately pass output from one function to the next.

``` r

#set seed
set.seed(333)
#create the new object
bivariate_sim = CreateSimulationObject(sims = 5, cell_types = 2) %>%
  #produce the point pattern
  GenerateSpatialPattern() %>%
  #make tissues
  GenerateTissue(density_heatmap = T, step_size = 0.1, cores = 1)
#> No `window` specified - defaulting to x (0, 10); y (0, 10)
#> Computing density heatmap
#> Computing tissue probability
```

As previously mentioned, `shift_mat` values below 0 (including -1)
indicate independence, 0 requests strongest colocalization, 0.5 is
independence, and 1 requests strongest segregation. Here we use 0 for
strongest colocalization:

``` r

bivariate_sim_tmp = GenerateCellTypes(bivariate_sim,
                                             abundances = c(0.15, 0.05),
                                             univar_strength = c(1.2, 0.0),
                                             cluster_scale = c(1.0, 1.0),
                                             cell_names = c("Tumor", "Immune"),
                                             shift_mat = matrix(c(0, 0,
                                                                  0, 0), 2, 2),
                                             n_grid = 128,
                                             seed = 333)

PlotSimulation(bivariate_sim_tmp, which = 1, what = "whole core")
```

![](a01_Introduction_files/figure-html/unnamed-chunk-13-1.png)

We can see that Immune cells are concentrated in the same regions as
Tumor cells. Because labels are mutually exclusive, no cell is assigned
to both types.

How does this compare with strong segregation between Tumor and Immune
cells?

``` r

bivariate_sim_tmp = GenerateCellTypes(bivariate_sim,
                                             abundances = c(0.15, 0.05),
                                             univar_strength = c(1.2, 0.0),
                                             cluster_scale = c(1.0, 1.0),
                                             cell_names = c("Tumor", "Immune"),
                                             shift_mat = matrix(c(0, 0.9,
                                                                  0.9, 0), 2, 2),
                                             n_grid = 128,
                                             seed = 333)

PlotSimulation(bivariate_sim_tmp, which = 1, what = "whole core")
```

![](a01_Introduction_files/figure-html/unnamed-chunk-14-1.png)

Immune cells now avoid the Tumor hotspots while remaining spread through
the rest of the tissue.

## Exporting Data

Lastly, the data is likely wanted in tabular format. Since there are
multiple simulated point patterns, the function
[`CreateSpatialList()`](https://fridleylab.github.io/scSpatialSIM/reference/CreateSpatialList.md)
returns a list of data frames containing cell x and y locations, the
tissue that the cell belongs to, whether the cell falls in a hole, and
the positivity of the different cell types.

``` r

spatial_list = CreateSpatialList(sim_object = bivariate_sim_tmp)
head(spatial_list[[1]])
#>           x        y Tissue Assignment  cell_type Tumor Immune
#> 1 5.7130558 1.274980          Tissue 2 Background     0      0
#> 2 0.2011937 2.748664          Tissue 2 Background     0      0
#> 3 7.2355739 6.800332          Tissue 2 Background     0      0
#> 4 6.0939363 6.601037          Tissue 2     Immune     0      1
#> 5 3.0671935 2.480361          Tissue 2 Background     0      0
#> 6 0.6350984 1.242892          Tissue 1     Immune     0      1
#>   Cell 1 Assignment Cell 2 Assignment
#> 1                 0                 0
#> 2                 0                 0
#> 3                 0                 0
#> 4                 0                 1
#> 5                 0                 0
#> 6                 0                 1
```

Alternatively, there is the ability with
[`CreateSpatialList()`](https://fridleylab.github.io/scSpatialSIM/reference/CreateSpatialList.md)
to export all of the spatial pattern data as a single data frame using
`single_df` set to `TRUE`. This adds an `Image Name` column that keeps
the spatial pattern data separate, and can split back into a list later
for use with
[`SummariseSpatial()`](https://fridleylab.github.io/scSpatialSIM/reference/SummariseSpatial.md),
which creates a core level counts for the different cell types.

``` r

single_dataframe = CreateSpatialList(sim_object = bivariate_sim_tmp, single_df = TRUE)
head(single_dataframe)
#>       Image Name         x        y Tissue Assignment  cell_type Tumor Immune
#> 1 Spatial Data 1 5.7130558 1.274980          Tissue 2 Background     0      0
#> 2 Spatial Data 1 0.2011937 2.748664          Tissue 2 Background     0      0
#> 3 Spatial Data 1 7.2355739 6.800332          Tissue 2 Background     0      0
#> 4 Spatial Data 1 6.0939363 6.601037          Tissue 2     Immune     0      1
#> 5 Spatial Data 1 3.0671935 2.480361          Tissue 2 Background     0      0
#> 6 Spatial Data 1 0.6350984 1.242892          Tissue 1     Immune     0      1
#>   Cell 1 Assignment Cell 2 Assignment
#> 1                 0                 0
#> 2                 0                 0
#> 3                 0                 0
#> 4                 0                 1
#> 5                 0                 0
#> 6                 0                 1
```

``` r

summary_data = SummariseSpatial(spatial_list = spatial_list, markers = c("Tumor", "Immune"))
head(summary_data)
#> # A tibble: 5 × 6
#>   `Sample Tag`   `Total Cells` Tumor Immune `% Tumor` `% Immune`
#>   <chr>                  <int> <int>  <int>     <dbl>      <dbl>
#> 1 Spatial Data 1          2495   404    130      16.2       5.21
#> 2 Spatial Data 2          2450   388    122      15.8       4.98
#> 3 Spatial Data 3          2500   390    150      15.6       6   
#> 4 Spatial Data 4          2514   361    107      14.4       4.26
#> 5 Spatial Data 5          2486   366    140      14.7       5.63
```

The spatial list and summary table can now be used with packages like
[spatialTIME](https://github.com/FridleyLab/spatialTIME) to compute
spatial statistics on all of the simulated data frames. They can also be
passed directly to
[`CalculateSpatialStats()`](https://fridleylab.github.io/scSpatialSIM/reference/CalculateSpatialStats.md)
for built-in K, G, L, and pair-correlation curves. The `reference`
argument in that function switches between a homogeneous theoretical CSR
baseline and an exact label-permutation reference; see
[`vignette("a05_Exact_References_and_Explorer")`](https://fridleylab.github.io/scSpatialSIM/articles/a05_Exact_References_and_Explorer.md)
for the definitions and examples.

## Interactive exploration

[`CellTypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/CellTypeApp.md)
returns a Shiny explorer for the same engine. It supports one to five
cell types, square or circular windows, Poisson or fixed-total cell
counts, exact foreground counts, exclusive or independent-Cox labelling,
hard-core thinning, automatically scaled grids, L/K/G statistics,
theoretical or exact references, and uploaded `x, y, cell_type` data
with an empirical overlay. Run it with
[`RunCellTypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/RunCellTypeApp.md).
The older
[`MultitypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/CellTypeApp.md)
and
[`RunMultitypeApp()`](https://fridleylab.github.io/scSpatialSIM/reference/RunCellTypeApp.md)
names remain available as compatibility aliases. The app is intended for
exploration; use the package functions directly for reproducible
pipelines and for features it does not expose, such as tissue/hole
kernels and the experimental multi-scale interaction fields.
