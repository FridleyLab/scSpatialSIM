#check if cells have been simulated
#' Generate Characteristic Distributions of Cells
#'
#' @param spatial_data object of either class `list` or `data.frame`. Can be created from `SpatSimObj` with \code{\link{CreateSpatialList}}
#' @param positive_mean,negative_mean number for mean of which to center the distribution of the positive and negative cell types.
#' Can be single number or vector with length matching number of cells.
#' @param positive_sd,negative_sd number for the standard deviation around the positive cell type mean. Can be single value or same length as number of cells.
#'
#' @return object with a class that is the same as input `spatial_data` with new columns containing distributions for positive/negative assigned cells
#' @export
#'
#' @examples
#' #create simulation object
#' spatial_data = CreateSimulationObject(sims = 1, cell_types = 1) %>%
#'   #produce the point pattern
#'   GenerateSpatialPattern() %>%
#'   #make tissues
#'   GenerateTissue(density_heatmap = FALSE, step_size = 0.1, cores = 1) %>%
#'   #simulate multitype cell labels
#'   GenerateMultitypePattern(abundances = 0.1, univar_strength = 1.2,
#'                            cluster_scale = 0.65, cell_names = "CD3") %>%
#'   #convert to a list of spatial data frames
#'   CreateSpatialList(single_df = FALSE)
#' spat_data_distribution = GenerateDistributions(spatial_data)
GenerateDistributions = function(spatial_data,
                                 positive_mean = 10,
                                 negative_mean = 2,
                                 positive_sd = 2,
                                 negative_sd = 1){
  #make sure object is of right class
  if(!(methods::is(spatial_data, "list") | methods::is(spatial_data, "data.frame"))) stop("Object must be data frame or list of data frames.")
  is_list = !methods::is(spatial_data, "data.frame")
  first = if (is_list) spatial_data[[1]] else spatial_data
  cells = grep("^Cell [0-9]+ Assignment$", colnames(first), value = TRUE)
  ncells = length(cells)
  if (ncells < 1) stop("No `Cell k Assignment` columns found.")

  #check variable lengths
  vals = list(positive_mean, positive_sd, negative_mean, negative_sd)
  if (!all(sapply(vals, length) %in% c(1, ncells))){
    stop("Values must either be of length 1 or same as number of cells")
  }
  recycle = function(x) if (length(x) == 1) rep(x, ncells) else x
  positive_mean = recycle(positive_mean)
  negative_mean = recycle(negative_mean)
  positive_sd = recycle(positive_sd)
  negative_sd = recycle(negative_sd)

  #if list iterate over all data frames
  if(is_list){
    spat_list = pbmcapply::pbmclapply(spatial_data, function(spat){
      make_dis(spat, positive_mean, negative_mean, positive_sd, negative_sd, cells)
    }, mc.cores = 1)
    return(spat_list)
  } else {
    #if data frame, perform once
    spat_df = make_dis(spatial_data, positive_mean, negative_mean, positive_sd, negative_sd, cells)
    return(spat_df)
  }
}
