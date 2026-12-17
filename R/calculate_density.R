#' Compute Simulation Heatmaps
#'
#' Computes kernel-density probability heatmaps for the tissue and hole
#' components of a `SpatSimObj`. CellTypes probability grids are produced
#' directly by \code{\link{GenerateCellTypes}} when
#' \code{store_grids = TRUE}.
#'
#' @param sim_object object created with `CreateSimulationObject`
#' @param steps which simulation steps to compute heatmaps for (Tissue, Holes, or All). Defaults to `"All"`.
#' @param which which simulation to compute it for
#' @param step_size resolution of heatmap
#' @param cores number of cpu cores
#'
#' @return a new `SpatSimObj` with probability densities calculated
#' @export
#'
CalculateDensity = function(sim_object, steps = "All", which = "all", step_size = 1, cores = 1){
  if(!methods::is(sim_object, "SpatSimObj")) stop("`sim_object` must be of class 'SpatSimObj'")
  slots = c('Tissue', 'Holes')
  step_adj = sapply(steps, function(x){
    paste0(toupper(substr(x, 1, 1)),
           tolower(substr(x, 2, nchar(x))))
  })

  if("All" %in% step_adj){
    step_adj = slots
  } else {
    step_adj = intersect(step_adj, slots)
  }
  if(length(step_adj) == 0) stop("Provide a step from which to compute densities: `Tissue`, `Holes`, or `All`")

  win_limits = c(sim_object@Window$xrange, sim_object@Window$yrange)
  grid = expand.grid(x = seq(win_limits[1], win_limits[2], step_size),
                     y = seq(win_limits[3], win_limits[4], step_size))
  if(length(which) == 1 && which == "all") which = seq(sim_object@Sims)

  names(step_adj) = step_adj
  for(step in step_adj){
    message(step)
    if(step == "Tissue"){
      cl = methods::new("Tissue1/Tissue2")
    } else {
      cl = methods::new("Holes")
    }
    s = methods::slot(sim_object, step)
    if(length(s@`Simulated Kernels`) == 0 ){
      message(paste0("\t", step, " has not yet been simulated"))
      next
    }
    cl@Parameters = s@Parameters
    cl@`Simulated Kernels` = s@`Simulated Kernels`
    cl@`Density Grids` = lapply(which, function(w){
      cbind(grid,
            prob = CalculateGrid(grid, s@`Simulated Kernels`[[w]], cores = cores))
    })
    if(step == "Tissue"){
      sim_object@Tissue = cl
    } else {
      sim_object@Holes = cl
    }
  }
  return(sim_object)
}
