#' Get Simulation Parameters
#'
#' @param sim_object simulation object created with \code{\link{CreateSimulationObject}}
#' @param steps which parameters to extract from the `SpatSimObj`. Defaults to `"All"`.
#'
#' @return a list of S3 class `SimParams` containing parameters stored in the `sim_object`
#' @export
#'
#' @details
#' This function returns parameters stored in the simulation object for
#' `Tissue`, `Holes`, `CellTypes`, or `All`. If no simulation steps have been
#' run, the defaults are returned. The defaults are overwritten when new
#' parameters are provided at each step.
#'
#' @examples
#' # create simulation object
#' sim_obj = CreateSimulationObject()
#' # extract default parameters for the Tissue simulation step
#' defs = ExtractParameters(sim_obj, "Tissue")
ExtractParameters = function(sim_object, steps = "All"){
  if(!methods::is(sim_object, "SpatSimObj")) stop("`sim_object` must be of class 'SpatSimObj'")
  #slots with parameters
  slots = c('Tissue', 'Holes', 'CellTypes')
  #make the input step names case-correct
  step_adj = sapply(steps, function(x){
    paste0(toupper(substr(x, 1, 1)),
           tolower(substr(x, 2, nchar(x))))
  })

  #check for whether user input appropriate slot names
  #for all, just use the slot names to pull from
  if("All" %in% step_adj){
    step_adj = c('Tissue', 'Holes', 'CellTypes')
  } else {
    #otherwise get the names submitted
    step_adj = intersect(step_adj, slots)
  }
  #stop if names submitted don't work
  if(length(step_adj) == 0) stop("Provide a step from which to extract parameters: `Tissue`, `Holes`, `CellTypes`, or `All`")

  #looping over steps
  names(step_adj) = step_adj
  out = lapply(step_adj, function(step){
    s = methods::slot(sim_object, step)
    if(step == "CellTypes"){
      if(length(s@`Probability Grids`) == 0)
        message("\tCell types have not yet been simulated")
    } else if(length(s@`Simulated Kernels`) == 0 ){
      #let user know that these haven't been used for any simulation step yet
      message(paste0("\t", step, " has not yet been simulated"))
    }
    s@Parameters
  })

  class(out) = "SimParams"
  return(out)
}
