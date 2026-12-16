#' Plot Simulation
#'
#' Plot different aspects of a SpatSimObj, including multitype cell maps,
#' probability heatmaps, and K/G/L diagnostic curves.
#'
#' @param sim_object A `SpatSimObj`
#' @param nrow Number of rows of plots (only applicable when more than one plot is made)
#' @param ncol Number of columns of plots (only applicable when more than one plot is made)
#' @param which Index of the elements of the SpatSimObj to be plotted
#' @param what What to plot: "tissue heatmap", "hole heatmap",
#'   "tissue points", "hole points", "tissue hole points", "whole core",
#'   "multitype points", "multitype heatmap", "K curves", "G curves", or
#'   "L curves".
#' @param theoretical Logical; retained for backward compatibility.
#' @param r_max Optional maximum radius for K/G/L curves.
#' @param n_r Number of radii for K/G/L curves.
#'
#' @details For multitype plots, `which` selects the simulation and the
#'   `CellTypes` slot must have been populated by
#'   \code{\link{GenerateCellTypes}}. For `whole core`, a single
#'   spatial file can be plotted at a time.
#'
#' @return A plot or a grid of plots, depending on the input arguments
#' @export
#'
#' @examples
#' sim_object <- CreateSimulationObject(sims = 2, cell_types = 1)
#' sim_object = GenerateSpatialPattern(sim_object)
#' sim_object = GenerateTissue(sim_object, density_heatmap = TRUE, step_size = 1, cores = 1)
#' PlotSimulation(sim_object, which = 1, what = "tissue heatmap")
PlotSimulation = function(sim_object, nrow = 1, ncol = 1, which = 1, what = "tissue heatmap",
                          theoretical = FALSE, r_max = NULL, n_r = 50){
  if(!methods::is(sim_object, "SpatSimObj")) stop("`sim_object` must be of class 'SpatSimObj'")

  if(what == "tissue heatmap"){
    if(sum(!(which %in% seq(sim_object@Tissue@`Density Grids`)))>0) stop("`which` not in Tissue Density Grids")
  } else if(what == "hole heatmap"){
    if(sum(!(which %in% seq(sim_object@Holes@`Density Grids`)))>0) stop("`which` not in Hole Density Grids")
  } else if(what %in% c("tissue points", "hole points", "tissue hole points")){
    if(sum(!(which %in% seq(sim_object@`Spatial Files`)))>0) stop("`which` not in Spatial Files")
    needed <- switch(what,
      "tissue points" = "Tissue Assignment",
      "hole points" = "Hole Assignment",
      "tissue hole points" = c("Tissue Assignment", "Hole Assignment"))
    if(!all(needed %in% colnames(sim_object@`Spatial Files`[[1]]))){
      stop("Required assignment column(s) have not been simulated")
    }
  } else if(what == "multitype points"){
    if(sum(!(which %in% seq(sim_object@`Spatial Files`)))>0) stop("`which` not in Spatial Files")
    if(!"cell_type" %in% colnames(sim_object@`Spatial Files`[[which]])) stop("Run GenerateCellTypes() first")
  } else if(what == "multitype heatmap"){
    if(length(sim_object@CellTypes@`Probability Grids`) < which) stop("No probability grids; rerun with `store_grids = TRUE`")
    if(is.null(sim_object@CellTypes@`Probability Grids`[[which]])) stop("No probability grids; rerun with `store_grids = TRUE`")
    if(is.null(sim_object@CellTypes@Parameters$x_grid)) stop("Cell-type simulation has not been run")
  } else if(what %in% c("K curves", "G curves", "L curves")){
    if(length(sim_object@`Spatial Files`) == 0 || !"cell_type" %in% colnames(sim_object@`Spatial Files`[[1]])){
      stop("Run GenerateCellTypes() first")
    }
    if(length(sim_object@CellTypes@Correlation) == 0) stop("Cell-type simulation has not been run")
  } else if(what == "whole core"){
    if(length(which) > 1) stop("For whole core, only a single spatial file can be plotted at once")
    if(length(sim_object@`Spatial Files`) < which) stop("Need to simulate cells")
    if(!"cell_type" %in% colnames(sim_object@`Spatial Files`[[which]])) stop("Run GenerateCellTypes() first")
  } else {
    stop("Unknown `what` value. See `?PlotSimulation` for supported plot types.")
  }

  if(what == "tissue heatmap"){
    p <- lapply(which, function(d){
      density_plot(sim_object@Tissue@`Density Grids`[[d]]) + ggplot2::labs(title = d)
    })
    if(length(p) == 1) p[[1]] else ggpubr::ggarrange(plotlist = p, ncol = ncol, nrow = nrow, common.legend = TRUE)
  } else if(what == "hole heatmap"){
    p <- lapply(which, function(d){
      density_plot(sim_object@Holes@`Density Grids`[[d]]) + ggplot2::labs(title = d)
    })
    if(length(p) == 1) p[[1]] else ggpubr::ggarrange(plotlist = p, ncol = ncol, nrow = nrow, common.legend = TRUE)
  } else if(what == "tissue points"){
    p <- lapply(which, function(d){
      tissue_point_plot(sim_object@`Spatial Files`[[d]]) + ggplot2::labs(title = d)
    })
    if(length(p) == 1) p[[1]] else ggpubr::ggarrange(plotlist = p, ncol = ncol, nrow = nrow, common.legend = TRUE)
  } else if(what == "hole points"){
    p <- lapply(which, function(d){
      hole_point_plot(sim_object@`Spatial Files`[[d]]) + ggplot2::labs(title = d)
    })
    if(length(p) == 1) p[[1]] else ggpubr::ggarrange(plotlist = p, ncol = ncol, nrow = nrow, common.legend = TRUE)
  } else if(what == "tissue hole points"){
    p <- lapply(which, function(d){
      tissue_hole_point_plot(sim_object@`Spatial Files`[[d]]) + ggplot2::labs(title = d)
    })
    if(length(p) == 1) p[[1]] else ggpubr::ggarrange(plotlist = p, ncol = ncol, nrow = nrow, common.legend = TRUE)
  } else if(what == "multitype points"){
    df <- sim_object@`Spatial Files`[[which]]
    p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, colour = cell_type)) +
      ggplot2::geom_point(size = 0.6) +
      ggplot2::scale_colour_manual(values = multitype_palette(unique(df$cell_type))) +
      ggplot2::coord_equal() + ggplot2::theme_bw() + ggplot2::labs(title = which, colour = NULL)
    if("Tissue Assignment" %in% names(df)) p <- p + ggplot2::facet_wrap(~`Tissue Assignment`)
    p
  } else if(what == "multitype heatmap"){
    grids <- sim_object@CellTypes@`Probability Grids`[[which]]
    x <- sim_object@CellTypes@Parameters$x_grid
    y <- sim_object@CellTypes@Parameters$y_grid
    df <- do.call(rbind, lapply(names(grids), function(nm){
      data.frame(x = rep(x, times = length(y)), y = rep(y, each = length(x)),
                 prob = as.vector(grids[[nm]]), cell_type = nm)
    }))
    ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, fill = prob)) +
      ggplot2::geom_raster() + ggplot2::facet_wrap(~cell_type) +
      ggplot2::coord_equal() + ggplot2::scale_fill_viridis_c() + ggplot2::theme_bw()
  } else if(what %in% c("K curves", "G curves", "L curves")){
    stat <- sub(" curves", "", what)
    label_mode <- sim_object@CellTypes@Parameters$label_mode
    if (is.null(label_mode)) label_mode <- "exclusive"
    params <- list(
      cell_names = sim_object@CellTypes@Parameters$cell_names,
      univar_strength = sim_object@CellTypes@Parameters$univar_strength,
      cluster_scale = sim_object@CellTypes@Parameters$cluster_scale,
      R = sim_object@CellTypes@Correlation[[1]]$R,
      label_mode = label_mode,
      extra_shift_mat = sim_object@CellTypes@Parameters$extra_shift_mat,
      extra_scale = sim_object@CellTypes@Parameters$extra_scale,
      extra_factors = sim_object@CellTypes@Parameters$extra_factors
    )
    stats <- CalculateSpatialStats(sim_object@`Spatial Files`, stats = stat, r_max = r_max,
                                   n_r = n_r, win = sim_object@Window, params = params)
    # Plot the residual against the available theoretical curve. For G the
    # theoretical column is the CSR reference; for K and L it is the model curve.
    stats$plot_y <- stats$diff
    ggplot2::ggplot(stats, ggplot2::aes(x = r, y = plot_y, colour = kind)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
      ggplot2::geom_line() + ggplot2::facet_wrap(~pair, scales = "free_y") +
      ggplot2::theme_bw() + ggplot2::labs(x = "r", y = paste0(stat, " - theoretical"))
  } else if(what == "whole core"){
    df <- sim_object@`Spatial Files`[[which]]
    if("Hole Assignment" %in% names(df)) df <- df[df$`Hole Assignment` == "Keep", , drop = FALSE]
    bg <- df[df$cell_type == "Background", , drop = FALSE]
    fg <- df[df$cell_type != "Background", , drop = FALSE]
    p <- ggplot2::ggplot() +
      ggplot2::geom_point(data = bg, ggplot2::aes(x = x, y = y), colour = "grey85", size = 0.3) +
      ggplot2::geom_point(data = fg, ggplot2::aes(x = x, y = y, colour = cell_type), size = 0.7) +
      ggplot2::scale_colour_manual(values = multitype_palette(unique(fg$cell_type))) +
      ggplot2::theme_bw() + ggplot2::coord_equal() +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5)) +
      ggplot2::labs(title = which, colour = NULL)
    if("Tissue Assignment" %in% names(df)) p <- p + ggplot2::facet_wrap(~`Tissue Assignment`)
    p
  }
}

#helpers
density_plot = function(dat){
  ggplot2::ggplot(dat) +
    ggplot2::geom_contour_filled(ggplot2::aes(x = x, y = y, z = 100*prob)) +
    ggplot2::theme_bw() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5)) +
    ggplot2::guides(fill=ggplot2::guide_legend(title="Probability\nSurface"))
}
tissue_point_plot = function(dat){
  ggplot2::ggplot(dat, ggplot2::aes(x = x, y = y, shape = `Tissue Assignment`)) +
    ggplot2::geom_point() + ggplot2::theme_bw() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
}
hole_point_plot = function(dat){
  ggplot2::ggplot(dat, ggplot2::aes(x = x, y = y, alpha = `Hole Assignment`)) +
    ggplot2::geom_point() + ggplot2::theme_bw() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
}
tissue_hole_point_plot = function(dat){
  ggplot2::ggplot(dat, ggplot2::aes(x = x, y = y, shape = `Tissue Assignment`,
                                    alpha = `Hole Assignment`)) +
    ggplot2::geom_point() + ggplot2::theme_bw() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
}
