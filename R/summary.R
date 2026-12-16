#' summary function for SpatSimObj
#'
#' @param object of class `SpatSimObj`
#' @param ... nothing else to pass to summary if object is a SpatSimObj
#'
#' @method summary SpatSimObj
#' @returns summary of the SpatSimObj to the terminal
#'
#' @export
summary.SpatSimObj <- function(object, ...){
  nsim = object@Sims
  win = matrix(c(object@Window$xrange, object@Window$yrange), nrow = 2, byrow = FALSE)
  s_patterns = length(object@Patterns)
  t_kernels = length(object@Tissue@`Simulated Kernels`)
  h_kernels = length(object@Holes@`Simulated Kernels`)
  m_types = length(object@CellTypes@Parameters$cell_names)
  m_sims = if (length(object@CellTypes@`Probability Grids`) > 0L ||
               length(object@CellTypes@Diagnostics) > 0L) {
    as.integer(object@Sims)
  } else {
    0L
  }

  cat("Spatial Simulation object for", nsim,"simulated images. Currently, there are:\n")
  cat(paste0("\tWindow: x (", win[1], ",", win[2], "); y (", win[3], ",", win[4],")\n"), sep="")
  cat("\t", s_patterns, " spatial point patterns\n", sep="")
  cat("\t", t_kernels, " tissue kernels\n", sep="")
  cat("\t", h_kernels, " hole kernels\n", sep="")
  cat("\t", m_sims, " multitype simulations for ", m_types, " cell types\n", sep="")
  if (m_sims > 0 && length(object@CellTypes@Diagnostics$realized_abundances) > 0) {
    realized <- object@CellTypes@Diagnostics$realized_abundances
    cat("\tRealized abundances (mean):",
        paste(names(colMeans(realized)), round(colMeans(realized), 3), sep = "=", collapse = ", "),
        "\n")
    cat("\tMean capping fraction:", round(mean(object@CellTypes@Diagnostics$cap_fraction), 5), "\n")
  }
}

#' plot function for SpatSimObj
#'
#' @param x of class `SpatSimObj`
#' @param ... additional arguments (currently unused; kept for S3 compatibility)
#' @param nrow,ncol Optional number of rows and columns when plotting multiple patterns;
#'   passed to \code{ggpubr::ggarrange}.
#' @param which Integer index or indices of patterns to plot; defaults to all patterns.
#' @param what Currently only \code{"Patterns"} is supported.
#'
#' @method plot SpatSimObj
#' @returns basic x-y ggplot object
#'
#' @export
plot.SpatSimObj <- function(x, ..., nrow = NULL, ncol = NULL, which = NULL, what = "Patterns"){
  if (is.null(what)) what <- "Patterns"

  basic_plot = function(x, p){
    x@Patterns[[p]] %>%
      ggplot2::ggplot() +
      ggplot2::geom_point(ggplot2::aes(x = x, y = y)) +
      ggplot2::labs(title = p) +
      ggplot2::coord_equal() +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
  }

  if (what == "Patterns"){
    if (length(x@Patterns) == 0) stop("No patterns available to plot.")
    if (is.null(which)) which <- seq_along(x@Patterns)
    which <- as.integer(which)
    if (length(which) == 0 || anyNA(which) || any(which < 1L | which > length(x@Patterns))) {
      stop("`which` must select valid pattern indices.")
    }
    if (length(which) == 1L) return(basic_plot(x, which))
    hld <- lapply(which, function(i) basic_plot(x, i))
    return(ggpubr::ggarrange(plotlist = hld, ncol = ncol, nrow = nrow))
  } else {
    cat("please be patient while method is being updated")
  }
}

setMethod(f = "show",
          signature = "SpatSimObj",
          definition = function(object){
            summary(object)
          })
