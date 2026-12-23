#' Arrange impulse response plots into one figure per shock
#'
#' Arranges a list of IRF panels, as returned by [plotirf()] or [plot2irf()],
#' into a grid with one figure per shock dimension and a common x-axis label.
#' If the panels carry a legend (see `legend` in [plotirf()]), it is removed
#' from the panels and drawn once below each figure. Optionally saves each
#' figure as a PDF.
#'
#' @param myGraphs List of `ggplot` objects of length `E * N`, ordered by
#'   shock (outer loop) and then by variable (inner loop), as returned by
#'   [plotirf()] and [plot2irf()].
#' @param E Integer. Number of shock dimensions (one figure per shock). Defaults to 1
#' @param N Integer. Number of variables (panels per figure).
#' @param nRows Integer. Number of rows of panels in each figure. The number
#'   of columns is `ceiling(N / nRows)`. Defaults to 1.
#' @param xLab Character. Common x-axis label printed below the panels.
#' @param title Character vector of length `E` (or `1`, recycled) with a title
#'   printed above each figure, or `NULL` (default) for no title.
#' @param file Character or `NA`. If not `NA`, file path stem; figure `e` is
#'   saved as `paste0(file, "_", e, ".pdf")`. If `NA` (default), nothing is
#'   saved.
#' @param figScaleW Numeric. Width of one panel column in inches.
#' @param figScaleH Numeric. Height of one panel row in inches. The saved
#'   figure has height `0.9 * nRows * figScaleH`, plus the height of the
#'   common legend if there is one.
#'
#' @return Invisibly, a list of length `E` of arranged figures (`gtable`
#'   objects), which can be redrawn with [grid::grid.draw()]. Each figure is
#'   also drawn on the current graphics device as a side effect.
#'
#' @importFrom gridExtra grid.arrange arrangeGrob
#' @importFrom ggplot2 ggplotGrob
#' @importFrom grid textGrob gpar
#' @importFrom ggplot2 ggsave
#'
#' @examples
#' irf <- array(c(1, 0.5, 0.2, 0.1, 0, 0.3, 0.2, 0.1), dim = c(4, 2, 1))
#' dimnames(irf)[[1]] <- 0:3
#' se <- array(0.1, dim = dim(irf), dimnames = dimnames(irf))
#' g <- plotirf(irf, se, HTick = 1, Labels = c("Output", "Prices"))
#' figs <- arrangeirf(g, E = 1, N = 2, nRows = 1)
#'
#' \donttest{
#' # Save to PDF (file is written as <stem>_1.pdf)
#' stem <- file.path(tempdir(), "irf")
#' arrangeirf(g, E = 1, N = 2, nRows = 1, file = stem)
#' }
#'
#' @export
arrangeirf <- function(myGraphs, E = 1, N, nRows = 1, xLab = "Horizon", title = NULL,
                       file = NA, figScaleW = 3.5, figScaleH = 2.5) {
  # Validate inputs
  E <- .check_integerish_scalar(E, "E", min = 1)
  N <- .check_integerish_scalar(N, "N", min = 1)
  nRows <- .check_integerish_scalar(nRows, "nRows", min = 1, max = N)
  figScaleW <- .check_numeric_scalar(figScaleW, "figScaleW", min = 0)
  figScaleH <- .check_numeric_scalar(figScaleH, "figScaleH", min = 0)
  if (!is.list(myGraphs) || length(myGraphs) != E * N) {
    stop("myGraphs must be a list of length E * N.", call. = FALSE)
  }
  if (!(length(file) == 1 && (is.na(file) || is.character(file)))) {
    stop("file must be NA or a single character string.", call. = FALSE)
  }
  if (!is.null(title)) {
    if (!is.character(title) || !(length(title) %in% c(1, E)) || anyNA(title)) {
      stop("title must be NULL or a character vector of length 1 or E.",
        call. = FALSE
      )
    }
    title <- rep_len(title, E)
  }

  nCols <- ceiling(N / nRows)
  myXLab <- grid::textGrob(xLab, gp = grid::gpar(fontsize = 9.5), vjust = -1)
  figs <- vector("list", E)

  # One figure per shock dimension, with an optional title on top
  for (e in 1:E) {
    myTop <- if (is.null(title)) {
      NULL
    } else {
      grid::textGrob(title[e], gp = grid::gpar(fontsize = 11))
    }
    panels <- myGraphs[((e - 1) * N + 1):(e * N)]

    # Common legend: take it from the first panel that has one and remove the
    # legends from all panels, so that it is drawn only once per figure
    lg <- .extract_legend(panels)
    if (!is.null(lg)) {
      panels <- lapply(panels, function(g) {
        if (inherits(g, "ggplot")) g + ggplot2::theme(legend.position = "none") else g
      })
    }

    # x-axis label, with the common legend below it if there is one
    lgH <- 0
    if (is.null(lg)) {
      myBottom <- myXLab
    } else {
      lgH <- grid::convertHeight(sum(lg$heights), "in", valueOnly = TRUE)
      myBottom <- gridExtra::arrangeGrob(
        myXLab, lg,
        ncol = 1,
        # heights = grid::unit.c(grid::unit(1.2, "lines"), grid::unit(lgH, "in"))
        heights = grid::unit.c(grid::unit(0.3, "lines"), grid::unit(lgH, "in"))
      )
    }

    figs[[e]] <- gridExtra::grid.arrange(
      grobs = panels,
      nrow = nRows, ncol = nCols, bottom = myBottom, top = myTop
    )

    if (!is.na(file)) {
      ggplot2::ggsave(
        filename = paste0(file, "_", e, ".pdf"), plot = figs[[e]],
        width = nCols * figScaleW, height = nRows * 0.9 * figScaleH + lgH
      )
    }
  }

  invisible(figs)
}

# Legend grob ("guide-box") of the first ggplot in `panels` that shows a
# legend, or NULL if no panel has one. Used by arrangeirf() to draw a single
# common legend.
.extract_legend <- function(panels) {
  for (g in panels) {
    if (!inherits(g, "ggplot")) next
    pos <- g$theme$legend.position
    if (is.null(pos) || identical(pos, "none")) next
    
    g <- g + ggplot2::theme(
      legend.text = ggplot2::element_text(size = 9.5),
      legend.title = ggplot2::element_text(size = 9.5),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.margin = ggplot2::margin(0, 0, 0, 0)
    )
    gt <- ggplot2::ggplotGrob(g)
    
    idx <- which(grepl("guide-box", gt$layout$name))
    for (k in idx) {
      gb <- gt$grobs[[k]]
      if (!inherits(gb, "zeroGrob")) return(gb)
    }
  }
  NULL
}
