#' Plot a time series in a panel sharing the tree x axis
#'
#' Adds one or more time-series layers (e.g. Rt, growth rate, case counts or
#' vaccination coverage) in a panel aligned with a time-scaled tree. The panel
#' shares the x axis of the tree through [ggtree::facet_plot()] with
#' `align = "x"`.
#'
#' When `mapping` contains both `ymin` and `ymax`, a ribbon layer is drawn
#' behind the main layer by default (e.g. a credible interval around an Rt
#' estimate). If `colour` is mapped but `fill` is not, the ribbon uses the
#' same grouping as its fill.
#'
#' @param data a data frame with the time series. Its time column must use the
#'   same scale as the tree x axis (e.g. `Date` for a tree plotted with
#'   `as.Date = TRUE`, or decimal years).
#' @param mapping ggplot2 aesthetic mapping. It must define `x` and `y`; when
#'   `NULL`, columns named `time` and `value` are used.
#' @param geom geom function for the main layer, default `geom_line`.
#' @param ribbon logical; draw a ribbon from `ymin`/`ymax` when they are mapped.
#'   Defaults to `TRUE` when both are present, otherwise `FALSE`.
#' @param ribbon_alpha transparency of the ribbon layer.
#' @param ribbon_args optional list of additional arguments passed to
#'   [ggplot2::geom_ribbon()].
#' @param panel panel label.
#' @param ... additional arguments passed to the main geom.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' \dontrun{
#' p <- ggtree(tr, mrsd = mrsd, as.Date = TRUE)
#' rt <- data.frame(date = seq(as.Date("2014-01-01"),
#'                             as.Date("2016-12-01"), by = "month"),
#'                  mean = runif(36), lower = runif(36, 0.5, 1),
#'                  upper = runif(36, 1.2, 2))
#' p + facet_timeseries(rt, mapping = ggplot2::aes(x = date, y = mean,
#'                                                 ymin = lower, ymax = upper))
#' }
facet_timeseries <- function(data, mapping = NULL,
                             geom = ggplot2::geom_line,
                             ribbon = NULL, ribbon_alpha = 0.2,
                             ribbon_args = list(),
                             panel = "Time series", ...) {
    structure(list(data = data, mapping = mapping, geom = geom,
                   ribbon = ribbon, ribbon_alpha = ribbon_alpha,
                   ribbon_args = ribbon_args, panel = panel,
                   params = list(...)), class = "timeseries_layer")
}

#' @method ggplot_add timeseries_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.timeseries_layer <- function(object, plot, object_name, ...) {
    p <- plot
    if (is.null(p$data) || !is.data.frame(p$data)) {
        stop("facet_timeseries() can only be added to a ggtree plot", call. = FALSE)
    }
    data <- object$data
    if (!is.data.frame(data)) {
        stop("`data` should be a data frame", call. = FALSE)
    }
    mapping <- object$mapping
    if (is.null(mapping)) {
        if (!all(c("time", "value") %in% colnames(data))) {
            stop("supply `mapping`, or provide columns named `time` and `value`",
                 call. = FALSE)
        }
        mapping <- ggplot2::aes(x = .data$time, y = .data$value)
    }
    if (is.null(mapping$x) || is.null(mapping$y)) {
        stop("`mapping` must define `x` and `y`", call. = FALSE)
    }
    has_ci <- !is.null(mapping$ymin) && !is.null(mapping$ymax)
    ribbon <- object$ribbon
    if (is.null(ribbon)) {
        ribbon <- has_ci
    }
    if (ribbon && !has_ci) {
        stop("`ribbon = TRUE` requires both `ymin` and `ymax` in `mapping`",
             call. = FALSE)
    }

    if (ribbon) {
        ribbon_mapping <- mapping
        ribbon_mapping$y <- NULL
        if (is.null(ribbon_mapping$fill) && !is.null(ribbon_mapping$colour)) {
            ribbon_mapping$fill <- ribbon_mapping$colour
            ribbon_mapping$colour <- NULL
        }
        rargs <- list(data = data, mapping = ribbon_mapping,
                      alpha = object$ribbon_alpha, inherit.aes = FALSE)
        if (length(object$ribbon_args)) {
            rargs <- utils::modifyList(rargs, object$ribbon_args)
        }
        p <- do.call(ggtree::facet_plot,
                     c(list(p = p, panel = object$panel,
                            geom = ggplot2::geom_ribbon, align = "x"),
                       rargs))
    }

    main_mapping <- mapping
    main_mapping$ymin <- NULL
    main_mapping$ymax <- NULL
    do.call(ggtree::facet_plot,
            c(list(p = p, panel = object$panel, data = data,
                   geom = object$geom, mapping = main_mapping, align = "x"),
              object$params))
}
