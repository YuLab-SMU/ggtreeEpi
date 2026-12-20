#' Importation events over time aligned with the tree
#'
#' Counts discrete state transitions into a focal state (for example a
#' country or region) in successive time bins and draws the counts in a panel
#' that shares the x axis with the tree. This is the phylogeographic counterpart
#' of [facet_sampling()]: it summarises inferred introductions rather than
#' sample counts.
#'
#' @param trait name of the column in the tree data with the discrete state.
#' @param region the focal state to count transitions into. Transitions out
#'   of the focal state are ignored; use `region = NULL` to count all
#'   transitions.
#' @param time name of the column with the time of each node. If `NULL`, the
#'   node x coordinate is used.
#' @param binwidth bin width, as in [facet_clade_freq()].
#' @param panel panel label.
#' @param ... additional arguments passed to [ggtree::facet_plot()], for
#'   example graphical parameters for the bar layer.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
#' p <- ggtree::ggtree(tr)
#' p$data$region <- c("A", "B", "A", "B", "A", "A", "A")
#' p + facet_importation("region", region = "A", binwidth = 0.5)
facet_importation <- function(trait, region = NULL, time = NULL,
                              binwidth = NULL, panel = "Importation", ...) {
    structure(list(trait = trait, region = region, time = time,
                   binwidth = binwidth, panel = panel,
                   params = list(...)), class = "importation_layer")
}

#' @method ggplot_add importation_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.importation_layer <- function(object, plot, object_name, ...) {
    p <- plot
    d <- p$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("facet_importation() can only be added to a ggtree plot",
             call. = FALSE)
    }
    trait <- object$trait
    if (!trait %in% names(d)) {
        stop("column `", trait, "` was not found in the tree data", call. = FALSE)
    }
    state <- d[[trait]]
    parent_index <- match(d$parent, d$node)
    root <- is.na(parent_index) | d$parent == d$node
    changed <- !root &
               !is.na(state) & !is.na(state[parent_index]) &
               as.character(state) != as.character(state[parent_index])
    if (!is.null(object$region)) {
        changed <- changed & as.character(state) == object$region
    }
    if (!any(changed)) {
        return(p)
    }
    times <- if (is.null(object$time)) {
        d$x
    } else {
        if (!object$time %in% names(d)) {
            stop("column `", object$time, "` was not found in the tree data",
                 call. = FALSE)
        }
        d[[object$time]]
    }
    tm <- times[changed]
    keep <- !is.na(tm)
    if (!any(keep)) {
        stop("no non-missing times for the importation events", call. = FALSE)
    }
    b <- .bin_time(tm[keep], object$binwidth)
    counts <- stats::aggregate(list(count = rep(1L, length(b$mid))),
                               by = list(bin = b$mid), FUN = sum)
    counts <- counts[order(counts$bin), , drop = FALSE]
    args <- object$params
    if (is.null(args$width)) {
        args$width <- 0.8 * b$width
    }
    do.call(ggtree::facet_plot,
            c(list(p = p, panel = object$panel, data = counts,
                   geom = ggplot2::geom_col,
                   mapping = ggplot2::aes(x = .data$bin, y = .data$count),
                   align = "x"), args))
}

#' Epidemic curve aligned with the tree
#'
#' Adds a case-count time series (epidemic curve) in a panel that shares the
#' x axis with the tree. Cases are binned on the same scale as the tree x
#' axis (Date for a time-scaled tree, or numeric). When a status column is
#' mapped to `fill`, bars are stacked by status (for example confirmed and
#' probable cases).
#'
#' @param data a data frame with a time column and a case count column.
#' @param mapping ggplot2 aesthetic mapping. It must define `x`; `y` may be
#'   omitted to count cases. When `NULL`, columns named `time` and `cases`
#'   are used if present, otherwise `x` alone is required. Map `fill` to
#'   group the bars (e.g. case status).
#' @param binwidth bin width used to count rows when `y` is not mapped, as in
#'   [facet_clade_freq()]. Also used to set the default bar width.
#' @param panel panel label.
#' @param ... additional arguments passed to [ggtree::facet_plot()], for
#'   example graphical parameters for the bar layer.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
#' p <- ggtree::ggtree(tr)
#' cases <- data.frame(time = c(1, 2, 3), cases = c(2, 5, 3))
#' p + facet_epi_curve(cases)
facet_epi_curve <- function(data, mapping = NULL, binwidth = NULL,
                            panel = "Epidemic curve", ...) {
    structure(list(data = data, mapping = mapping, binwidth = binwidth,
                   panel = panel, params = list(...)),
              class = "epi_curve_layer")
}

#' @method ggplot_add epi_curve_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.epi_curve_layer <- function(object, plot, object_name, ...) {
    p <- plot
    if (is.null(p$data) || !is.data.frame(p$data)) {
        stop("facet_epi_curve() can only be added to a ggtree plot", call. = FALSE)
    }
    data <- object$data
    if (!is.data.frame(data)) {
        stop("`data` should be a data frame", call. = FALSE)
    }
    mapping <- object$mapping
    if (is.null(mapping)) {
        if (!all(c("time", "cases") %in% colnames(data))) {
            stop("supply `mapping`, or provide columns named time and cases",
                 call. = FALSE)
        }
        mapping <- ggplot2::aes(x = .data$time, y = .data$cases)
    }
    if (is.null(mapping$x)) {
        stop("`mapping` must define `x`", call. = FALSE)
    }
    ## make the time column compatible with the tree x axis
    tree_time <- p$data$x[p$data$isTip]
    tree_time <- tree_time[!is.na(tree_time)]
    if (!length(tree_time)) {
        stop("the tree has no non-missing tip x values", call. = FALSE)
    }
    x_col <- .aesthetic_name(mapping$x)
    if (!x_col %in% colnames(data)) {
        stop("column `", x_col, "` was not found in `data`", call. = FALSE)
    }
    data[[x_col]] <- .as_time_like(data[[x_col]], tree_time)

    if (is.null(mapping$y)) {
        ## line-list input: one row per case, count rows per time bin
        xv <- data[[x_col]]
        ok <- !is.na(xv)
        if (!any(ok)) {
            stop("no non-missing time values in `data`", call. = FALSE)
        }
        b <- .bin_time(xv[ok], object$binwidth)
        bin_col <- if (inherits(b$mid, "Date")) {
            as.Date(rep(NA_real_, nrow(data)))
        } else {
            rep(NA_real_, nrow(data))
        }
        bin_col[ok] <- b$mid
        data$.bin <- bin_col
        fill_col <- NULL
        if (!is.null(mapping$fill)) {
            fill_col <- .aesthetic_name(mapping$fill)
            if (!fill_col %in% colnames(data)) {
                stop("column `", fill_col, "` was not found in `data`",
                     call. = FALSE)
            }
        }
        by <- if (is.null(fill_col)) {
            data[".bin"]
        } else {
            data[c(".bin", fill_col)]
        }
        counts <- stats::aggregate(list(.count = rep(1L, nrow(data))),
                                   by = by, FUN = sum)
        counts <- counts[!is.na(counts$.bin), , drop = FALSE]
        new_mapping <- if (is.null(fill_col)) {
            ggplot2::aes(x = .data$.bin, y = .data$.count)
        } else {
            ggplot2::aes(x = .data$.bin, y = .data$.count,
                         fill = .data[[fill_col]])
        }
        args <- object$params
        if (is.null(args$width)) {
            args$width <- 0.8 * b$width
        }
        return(do.call(ggtree::facet_plot,
                       c(list(p = p, panel = object$panel, data = counts,
                              geom = ggplot2::geom_col, mapping = new_mapping,
                              align = "x"), args)))
    }

    args <- object$params
    if (is.null(args$width) && !is.null(object$binwidth)) {
        bw <- object$binwidth
        if (is.numeric(bw)) {
            args$width <- 0.8 * bw
        } else {
            ref <- data[[x_col]]
            ref <- ref[!is.na(ref)]
            if (length(ref)) {
                args$width <- 0.8 * .bin_time(ref, bw)$width
            }
        }
    }
    do.call(ggtree::facet_plot,
            c(list(p = p, panel = object$panel, data = data,
                   geom = ggplot2::geom_col, mapping = mapping, align = "x"),
              args))
}
