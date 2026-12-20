#' Sampling density over time aligned with the tree
#'
#' Counts sampled tips in successive time bins and adds a bar panel that
#' shares the x axis with the tree.
#'
#' @inheritParams facet_clade_freq
#' @param panel panel label.
#' @param ... additional arguments passed to [ggtree::facet_plot()].
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' \dontrun{
#' p <- ggtree(tr, mrsd = mrsd, as.Date = TRUE)
#' p + facet_sampling(binwidth = "month")
#' }
facet_sampling <- function(time = NULL, binwidth = NULL,
                           panel = "Sampling", ...) {
    structure(list(time = time, binwidth = binwidth, panel = panel,
                   params = list(...)), class = "sampling_layer")
}

#' @method ggplot_add sampling_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.sampling_layer <- function(object, plot, object_name, ...) {
    p <- plot
    if (is.null(p$data) || !is.data.frame(p$data)) {
        stop("facet_sampling() can only be added to a ggtree plot", call. = FALSE)
    }
    td <- p$data
    tms <- .tip_time(td, object$time)
    tms <- tms[!is.na(tms)]
    if (!length(tms)) {
        stop("no non-missing tip times", call. = FALSE)
    }
    b <- .bin_time(tms, object$binwidth)
    df <- data.frame(bin = b$mid, stringsAsFactors = FALSE)
    counts <- stats::aggregate(list(count = rep(1L, nrow(df))),
                               by = list(bin = df$bin), FUN = length)
    counts <- counts[order(counts$bin), , drop = FALSE]
    args <- object$params
    if (is.null(args$width)) {
        args$width <- 0.8 * b$width
    }
    do.call(ggtree::facet_plot,
            c(list(p = p, panel = object$panel, data = counts,
                   geom = ggplot2::geom_col,
                   mapping = ggplot2::aes(x = .data$bin, y = .data$count),
                   align = "x"),
              args))
}
