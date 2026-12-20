#' Clade frequency over time aligned with the tree
#'
#' Computes the proportion of sampled tips belonging to each clade in
#' successive time bins and adds the result as a panel sharing the x axis
#' with the tree (through [ggtree::facet_plot()] with `align = "x"`).
#'
#' The clade of a tip is its own value in `clade`; if a tip has no value, the
#' value of its nearest ancestor is used. This matches trees in which clade
#' membership is annotated on internal nodes as well as tips (e.g. Nextstrain
#' node attributes).
#'
#' @param p a `ggtree` plot object.
#' @param clade name of the column in `p$data` with the clade assignment.
#' @param time name of the column with the time of each tip. If `NULL`
#'   (default) the x coordinate of the tips is used, which is the sampling time
#'   for a time-scaled tree produced by `ggtree(..., mrsd = ..., as.Date = TRUE)`
#'   or `ggtree(..., as.Date = TRUE)` with decimal-year branch lengths. For a
#'   tree not scaled to time, pass a tip date column here.
#' @param binwidth bin width. For a `Date` time vector one of `"day"`, `"week"`,
#'   `"month"` (default), `"quarter"`, `"year"`, or a number of days. For a
#'   numeric (decimal-year) time vector a number in years; default `0.25`.
#' @param normalize logical; stack bars to proportions (default `TRUE`) or
#'   plot raw counts.
#' @param panel panel label.
#' @param ... additional arguments passed to [ggtree::facet_plot()], such as
#'   `width` or ggplot2 layer parameters. `width` defaults to the bin width.
#' @return the `ggtree` plot with an x-aligned clade-frequency panel.
#' @export
#' @examples
#' \dontrun{
#' tr <- read.nextstrain.json(file, branch.length = "num_date")
#' tr$meta <- NULL
#' p <- ggtree(tr, mrsd = max(tr@data$num_date), as.Date = TRUE)
#' facet_clade_freq(p, clade = "clade_membership")
#' }
facet_clade_freq <- function(p, clade, time = NULL, binwidth = NULL,
                             normalize = TRUE, panel = "Clade frequency", ...) {
    if (is.null(p$data) || !is.data.frame(p$data)) {
        stop("`p` should be a ggtree plot object", call. = FALSE)
    }
    td <- p$data
    tips <- td[td$isTip, , drop = FALSE]
    state <- .nearest_tip_state(td, clade)
    tms <- .tip_time(td, time)
    if (length(tms) != nrow(tips)) {
        stop("the number of time values does not match the tips", call. = FALSE)
    }
    keep <- !is.na(tms) & !is.na(state)
    if (any(!keep)) {
        warning(sum(!keep), " tip(s) without a clade assignment or time were dropped",
                call. = FALSE)
    }
    if (!any(keep)) {
        stop("no tips have both a clade assignment and a time", call. = FALSE)
    }
    b <- .bin_time(tms[keep], binwidth)
    df <- data.frame(bin = b$mid, clade = state[keep], stringsAsFactors = FALSE)
    counts <- stats::aggregate(list(count = rep(1L, nrow(df))),
                               by = list(bin = df$bin, clade = df$clade),
                               FUN = length)
    counts$clade <- factor(counts$clade, levels = sort(unique(state[keep])))
    counts <- counts[order(counts$bin, counts$clade), , drop = FALSE]
    pos <- if (normalize) "fill" else "stack"
    args <- list(...)
    if (is.null(args$width)) {
        args$width <- b$width
    }
    if (is.null(args$position)) {
        args$position <- pos
    }
    do.call(ggtree::facet_plot,
            c(list(p = p, panel = panel, data = counts,
                   geom = ggplot2::geom_col,
                   mapping = ggplot2::aes(x = .data$bin, y = .data$count,
                                          fill = .data$clade),
                   align = "x"),
              args))
}
