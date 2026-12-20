#' Sampling density over time aligned with the tree
#'
#' Counts sampled tips in successive time bins and adds a bar panel that
#' shares the x axis with the tree.
#'
#' @inheritParams facet_clade_freq
#' @param panel panel label.
#' @param ... additional arguments passed to [ggtree::facet_plot()].
#' @return the `ggtree` plot with an x-aligned sampling panel.
#' @export
#' @examples
#' \dontrun{
#' tr <- read.nextstrain.json(file, branch.length = "num_date")
#' p <- ggtree(tr, mrsd = max(tr@data$num_date), as.Date = TRUE)
#' facet_sampling(p, binwidth = "month")
#' }
facet_sampling <- function(p, time = NULL, binwidth = NULL,
                           panel = "Sampling", ...) {
    if (is.null(p$data) || !is.data.frame(p$data)) {
        stop("`p` should be a ggtree plot object", call. = FALSE)
    }
    td <- p$data
    tms <- .tip_time(td, time)
    tms <- tms[!is.na(tms)]
    if (!length(tms)) {
        stop("no non-missing tip times", call. = FALSE)
    }
    b <- .bin_time(tms, binwidth)
    df <- data.frame(bin = b$mid, stringsAsFactors = FALSE)
    counts <- stats::aggregate(list(count = rep(1L, nrow(df))),
                               by = list(bin = df$bin), FUN = length)
    counts <- counts[order(counts$bin), , drop = FALSE]
    args <- list(...)
    if (is.null(args$width)) {
        args$width <- b$width
    }
    do.call(ggtree::facet_plot,
            c(list(p = p, panel = panel, data = counts,
                   geom = ggplot2::geom_col,
                   mapping = ggplot2::aes(x = .data$bin, y = .data$count),
                   align = "x"),
              args))
}
