#' Draw discrete state transitions along branches
#'
#' Draws an arrow along each branch whose state differs between the parent
#' node and the child node. Internal nodes must carry the state as well as the
#' tips, for example from ancestral state reconstruction or from the node
#' attributes of a Nextstrain JSON tree.
#'
#' The layer supports the rectangular, circular, fan and inward circular
#' layouts.
#'
#' This function is a thin wrapper around [ggtree::geom_transition()].
#'
#' @param trait name of the column in the tree data with the discrete state.
#' @param mapping optional ggplot2 aesthetic mapping. The data has columns
#'   `.from` and `.to` which can be mapped, e.g. `aes(color = .from)`.
#'   When `prob` is supplied, `.support` is also available. Coordinates
#'   `x`, `xend`, `y`, `yend` are always supplied.
#' @param ... additional arguments passed to [ggplot2::geom_segment()] or
#'   [ggplot2::geom_curve()].
#' @param geom one of `"segment"` (default) or `"curve"`.
#' @param curvature curvature of the curve when `geom = "curve"`.
#' @param arrow arrow specification, see [grid::arrow()]. Use `NULL` for no
#'   arrow head.
#' @param prob optional name of a column in the tree data with the support or
#'   probability of the state at each node. Only transitions with
#'   `prob >= min_prob` are drawn.
#' @param min_prob minimum support when `prob` is supplied.
#' @param label logical; annotate the new state at the end of each transition.
#' @param label_args optional list of additional arguments passed to
#'   [ggplot2::geom_text()].
#' @return a layer that can be added to a `ggtree` plot.
#' @export
#' @examples
#' file <- system.file("extdata", "nextstrain.json", "minimal_v2.json",
#'                     package = "treeio")
#' tr <- treeio::read.nextstrain.json(file)
#' ggtree::ggtree(tr) + geom_migration("region")
geom_migration <- function(trait, mapping = NULL, ...,
                           geom = c("segment", "curve"), curvature = 0.2,
                           arrow = grid::arrow(length = grid::unit(0.15, "cm"),
                                               type = "closed"),
                           prob = NULL, min_prob = 0,
                           label = FALSE, label_args = list()) {
    ggtree::geom_transition(trait = trait, mapping = mapping, ...,
                            geom = geom, curvature = curvature,
                            arrow = arrow, prob = prob, min_prob = min_prob,
                            label = label, label_args = label_args)
}
