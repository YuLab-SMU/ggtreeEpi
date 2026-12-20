#' Draw discrete state transitions along branches
#'
#' Draws an arrow along each branch whose state differs between the parent
#' node and the child node. Internal nodes must carry the state as well as the
#' tips, for example from ancestral state reconstruction or from the node
#' attributes of a Nextstrain JSON tree.
#'
#' This layer currently supports the rectangular tree layout only.
#'
#' @param trait name of the column in the tree data with the discrete state.
#' @param mapping optional ggplot2 aesthetic mapping. The data has columns
#'   `.from` and `.to` which can be mapped, e.g. `aes(color = .from)`.
#'   Coordinates `x`, `xend`, `y`, `yend` are always supplied.
#' @param ... additional arguments passed to [ggplot2::geom_segment()].
#' @param arrow arrow specification, see [grid::arrow()]. Use `NULL` for no
#'   arrow head.
#' @return a layer that can be added to a `ggtree` plot.
#' @export
#' @examples
#' \dontrun{
#' tr <- read.nextstrain.json(file)
#' p <- ggtree(tr)
#' p + geom_migration("region")
#' }
geom_migration <- function(trait, mapping = NULL, ...,
                           arrow = grid::arrow(length = grid::unit(0.15, "cm"),
                                               type = "closed")) {
    structure(list(trait = trait, mapping = mapping,
                   params = list(...), arrow = arrow),
              class = "migration_layer")
}

#' @method ggplot_add migration_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.migration_layer <- function(object, plot, object_name, ...) {
    layout <- .tree_layout(plot)
    if (!is.null(layout) && layout != "rectangular") {
        stop("geom_migration() currently supports the rectangular layout only",
             call. = FALSE)
    }
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("`plot` should be a ggtree plot object", call. = FALSE)
    }
    trait <- object$trait
    if (!trait %in% names(d)) {
        stop("column `", trait, "` was not found in the tree data", call. = FALSE)
    }
    state <- d[[trait]]
    parent_index <- match(d$parent, d$node)
    parent_state <- state[parent_index]
    root <- is.na(parent_index) | d$parent == d$node
    changed <- !root &
               !is.na(state) & !is.na(parent_state) &
               as.character(state) != as.character(parent_state)
    if (!any(changed)) {
        return(plot)
    }
    seg <- data.frame(
        x = d$x[parent_index[changed]],
        xend = d$x[changed],
        y = d$y[changed],
        yend = d$y[changed],
        .from = parent_state[changed],
        .to = state[changed],
        stringsAsFactors = FALSE
    )
    if (".panel" %in% names(d)) {
        seg$.panel <- factor("Tree", levels = levels(d$.panel))
    }
    mapping <- ggplot2::aes(x = .data$x, xend = .data$xend,
                            y = .data$y, yend = .data$yend)
    if (is.null(object$mapping)) {
        mapping <- ggplot2::aes(x = .data$x, xend = .data$xend,
                                y = .data$y, yend = .data$yend,
                                color = .data$.to)
    } else {
        mapping <- utils::modifyList(mapping, object$mapping)
    }
    params <- c(list(data = seg, mapping = mapping, arrow = object$arrow),
                object$params)
    layer <- do.call(ggplot2::geom_segment, params)
    ggplot2::ggplot_add(layer, plot, object_name, ...)
}
