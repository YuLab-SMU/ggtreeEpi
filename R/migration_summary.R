#' Summarise discrete state transitions
#'
#' Counts directed transitions between states of a discrete trait across tree
#' branches (parent to child). The result can be used to build transition
#' matrices or flow diagrams.
#'
#' This function is a thin wrapper around [ggtree::transition_summary()].
#'
#' @param x a treedata object, a ggtree plot or a tree data frame with
#'   `node` and `parent` columns.
#' @param trait name of the discrete trait column.
#' @param as_matrix logical; when `TRUE` return a matrix of transition counts
#'   with source states in rows and destination states in columns.
#' @return a data frame with columns `from`, `to`, `count` and `proportion`,
#'   sorted by decreasing count, or a count matrix when `as_matrix = TRUE`.
#' @export
#' @examples
#' file <- system.file("extdata", "nextstrain.json", "minimal_v2.json",
#'                     package = "treeio")
#' tr <- treeio::read.nextstrain.json(file)
#' migration_summary(tr, "region")
#' migration_summary(tr, "region", as_matrix = TRUE)
migration_summary <- function(x, trait, as_matrix = FALSE) {
    ggtree::transition_summary(x = x, trait = trait, as_matrix = as_matrix)
}

#' Draw a transition matrix as tiles
#'
#' A `+`-addable ggplot2 tile layer for a migration summary. It can be added
#' to an empty `ggplot()` or to another plot.
#'
#' @param data a data frame with columns `from`, `to` and `count`, or a count
#'   matrix with source states in rows and destination states in columns.
#' @param mapping optional ggplot2 aesthetic mapping. The default maps
#'   `x = to`, `y = from` and `fill = count`.
#' @param ... additional arguments passed to [ggplot2::geom_tile()].
#' @return a ggplot2 layer.
#' @export
#' @examples
#' file <- system.file("extdata", "nextstrain.json", "minimal_v2.json",
#'                     package = "treeio")
#' tr <- treeio::read.nextstrain.json(file)
#' ms <- migration_summary(tr, "region")
#' ggplot2::ggplot() + geom_migration_matrix(ms)
geom_migration_matrix <- function(data, mapping = NULL, ...) {
    if (is.matrix(data)) {
        if (!is.numeric(data)) {
            stop("`data` matrix should be numeric", call. = FALSE)
        }
        df <- as.data.frame(as.table(data), stringsAsFactors = FALSE)
        names(df) <- c("from", "to", "count")
        df$from <- as.character(df$from)
        df$to <- as.character(df$to)
        data <- df
    }
    if (!is.data.frame(data) ||
        !all(c("from", "to", "count") %in% colnames(data))) {
        stop("`data` should contain from, to and count columns", call. = FALSE)
    }
    if (is.null(mapping)) {
        mapping <- ggplot2::aes(x = .data$to, y = .data$from,
                                fill = .data$count)
    }
    ggplot2::geom_tile(data = data, mapping = mapping, ...)
}
