.migration_tree_data <- function(x) {
    if (inherits(x, "treedata")) {
        return(as.data.frame(treeio::as_tibble(x)))
    }
    if (is.data.frame(x)) {
        if (!all(c("node", "parent") %in% colnames(x))) {
            stop("tree data should contain node and parent columns",
                 call. = FALSE)
        }
        return(x)
    }
    if (inherits(x, "ggtree") || inherits(x, "ggplot")) {
        d <- x$data
        if (is.data.frame(d)) return(d)
    }
    stop("`x` should be a treedata object, a ggtree plot or a tree data frame",
         call. = FALSE)
}

#' Summarise discrete state transitions
#'
#' Counts directed transitions between states of a discrete trait across tree
#' branches (parent to child). The result can be used to build transition
#' matrices or flow diagrams.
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
    d <- .migration_tree_data(x)
    if (!trait %in% colnames(d)) {
        stop("column `", trait, "` was not found in the tree data",
             call. = FALSE)
    }
    state <- d[[trait]]
    parent_index <- match(d$parent, d$node)
    root <- is.na(parent_index) | d$parent == d$node
    changed <- !root &
               !is.na(state) & !is.na(state[parent_index]) &
               as.character(state) != as.character(state[parent_index])
    from <- as.character(state[parent_index[changed]])
    to <- as.character(state[changed])
    if (!length(from)) {
        if (as_matrix) {
            return(matrix(integer(0), nrow = 0, ncol = 0))
        }
        return(data.frame(from = character(0), to = character(0),
                          count = integer(0), proportion = numeric(0),
                          stringsAsFactors = FALSE))
    }
    tab <- as.data.frame(table(from = from, to = to),
                         stringsAsFactors = FALSE)
    names(tab)[3] <- "count"
    tab <- tab[tab$count > 0, , drop = FALSE]
    tab <- tab[order(-tab$count, tab$from, tab$to), , drop = FALSE]
    tab$proportion <- tab$count / sum(tab$count)
    rownames(tab) <- NULL
    if (as_matrix) {
        return(as.matrix(stats::xtabs(count ~ from + to, data = tab)))
    }
    tab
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
