#' Build a transmission tree from case and infector data
#'
#' Converts a case table with infector and, optionally, infection/sampling
#' times into a `phylo` tree that can be plotted with `ggtree()`. Cases that
#' infect others become internal nodes (with their case IDs stored in
#' `node.label`), while terminal cases are tips. When `time` is supplied,
#' branch lengths equal the time difference between infector and infectee.
#'
#' This is a generic converter: results from `outbreaker2`, `TransPhylo` and
#' similar tools can be reshaped to columns `case`, `infector` and `time` before
#' calling it.
#'
#' @param x a data frame with one row per case.
#' @param case name of the case ID column.
#' @param infector name of the infector ID column. Missing, empty, self or
#'   unknown infectors mark the root; exactly one root is required.
#' @param time name of the numeric time column, or `NULL` to use unit branch
#'   lengths. Times should not decrease from infector to infectee.
#' @return a `phylo` object with terminal cases as tips and transmitting cases
#'   as internal nodes.
#' @export
#' @examples
#' cases <- data.frame(case = c("A", "B", "C", "D"),
#'                     infector = c(NA, "A", "B", "B"),
#'                     time = c(0, 1, 2, 3))
#' tr <- transmission_tree(cases)
#' ggtree::ggtree(tr) + ggtree::geom_tippoint() + ggtree::geom_nodelab()
transmission_tree <- function(x, case = "case", infector = "infector",
                              time = "time") {
    if (!is.data.frame(x)) {
        stop("`x` should be a data frame", call. = FALSE)
    }
    if (!case %in% colnames(x)) {
        stop("column `", case, "` was not found", call. = FALSE)
    }
    if (!infector %in% colnames(x)) {
        stop("column `", infector, "` was not found", call. = FALSE)
    }
    ids <- as.character(x[[case]])
    src <- as.character(x[[infector]])
    if (length(ids) == 0) {
        stop("`x` contains no cases", call. = FALSE)
    }
    if (length(ids) != length(unique(ids))) {
        stop("case IDs should be unique", call. = FALSE)
    }
    if (length(ids) < 2) {
        stop("at least two cases are needed for a transmission tree",
             call. = FALSE)
    }
    known <- ids
    src[!nzchar(src)] <- NA_character_
    root_flag <- is.na(src) | src == ids | !src %in% known
    if (sum(root_flag) != 1L) {
        stop("exactly one root case is required; found ", sum(root_flag),
             call. = FALSE)
    }
    root <- ids[root_flag]
    src[root_flag] <- NA_character_
    if (any(!is.na(src) & src == ids)) {
        stop("a case cannot be its own infector", call. = FALSE)
    }
    times <- NULL
    if (!is.null(time)) {
        if (!time %in% colnames(x)) {
            stop("column `", time, "` was not found; use time = NULL for unit branch lengths",
                 call. = FALSE)
        }
        times <- x[[time]]
        if (inherits(times, "Date") || inherits(times, "POSIXt")) {
            times <- as.numeric(as.Date(times))
        } else if (!is.numeric(times)) {
            stop("`time` should be numeric or Date", call. = FALSE)
        }
        names(times) <- ids
        if (anyNA(times)) {
            stop("missing time for case(s): ",
                 paste(ids[is.na(times)], collapse = ", "), call. = FALSE)
        }
    }

    children <- split(ids[!root_flag], src[!root_flag])
    ## guard against cycles: every non-root case must be reachable from root
    seen <- character(0)
    stack <- root
    while (length(stack)) {
        cur <- stack[length(stack)]
        stack <- stack[-length(stack)]
        if (cur %in% seen) next
        seen <- c(seen, cur)
        kids <- children[[cur]]
        if (length(kids)) stack <- c(stack, kids)
    }
    if (length(seen) != length(ids)) {
        stop("the infector table contains a cycle or disconnected cases",
             call. = FALSE)
    }

    is_leaf <- !vapply(ids, function(id) {
        kids <- children[[id]]
        !is.null(kids) && length(kids) > 0
    }, logical(1))
    leaf_ids <- ids[is_leaf]
    internal_ids <- ids[!is_leaf]
    ## deterministic preorder of internal nodes, with root first
    pre <- character(0)
    stack <- root
    while (length(stack)) {
        id <- stack[length(stack)]
        stack <- stack[-length(stack)]
        if (id %in% internal_ids) pre <- c(pre, id)
        kids <- children[[id]]
        if (length(kids)) stack <- c(stack, rev(kids))
    }
    if (!is.null(times)) {
        ## validate non-decreasing time along edges
        for (i in seq_along(ids)) {
            if (is.na(src[i])) next
            if (times[[ids[i]]] < times[[src[i]]]) {
                stop("time decreases from infector to infectee for case: ",
                     ids[i], call. = FALSE)
            }
        }
    }

    ntip <- length(leaf_ids)
    node_id <- stats::setNames(seq_along(ids), ids)
    node_id[leaf_ids] <- seq_len(ntip)
    node_id[pre] <- ntip + seq_along(pre)
    node_label <- if (length(pre)) pre else NULL
    edge <- matrix(integer(0), ncol = 2)
    edge_length <- numeric(0)
    if (any(!root_flag)) {
        child_ids <- ids[!root_flag]
        parent_ids <- src[!root_flag]
        edge <- cbind(node_id[parent_ids], node_id[child_ids])
        if (!is.null(times)) {
            edge_length <- as.numeric(times[child_ids] - times[parent_ids])
        } else {
            edge_length <- rep(1, nrow(edge))
        }
    }
    phy <- structure(list(edge = edge, edge.length = edge_length,
                          tip.label = leaf_ids, Nnode = length(pre),
                          node.label = node_label),
                     class = "phylo")
    phy
}
