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
#' A `phylo` tree has a single root, so data with more than one index case
#' (more than one independent introduction) need a decision, controlled by
#' `multiple`. Real outbreak datasets often contain several introductions, in
#' which case `multiple = "forest"` keeps them apart and
#' `multiple = "attach"` joins them under an artificial root.
#'
#' @param x a data frame with one row per case.
#' @param case name of the case ID column.
#' @param infector name of the infector ID column. Missing, empty, self or
#'   unknown infectors mark an index case.
#' @param time name of the numeric time column, or `NULL` to use unit branch
#'   lengths. Times should not decrease from infector to infectee.
#' @param multiple what to do when the data contain more than one index case.
#'   `"error"` (default) stops with an error, `"attach"` adds an artificial
#'   root above the index cases and returns a single tree, and `"forest"`
#'   returns a `multiPhylo` list with one tree per introduction. An
#'   introduction with a single terminal case yields a one-tip tree, which
#'   `ggtree()` cannot draw; a warning is issued in that case.
#' @param root_label node label of the artificial root when
#'   `multiple = "attach"`. Defaults to an empty label.
#' @return a `phylo` object, or a `multiPhylo` list when
#'   `multiple = "forest"`. Terminal cases are tips and transmitting cases are
#'   internal nodes; the artificial root added by `multiple = "attach"` has
#'   zero-length branches to the index cases.
#' @export
#' @examples
#' cases <- data.frame(case = c("A", "B", "C", "D"),
#'                     infector = c(NA, "A", "B", "B"),
#'                     time = c(0, 1, 2, 3))
#' tr <- transmission_tree(cases)
#' ggtree::ggtree(tr) + ggtree::geom_tippoint() + ggtree::geom_nodelab()
#'
#' ## two independent introductions
#' two <- data.frame(case = c("A", "B", "X", "Y"),
#'                   infector = c(NA, "A", NA, "X"),
#'                   time = c(0, 1, 0, 1))
#' forest <- transmission_tree(two, multiple = "forest")
#' length(forest)
#' transmission_tree(two, multiple = "attach")
transmission_tree <- function(x, case = "case", infector = "infector",
                              time = "time",
                              multiple = c("error", "attach", "forest"),
                              root_label = "") {
    multiple <- match.arg(multiple)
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
    if (anyNA(ids) || any(!nzchar(ids))) {
        stop("case IDs should not be missing or empty", call. = FALSE)
    }
    if (length(ids) != length(unique(ids))) {
        stop("case IDs should be unique", call. = FALSE)
    }
    if (length(ids) < 2) {
        stop("at least two cases are needed for a transmission tree",
             call. = FALSE)
    }

    times <- .transmission_times(x, time, ids)

    known <- ids
    src[!nzchar(src)] <- NA_character_
    root_flag <- is.na(src) | src == ids | !src %in% known
    n_root <- sum(root_flag)
    if (n_root == 0L) {
        stop("no index case found: every case has a known infector, so the ",
             "transmission network contains a cycle", call. = FALSE)
    }
    if (n_root > 1L && multiple == "error") {
        stop("found ", n_root, " index case(s); exactly one is required by ",
             "default. Use `multiple = \"attach\"` to join them under an ",
             "artificial root or `multiple = \"forest\"` to return one tree ",
             "per introduction.", call. = FALSE)
    }

    src[root_flag] <- NA_character_
    children <- split(ids[!root_flag], src[!root_flag])
    roots <- ids[root_flag]

    ## every case must be reachable from some index case
    seen <- character(0)
    stack <- roots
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
    if (!is.null(times)) {
        for (i in seq_along(ids)) {
            if (is.na(src[i])) next
            if (times[[ids[i]]] < times[[src[i]]]) {
                stop("time decreases from infector to infectee for case: ",
                     ids[i], call. = FALSE)
            }
        }
    }

    if (n_root > 1L && multiple == "forest") {
        forest <- lapply(roots, function(r) {
            keep <- .transmission_descendants(r, children)
            .build_transmission_phylo(keep, children, times)
        })
        names(forest) <- roots
        small <- lengths(lapply(forest, function(z) z$tip.label)) < 2L
        if (any(small)) {
            warning("introduction(s) ", paste(names(forest)[small],
                    collapse = ", "), " have a single terminal case; a tree ",
                    "with one tip cannot be plotted by ggtree()",
                    call. = FALSE)
        }
        class(forest) <- "multiPhylo"
        return(forest)
    }

    if (n_root > 1L) {
        ## attach: an artificial root becomes the parent of every index case
        keep <- ids
        children[[.TRANSMISSION_ROOT_ID]] <- roots
        phy <- .build_transmission_phylo(
            keep, children, times,
            artificial = list(id = .TRANSMISSION_ROOT_ID, label = root_label,
                              children = roots))
        return(phy)
    }

    .build_transmission_phylo(ids, children, times)
}

## sentinel id for the artificial root added by multiple = "attach"
.TRANSMISSION_ROOT_ID <- "..root.."

## named numeric times, or NULL for unit branch lengths
.transmission_times <- function(x, time, ids) {
    if (is.null(time)) {
        return(NULL)
    }
    if (!time %in% colnames(x)) {
        stop("column `", time, "` was not found; use time = NULL for unit ",
             "branch lengths", call. = FALSE)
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
    times
}

## ids of `root` and everything below it
.transmission_descendants <- function(root, children) {
    out <- character(0)
    stack <- root
    while (length(stack)) {
        cur <- stack[length(stack)]
        stack <- stack[-length(stack)]
        if (cur %in% out) next
        out <- c(out, cur)
        kids <- children[[cur]]
        if (length(kids)) stack <- c(stack, kids)
    }
    out
}

## assemble a phylo object from an ancestry map
.build_transmission_phylo <- function(ids, children, times,
                                      artificial = NULL) {
    is_internal <- function(id) {
        kids <- children[[id]]
        !is.null(kids) && length(kids) > 0
    }
    all_ids <- if (is.null(artificial)) ids else c(artificial$id, ids)
    flags <- vapply(all_ids, is_internal, logical(1))
    internal <- all_ids[flags]
    tips <- all_ids[!flags]
    if (!length(tips)) {
        stop("the transmission tree has no terminal case", call. = FALSE)
    }
    starts <- if (is.null(artificial)) {
        .find_transmission_root(ids, children)
    } else {
        artificial$id
    }

    ## preorder so that internal nodes are numbered parent first
    pre <- character(0)
    stack <- starts
    while (length(stack)) {
        id <- stack[length(stack)]
        stack <- stack[-length(stack)]
        if (id %in% internal) pre <- c(pre, id)
        kids <- children[[id]]
        if (length(kids)) stack <- c(stack, rev(kids))
    }
    if (length(pre) != length(internal)) {
        stop("the infector table contains a cycle or disconnected cases",
             call. = FALSE)
    }

    ntip <- length(tips)
    node_id <- stats::setNames(rep(NA_integer_, length(all_ids)), all_ids)
    node_id[tips] <- seq_len(ntip)
    node_id[pre] <- ntip + seq_along(pre)

    node_label <- pre
    if (!is.null(artificial)) {
        node_label[pre == artificial$id] <- artificial$label
    }

    parent_ids <- rep(pre, lengths(children[pre]))
    child_ids <- unlist(children[pre], use.names = FALSE)
    edge <- cbind(unname(node_id[parent_ids]), unname(node_id[child_ids]))
    if (is.null(times)) {
        edge_length <- rep(1, nrow(edge))
    } else {
        edge_length <- unname(times[child_ids] - times[parent_ids])
        if (!is.null(artificial)) {
            edge_length[parent_ids == artificial$id] <- 0
        }
    }
    structure(list(edge = edge, edge.length = edge_length,
                   tip.label = tips, Nnode = length(pre),
                   node.label = node_label),
              class = "phylo")
}

.find_transmission_root <- function(ids, children) {
    parents <- unlist(children, use.names = FALSE)
    leftover <- ids[!ids %in% parents]
    if (length(leftover) != 1L) {
        stop("the transmission subgraph does not have a single root",
             call. = FALSE)
    }
    leftover
}
