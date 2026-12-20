#' SNP-based transmission cluster assignment
#'
#' Performs hierarchical clustering on a SNP distance matrix and cuts the
#' tree at a given distance threshold to assign cases to clusters. The result
#' is a long table that can be joined to a tree with \code{%<+%} and passed to
#' [geom_cluster()] for highlighting.
#'
#' This is a thin convenience layer: distance computation is intentionally
#' left to dedicated tools (e.g. SNP matrices from a pipeline); only the
#' cluster assignment and tree integration live here.
#'
#' @param x a numeric SNP distance matrix (square) or a data frame coercible
#'   to one. Row/column names are used as case labels.
#' @param threshold SNP distance threshold for cutting the tree.
#' @param method linkage method passed to \code{stats::hclust()}.
#' @param cluster_prefix prefix for cluster IDs.
#' @return a data frame with columns \code{label} and \code{cluster}.
#' @export
#' @examples
#' d <- matrix(c(0, 1, 5, 9, 1, 0, 6, 10, 5, 6, 0, 4, 9, 10, 4, 0),
#'             nrow = 4, dimnames = list(letters[1:4], letters[1:4]))
#' snp_clusters(d, threshold = 5)
snp_clusters <- function(x, threshold = 5, method = "complete",
                         cluster_prefix = "cluster") {
    if (is.data.frame(x)) {
        x <- as.matrix(x)
    }
    if (!is.matrix(x) || nrow(x) != ncol(x) || !is.numeric(x)) {
        stop("`x` should be a square numeric SNP distance matrix", call. = FALSE)
    }
    if (anyNA(x)) {
        stop("`x` contains missing distances", call. = FALSE)
    }
    if (any(x < 0)) {
        stop("`x` contains negative distances", call. = FALSE)
    }
    if (!isTRUE(all.equal(x, t(x), check.attributes = FALSE))) {
        stop("`x` should be symmetric", call. = FALSE)
    }
    if (any(diag(x) != 0)) {
        stop("`x` should have a zero diagonal", call. = FALSE)
    }
    labels <- rownames(x)
    if (is.null(labels)) {
        labels <- as.character(seq_len(nrow(x)))
    }
    if (length(unique(labels)) != length(labels)) {
        stop("row names of `x` should be unique case labels", call. = FALSE)
    }
    if (!is.numeric(threshold) || length(threshold) != 1 || threshold < 0) {
        stop("`threshold` should be a non-negative number", call. = FALSE)
    }
    hc <- stats::hclust(stats::as.dist(x), method = method)
    cl <- stats::cutree(hc, h = threshold)
    data.frame(label = labels,
               cluster = paste0(cluster_prefix, "_", cl),
               stringsAsFactors = FALSE)
}

#' Highlight SNP-defined transmission clusters
#'
#' Computes the MRCA of each cluster from the tree data and highlights the
#' corresponding clade with [ggtree::geom_hilight()]. Clusters are assigned
#' with [snp_clusters()] or supplied directly as a column in the tree data.
#'
#' @param cluster name of the cluster column in the tree data.
#' @param mapping optional ggplot2 aesthetic mapping, merged over the
#'   default `aes(node = node, fill = cluster)`.
#' @param ... additional arguments passed to [ggtree::geom_hilight()], for
#'   example `alpha`.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
#' p <- ggtree::ggtree(tr)
#' p$data$cluster <- c("c1", "c1", "c2", "c2", "c1", "c1", "c2")
#' p + geom_cluster()
geom_cluster <- function(cluster = "cluster", mapping = NULL, ...) {
    structure(list(cluster = cluster, mapping = mapping,
                   params = list(...)), class = "cluster_layer")
}

#' @method ggplot_add cluster_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.cluster_layer <- function(object, plot, object_name, ...) {
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_cluster() can only be added to a ggtree plot", call. = FALSE)
    }
    cluster <- object$cluster
    if (!cluster %in% names(d)) {
        stop("column `", cluster, "` was not found in the tree data",
             call. = FALSE)
    }
    parent_index <- match(d$parent, d$node)
    path_to_root <- function(i) {
        out <- integer(0)
        k <- i
        repeat {
            out <- c(out, k)
            pk <- parent_index[k]
            if (is.na(pk) || pk == k) break
            k <- pk
            if (length(out) > nrow(d)) break
        }
        out
    }
    tips <- which(as.logical(d$isTip))
    vals <- as.character(d[[cluster]][tips])
    keep <- !is.na(vals) & vals != ""
    if (!any(keep)) {
        return(plot)
    }
    cl <- unique(vals[keep])
    mrca <- vapply(cl, function(g) {
        idx <- tips[vals == g]
        paths <- lapply(idx, path_to_root)
        common <- Reduce(intersect, paths)
        if (!length(common)) NA_integer_ else common[1]
    }, integer(1))
    tbl <- data.frame(cluster = cl, node = mrca)
    tbl <- tbl[!is.na(tbl$node), , drop = FALSE]
    if (!nrow(tbl)) {
        return(plot)
    }
    base <- ggplot2::aes(node = !!rlang::sym("node"),
                         fill = !!rlang::sym("cluster"))
    if (!is.null(object$mapping)) {
        base <- utils::modifyList(base, object$mapping)
    }
    layer <- do.call(ggtree::geom_hilight,
                     c(list(data = tbl, mapping = base), object$params))
    suppressMessages(plot + layer)
}
