#' Draw mutation labels on branches
#'
#' Reads the `branch_attrs` list-column produced by
#' [treeio::read.nextstrain.json()] and draws the mutations on the branches
#' where they occur. Labels are placed at the midpoint of each branch and
#' multiple mutations on the same branch are combined with `sep`.
#'
#' The layer supports the rectangular, circular, fan and inward circular
#' layouts.
#'
#' @param gene optional gene name(s) to show. By default mutations from all
#'   genes are shown and prefixed by the gene name.
#' @param sep separator used to combine multiple mutations on one branch.
#' @param ... additional arguments passed to [ggplot2::geom_text()].
#' @return a layer that can be added to a `ggtree` plot.
#' @export
#' @examples
#' file <- system.file("extdata", "nextstrain.json", "mutations_v2.json",
#'                     package = "treeio")
#' tr <- treeio::read.nextstrain.json(file)
#' ggtree::ggtree(tr) + geom_mutation()
geom_mutation <- function(gene = NULL, sep = ", ", ...) {
    structure(list(gene = gene, sep = sep, params = list(...)),
              class = "mutation_layer")
}

#' @method ggplot_add mutation_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.mutation_layer <- function(object, plot, object_name, ...) {
    layout <- .tree_layout(plot)
    layouts <- c("rectangular", "circular", "fan", "inward_circular")
    if (!is.null(layout) && !layout %in% layouts) {
        stop("geom_mutation() supports rectangular, circular, fan and inward_circular layouts",
             call. = FALSE)
    }
    d <- plot$data
    if (is.null(d) || !is.data.frame(d)) {
        stop("geom_mutation() can only be added to a ggtree plot", call. = FALSE)
    }
    if (!"branch_attrs" %in% colnames(d)) {
        stop("the tree data has no `branch_attrs` column; read a Nextstrain JSON file with treeio::read.nextstrain.json()",
             call. = FALSE)
    }
    parent_index <- match(d$parent, d$node)
    root <- is.na(parent_index) | d$parent == d$node

    extract_mutation <- function(i) {
        ba <- d$branch_attrs[[i]]
        if (is.null(ba)) return(character(0))
        muts <- ba$mutations
        if (is.null(muts) || !length(muts)) return(character(0))
        if (!is.null(object$gene)) {
            if (is.null(names(muts))) return(character(0))
            muts <- muts[names(muts) %in% object$gene]
            if (!length(muts)) return(character(0))
        }
        genes <- names(muts)
        if (is.null(genes) || (length(object$gene) == 1L)) {
            return(unlist(muts, use.names = FALSE))
        }
        unlist(Map(function(g, v) paste0(g, ":", v), genes, muts),
               use.names = FALSE)
    }
    labels <- lapply(seq_len(nrow(d)), function(i) {
        if (root[i]) return(character(0))
        extract_mutation(i)
    })
    has_mut <- vapply(labels, length, integer(1)) > 0
    if (!any(has_mut)) {
        warning("no mutations were found to label", call. = FALSE)
        return(plot)
    }
    index <- which(has_mut)
    if (inherits(d$x, "Date")) {
        xmid <- as.Date((as.numeric(d$x[parent_index[index]]) +
                         as.numeric(d$x[index])) / 2, origin = "1970-01-01")
    } else {
        xmid <- (d$x[parent_index[index]] + d$x[index]) / 2
    }
    lab <- vapply(labels[index], function(z) paste(z, collapse = object$sep),
                  character(1))
    label_data <- data.frame(x = xmid, y = d$y[index], label = lab,
                             stringsAsFactors = FALSE)
    if (".panel" %in% colnames(d)) {
        label_data$.panel <- factor("Tree", levels = levels(d$.panel))
    }
    params <- list(data = label_data,
                   mapping = ggplot2::aes(x = .data$x, y = .data$y,
                                          label = .data$label),
                   size = 2.5, vjust = -0.4, hjust = 0.5,
                   inherit.aes = FALSE)
    if (length(object$params)) {
        params <- utils::modifyList(params, object$params)
    }
    layer <- do.call(ggplot2::geom_text, params)
    ggplot2::ggplot_add(layer, plot, object_name, ...)
}
