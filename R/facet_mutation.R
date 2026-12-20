#' Mutation frequency over time
#'
#' Uses [treeio::mutation_states()] to reconstruct tip alleles from the
#' `branch_attrs` column of a Nextstrain JSON tree and plots the frequency of
#' each alternative allele over time in a panel sharing the tree x axis.
#'
#' A mutation label has the form `gene:REFposALT` (for example `HA:A1G`).
#'
#' @param genes optional character vector of gene names to keep.
#' @param sites optional sites to keep. Use numeric positions or character
#'   site labels such as `"HA:1"` or `"MP:2"`.
#' @param time name of the column with the time of each tip, as in
#'   [facet_clade_freq()]. If `NULL`, the tip x coordinate is used.
#' @param binwidth bin width, as in [facet_clade_freq()].
#' @param panel panel label.
#' @param ... additional arguments passed to [ggtree::facet_plot()], for
#'   example graphical parameters for the line layer.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' file <- system.file("extdata", "nextstrain.json", "mutations_v2.json",
#'                     package = "treeio")
#' tr <- treeio::read.nextstrain.json(file)
#' p <- ggtree::ggtree(tr)
#' p + facet_mutation_freq(binwidth = 0.5)
facet_mutation_freq <- function(genes = NULL, sites = NULL, time = NULL,
                                binwidth = NULL,
                                panel = "Mutation frequency", ...) {
    structure(list(genes = genes, sites = sites, time = time,
                   binwidth = binwidth, panel = panel,
                   params = list(...)), class = "mutation_freq_layer")
}

.mutation_tip_data <- function(plot, time = NULL, binwidth = NULL) {
    td <- plot$data
    if (is.null(td) || !is.data.frame(td)) {
        stop("the plot should contain ggtree tree data", call. = FALSE)
    }
    tips <- td[td$isTip, , drop = FALSE]
    tms <- .tip_time(td, time)
    keep <- !is.na(tms)
    if (!any(keep)) {
        stop("no tip has a non-missing time", call. = FALSE)
    }
    b <- .bin_time(tms[keep], binwidth)
    data.frame(label = tips$label[keep], .bin = b$mid,
               stringsAsFactors = FALSE)
}

.new_colour_scale <- function(p) {
    ## ggnewscale calls ggplot_build() when the plot has no explicit colour
    ## scale.  For ggtree objects that dispatches to ggtree's cached
    ## ggplot_build() method and can reuse a build from a sibling plot sharing
    ## the same plot environment.  Build a plain ggplot here instead.
    cls <- class(p)
    class(p) <- setdiff(cls, "ggtree")
    p <- p + ggnewscale::new_scale_colour()
    class(p) <- cls
    p
}

.filter_mutation_sites <- function(states, sites) {
    if (is.null(sites)) {
        return(states)
    }
    key <- ifelse(is.na(states$gene) | states$gene == "",
                  as.character(states$position),
                  paste0(states$gene, ":", states$position))
    keep <- if (is.numeric(sites)) {
        states$position %in% sites
    } else {
        key %in% sites
    }
    states[keep, , drop = FALSE]
}

#' @method ggplot_add mutation_freq_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.mutation_freq_layer <- function(object, plot, object_name, ...) {
    p <- plot
    td <- p$data
    if (is.null(td) || !is.data.frame(td)) {
        stop("facet_mutation_freq() can only be added to a ggtree plot",
             call. = FALSE)
    }
    tip_time <- .mutation_tip_data(p, object$time, object$binwidth)
    states <- treeio::mutation_states(td, genes = object$genes)
    states <- .filter_mutation_sites(states, object$sites)
    if (!nrow(states)) {
        stop("no mutation sites found", call. = FALSE)
    }
    states <- states[!is.na(states$reference) & !is.na(states$state) &
                     states$state != states$reference, , drop = FALSE]
    if (!nrow(states)) {
        stop("no alternative alleles found to plot", call. = FALSE)
    }
    states$mutation <- ifelse(
        is.na(states$gene) | states$gene == "",
        paste0(states$reference, states$position, states$state),
        paste0(states$gene, ":", states$reference, states$position,
               states$state))
    dat <- merge(states, tip_time, by = "label")
    if (!nrow(dat)) {
        stop("no mutation states matched the tips with time", call. = FALSE)
    }
    totals <- stats::aggregate(list(total = rep(1L, nrow(tip_time))),
                               by = list(.bin = tip_time$.bin), FUN = sum)
    cnt <- stats::aggregate(list(count = rep(1L, nrow(dat))),
                            by = list(.bin = dat$.bin,
                                      mutation = dat$mutation), FUN = sum)
    cnt <- merge(cnt, totals, by = ".bin")
    cnt$freq <- cnt$count / cnt$total
    p <- .new_colour_scale(p)
    do.call(ggtree::facet_plot,
            c(list(p = p, panel = object$panel, data = cnt,
                   geom = ggplot2::geom_line,
                   mapping = ggplot2::aes(x = .data$.bin, y = .data$freq,
                                          colour = .data$mutation),
                   align = "x"), object$params))
}

#' Site entropy over time
#'
#' Computes Shannon entropy of the tip alleles at every variable site in each
#' time bin and draws the trajectories in a panel sharing the tree x axis.
#' Tip alleles are reconstructed from the `branch_attrs` column with
#' [treeio::mutation_states()].
#'
#' @inheritParams facet_mutation_freq
#' @param base logarithm base for Shannon entropy, default 2 (bits).
#' @param panel panel label.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' file <- system.file("extdata", "nextstrain.json", "mutations_v2.json",
#'                     package = "treeio")
#' tr <- treeio::read.nextstrain.json(file)
#' p <- ggtree::ggtree(tr)
#' p + facet_entropy(binwidth = 0.5)
facet_entropy <- function(genes = NULL, sites = NULL, time = NULL,
                          binwidth = NULL, base = 2,
                          panel = "Entropy", ...) {
    structure(list(genes = genes, sites = sites, time = time,
                   binwidth = binwidth, base = base, panel = panel,
                   params = list(...)), class = "entropy_layer")
}

#' @method ggplot_add entropy_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.entropy_layer <- function(object, plot, object_name, ...) {
    p <- plot
    td <- p$data
    if (is.null(td) || !is.data.frame(td)) {
        stop("facet_entropy() can only be added to a ggtree plot",
             call. = FALSE)
    }
    if (!is.numeric(object$base) || object$base <= 0 || object$base == 1) {
        stop("`base` should be a positive number other than 1", call. = FALSE)
    }
    tip_time <- .mutation_tip_data(p, object$time, object$binwidth)
    states <- treeio::mutation_states(td, genes = object$genes)
    states <- .filter_mutation_sites(states, object$sites)
    states <- states[!is.na(states$state), , drop = FALSE]
    if (!nrow(states)) {
        stop("no mutation states found", call. = FALSE)
    }
    dat <- merge(states, tip_time, by = "label")
    if (!nrow(dat)) {
        stop("no mutation states matched the tips with time", call. = FALSE)
    }
    cnt <- stats::aggregate(
        list(count = rep(1L, nrow(dat))),
        by = list(.bin = dat$.bin, gene = dat$gene,
                  position = dat$position, state = dat$state),
        FUN = sum)
    tot <- stats::aggregate(
        list(total = cnt$count),
        by = list(.bin = cnt$.bin, gene = cnt$gene,
                  position = cnt$position),
        FUN = sum)
    cnt <- merge(cnt, tot, by = c(".bin", "gene", "position"))
    cnt$p <- cnt$count / cnt$total
    cnt$term <- ifelse(cnt$p > 0, -cnt$p * log(cnt$p, base = object$base), 0)
    ent <- stats::aggregate(
        list(entropy = cnt$term),
        by = list(.bin = cnt$.bin, gene = cnt$gene,
                  position = cnt$position),
        FUN = sum)
    ent$site <- ifelse(is.na(ent$gene) | ent$gene == "",
                       as.character(ent$position),
                       paste0(ent$gene, ":", ent$position))
    p <- .new_colour_scale(p)
    do.call(ggtree::facet_plot,
            c(list(p = p, panel = object$panel, data = ent,
                   geom = ggplot2::geom_line,
                   mapping = ggplot2::aes(x = .data$.bin, y = .data$entropy,
                                          colour = .data$site),
                   align = "x"), object$params))
}
