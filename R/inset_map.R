#' Add a geographic map inset to a ggtree plot
#'
#' Places a geographic map at a node of the tree or at a position in the
#' plotting panel using [ggtree::inset()] or [ggpp::geom_plot_npc()].
#' The map can be an `sf` object, a data frame of longitudes and latitudes,
#' or any ggplot2 object (for example a pre-built map plot).
#'
#' The inset geometry (map, node or panel position, size and offsets) is
#' recorded on the returned plot so that [geom_tip_link()] can connect tips to
#' points inside the map without repeating these arguments.
#'
#' @param map an `sf`/`sfc` object, a data frame with coordinate columns, or a
#'   ggplot2 object.
#' @param node node number at which to place the inset, or `NULL` to place the
#'   inset at a panel position given by `position`.
#' @param width,height relative size of the inset as a fraction of the panel
#'   width and height.
#' @param position panel position used when `node = NULL`: one of `"topleft"`,
#'   `"top"`, `"topright"`, `"left"`, `"center"`, `"right"`, `"bottomleft"`,
#'   `"bottom"`, `"bottomright"`, or a numeric vector of length two giving the
#'   centre in npc coordinates. Defaults to `"topright"`.
#' @param reserve reserve space for the map on one side of the tree (`"right"`
#'   or `"left"`) by expanding the x axis, producing a side-by-side tree/map
#'   layout. Defaults to `"none"` (the map is placed over the plotting panel).
#'   Cannot be combined with a node-anchored inset.
#' @param hjust,vjust offsets of the inset centre from the node, as in
#'   [ggtree::inset()]. Ignored when `position` is used.
#' @param x one of `"node"` (default), `"branch"` or `"edge"`; where the
#'   inset is anchored. Used when `node` is not `NULL`.
#' @param reverse_x,reverse_y logical; reverse the inset coordinates, as in
#'   [ggtree::inset()]. Used when `node` is not `NULL`.
#' @param lon,lat column names with coordinates when `map` is a data frame.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' \dontrun{
#' p <- ggtree(tr)
#' p + inset_map(map, node = 1, width = 0.2, height = 0.2) + geom_tip_link()
#'
#' ## place the map beside the tree instead of on a node
#' p + inset_map(map, width = 0.3, height = 0.25,
#'               position = "right", reserve = "right") + geom_tip_link()
#' }
inset_map <- function(map, node = NULL, width = 0.2, height = 0.2,
                      position = NULL, reserve = c("none", "left", "right"),
                      hjust = 0, vjust = 0, x = "node",
                      reverse_x = FALSE, reverse_y = FALSE,
                      lon = "lon", lat = "lat") {
    structure(list(map = map, node = node, width = width, height = height,
                   position = position, reserve = reserve, hjust = hjust,
                   vjust = vjust, x = x, reverse_x = reverse_x,
                   reverse_y = reverse_y, lon = lon, lat = lat),
              class = "map_layer")
}

#' @method ggplot_add map_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.map_layer <- function(object, plot, object_name, ...) {
    tree_view <- plot
    width <- object$width
    height <- object$height
    reserve <- match.arg(object$reserve, c("none", "left", "right"))
    if (width <= 0 || width > 1 || height <= 0 || height > 1) {
        stop("`width` and `height` should be in the range (0, 1]", call. = FALSE)
    }
    if (reserve != "none" && !is.null(object$node)) {
        stop("`reserve` cannot be combined with a node-anchored inset",
             call. = FALSE)
    }
    map_plot <- .as_map_plot(object$map, lon = object$lon, lat = object$lat)

    if (is.null(object$node)) {
        position <- object$position
        if (reserve != "none") {
            if (is.null(position)) {
                position <- reserve
            }
            if (is.character(position) &&
                !grepl(reserve, position, fixed = TRUE)) {
                stop("`position` should be on the ", reserve,
                     " side when `reserve` is used", call. = FALSE)
            }
            xvals <- tree_view$data$x
            if (!is.numeric(xvals) && !inherits(xvals, "Date")) {
                stop("a numeric or Date x coordinate is required for `reserve`",
                     call. = FALSE)
            }
            rng <- as.numeric(range(xvals, na.rm = TRUE))
            span <- diff(rng)
            if (span <= 0) {
                stop("cannot reserve space when the tree x range has zero width",
                     call. = FALSE)
            }
            frac <- min(0.85, width + 0.08)
            extra <- span * frac / (1 - frac)
            if (reserve == "right") {
                limit <- c(rng[1], rng[2] + extra)
            } else {
                limit <- c(rng[1] - extra, rng[2])
            }
            if (inherits(xvals, "Date")) {
                limit <- as.Date(limit, origin = "1970-01-01")
            }
            tree_view <- tree_view + ggtree::xlim_expand(limit, panel = "Tree")
        }
        if (is.null(position)) {
            position <- "topright"
        }
        npc <- .inset_npc(position, width, height)
        plot_data <- data.frame(npcx = npc[1], npcy = npc[2])
        plot_data$label <- list(map_plot)
        if (".panel" %in% colnames(tree_view$data)) {
            plot_data$.panel <- factor("Tree", levels = levels(tree_view$data$.panel))
        }
        res <- tree_view + ggpp::geom_plot_npc(
            data = plot_data,
            mapping = ggplot2::aes(npcx = .data$npcx, npcy = .data$npcy,
                                   label = .data$label),
            vp.width = width,
            vp.height = height,
            hjust = 0.5,
            vjust = 0.5,
            inherit.aes = FALSE
        )
        record <- list(anchor = "npc", map = object$map,
                       lon = object$lon, lat = object$lat,
                       npcx = npc[1], npcy = npc[2],
                       width = width, height = height)
    } else {
        insets <- stats::setNames(list(map_plot), as.character(object$node))
        res <- ggtree::inset(tree_view, insets = insets, width = width,
                             height = height, hjust = object$hjust,
                             vjust = object$vjust, x = object$x,
                             reverse_x = object$reverse_x,
                             reverse_y = object$reverse_y)
        record <- list(anchor = "node", map = object$map,
                       lon = object$lon, lat = object$lat,
                       node = object$node, width = width, height = height,
                       hjust = object$hjust, vjust = object$vjust,
                       x = object$x, reverse_x = object$reverse_x,
                       reverse_y = object$reverse_y)
    }
    res$ggtreeEpi_insets <- c(res$ggtreeEpi_insets, list(record))
    res
}

.inset_npc <- function(position, width, height, pad = 0.02) {
    if (is.numeric(position)) {
        if (length(position) != 2) {
            stop("a numeric `position` should have length two", call. = FALSE)
        }
        return(as.numeric(position))
    }
    if (!is.character(position) || length(position) != 1) {
        stop("`position` should be a position name or two npc coordinates",
             call. = FALSE)
    }
    choices <- c("topleft", "top", "topright", "left", "center", "right",
                 "bottomleft", "bottom", "bottomright")
    position <- match.arg(position, choices)
    if (identical(position, "center")) {
        return(c(0.5, 0.5))
    }
    x <- if (grepl("left", position)) {
        width / 2 + pad
    } else if (grepl("right", position)) {
        1 - width / 2 - pad
    } else {
        0.5
    }
    y <- if (grepl("top", position)) {
        1 - height / 2 - pad
    } else if (grepl("bottom", position)) {
        height / 2 + pad
    } else {
        0.5
    }
    c(x, y)
}

.as_map_plot <- function(map, lon = "lon", lat = "lat") {
    if (inherits(map, "ggplot")) {
        return(map)
    }
    if (inherits(map, c("sf", "sfc"))) {
        if (!requireNamespace("sf", quietly = TRUE)) {
            stop("install the 'sf' package to use an sf map", call. = FALSE)
        }
        return(ggplot2::ggplot(map) + ggplot2::geom_sf() + ggplot2::theme_void())
    }
    if (is.data.frame(map)) {
        if (!all(c(lon, lat) %in% colnames(map))) {
            stop("`map` should contain columns `", lon, "` and `", lat, "`",
                 call. = FALSE)
        }
        return(ggplot2::ggplot(map,
                               ggplot2::aes(x = .data[[lon]], y = .data[[lat]])) +
               ggplot2::geom_point() +
               ggplot2::theme_void())
    }
    stop("`map` should be an sf object, a data.frame or a ggplot object",
         call. = FALSE)
}
