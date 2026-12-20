#' Add a geographic map inset to a ggtree plot
#'
#' Places a geographic map at a node of the tree using [ggtree::inset()].
#' The map can be an `sf` object, a data frame of longitudes and latitudes,
#' or any ggplot2 object (for example a pre-built map plot).
#'
#' @param tree_view a `ggtree` plot object.
#' @param map an `sf`/`sfc` object, a data frame with coordinate columns, or a
#'   ggplot2 object.
#' @param node node number at which to place the inset.
#' @param width,height relative size of the inset, as in [ggtree::inset()].
#' @param lon,lat column names with coordinates when `map` is a data frame.
#' @param ... additional arguments passed to [ggtree::inset()].
#' @return the `ggtree` plot with the map inset.
#' @export
#' @examples
#' \dontrun{
#' tr <- read.nextstrain.json(file)
#' p <- ggtree(tr)
#' inset_map(p, map, node = 1, width = 0.2, height = 0.2)
#' }
inset_map <- function(tree_view, map, node, width = 0.2, height = 0.2,
                      lon = "lon", lat = "lat", ...) {
    map_plot <- .as_map_plot(map, lon = lon, lat = lat)
    insets <- stats::setNames(list(map_plot), as.character(node))
    ggtree::inset(tree_view, insets = insets, width = width, height = height, ...)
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
