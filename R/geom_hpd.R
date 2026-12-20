#' Draw highest posterior density polygons on a map
#'
#' A `+`-addable `geom_sf()` layer for continuous phylogeography results,
#' such as the HPD polygons produced by seraphim (converted to an `sf` object
#' with a geometry column). It can be added to a map plot, for example the map
#' passed to [inset_map()].
#'
#' @param data an `sf` data frame (or `sfc`) with polygon geometries.
#' @param mapping optional ggplot2 aesthetic mapping. Use `aes(fill = ...)` to
#'   colour polygons by node, branch or time.
#' @param ... additional arguments passed to [ggplot2::geom_sf()].
#' @return a ggplot2 layer.
#' @export
#' @examples
#' if (requireNamespace("sf", quietly = TRUE)) {
#'     hpd <- sf::st_sf(node = 1, geometry = sf::st_sfc(sf::st_polygon(list(
#'         rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0))))))
#'     ggplot2::ggplot() + geom_hpd(hpd) + ggplot2::coord_sf()
#' }
geom_hpd <- function(data, mapping = NULL, ...) {
    if (!requireNamespace("sf", quietly = TRUE)) {
        stop("the `sf` package is required for geom_hpd()", call. = FALSE)
    }
    if (is.null(mapping)) {
        mapping <- ggplot2::aes()
    }
    ggplot2::geom_sf(data = data, mapping = mapping, inherit.aes = FALSE, ...)
}
