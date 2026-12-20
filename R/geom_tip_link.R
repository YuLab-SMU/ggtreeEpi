#' Connect tree tips to locations on an inset map
#'
#' Draws a segment from every tip to its geographic location on a map inset
#' previously added by [inset_map()]. Tip coordinates are read from the tree
#' data (or from `data`), in columns named by `lon` and `lat`; the coordinates
#' must be in the same coordinate system as the map.
#'
#' @param mapping optional ggplot2 aesthetic mapping. Coordinates (`x`, `y`,
#'   `xend`, `yend`) are always supplied; the tip metadata is also available,
#'   e.g. `aes(color = country)`.
#' @param ... additional arguments passed to [ggplot2::geom_segment()] or
#'   [ggplot2::geom_curve()].
#' @param geom one of `"segment"` (default) or `"curve"`.
#' @param curvature curvature of the curve when `geom = "curve"`.
#' @param crs coordinate reference system of the tip longitude/latitude values
#'   (default EPSG:4326). When `record$map` is an `sf`/`sfc` object with a CRS
#'   the coordinates are transformed to the map CRS before linking. Use
#'   `NULL` or `NA` to skip the transformation when the coordinates are
#'   already in the map CRS.
#' @param inset which recorded inset to use. `NULL` (default) uses the most
#'   recently added inset from [inset_map()]; otherwise give the node number
#'   of the inset.
#' @param data optional data frame with tip coordinates. It must have a
#'   `label` column (or the first column is used as labels) and the `lon` and
#'   `lat` columns. If `NULL`, coordinates are taken from the tree data.
#' @param lon,lat names of the coordinate columns; default to the names
#'   recorded by [inset_map()].
#' @return a layer that can be added to a `ggtree` plot.
#' @export
#' @examples
#' tr <- ape::rtree(4)
#' locs <- data.frame(label = tr$tip.label, lon = 1:4, lat = 1:4)
#' p <- ggtree::`%<+%`(ggtree::ggtree(tr), locs)
#' map <- ggplot2::ggplot(data.frame(x = 0:5, y = 0:5),
#'                        ggplot2::aes(x = x, y = y)) +
#'     ggplot2::geom_point()
#' p + inset_map(map, width = 0.2, height = 0.2) + geom_tip_link()
geom_tip_link <- function(mapping = NULL, ..., inset = NULL, data = NULL,
                          lon = NULL, lat = NULL,
                          geom = c("segment", "curve"), curvature = 0.2,
                          crs = 4326) {
    geom <- match.arg(geom)
    structure(list(mapping = mapping, params = list(...), inset = inset,
                   data = data, lon = lon, lat = lat,
                   geom = geom, curvature = curvature, crs = crs),
              class = "tip_link_layer")
}

#' @method ggplot_add tip_link_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.tip_link_layer <- function(object, plot, object_name, ...) {
    layout <- .tree_layout(plot)
    if (!is.null(layout) && layout != "rectangular") {
        stop("geom_tip_link() currently supports the rectangular layout only",
             call. = FALSE)
    }
    records <- plot$ggtreeEpi_insets
    if (is.null(records) || !length(records)) {
        stop("no map inset found: add one with inset_map() before geom_tip_link()",
             call. = FALSE)
    }
    if (is.null(object$inset)) {
        record <- records[[length(records)]]
    } else {
        hits <- vapply(records, function(z) isTRUE(z$node == object$inset), logical(1))
        if (!any(hits)) {
            stop("no map inset was found at node ", object$inset, call. = FALSE)
        }
        record <- records[[which(hits)[1]]]
    }

    td <- plot$data
    if (is.null(td) || !is.data.frame(td)) {
        stop("`plot` should be a ggtree plot object", call. = FALSE)
    }
    tips <- td[td$isTip, , drop = FALSE]
    lon <- object$lon
    lat <- object$lat
    if (is.null(lon)) lon <- record$lon
    if (is.null(lat)) lat <- record$lat

    if (is.null(object$data)) {
        if (!all(c(lon, lat) %in% colnames(tips))) {
            stop("the tree data has no `", lon, "`/`", lat,
                 "` columns; supply them or pass `data`", call. = FALSE)
        }
        lonv <- tips[[lon]]
        latv <- tips[[lat]]
    } else {
        data <- object$data
        if (!is.data.frame(data)) {
            stop("`data` should be a data frame", call. = FALSE)
        }
        id <- if ("label" %in% colnames(data)) "label" else colnames(data)[1]
        if (!all(c(lon, lat) %in% colnames(data))) {
            stop("`data` should contain `", lon, "` and `", lat, "` columns",
                 call. = FALSE)
        }
        index <- match(tips$label, data[[id]])
        lonv <- data[[lon]][index]
        latv <- data[[lat]][index]
    }
    keep <- !is.na(lonv) & !is.na(latv)
    if (!any(keep)) {
        stop("no tip has both a longitude and a latitude", call. = FALSE)
    }
    xvals <- lonv[keep]
    yvals <- latv[keep]
    if (!is.null(object$crs) && !is.na(object$crs) &&
        inherits(record$map, c("sf", "sfc"))) {
        if (!requireNamespace("sf", quietly = TRUE)) {
            stop("install the 'sf' package to transform coordinates",
                 call. = FALSE)
        }
        map_crs <- sf::st_crs(record$map)
        if (!is.na(map_crs)) {
            pts <- sf::st_as_sf(
                data.frame(lon = as.numeric(xvals), lat = as.numeric(yvals)),
                coords = c("lon", "lat"), crs = object$crs)
            pts <- sf::st_transform(pts, map_crs)
            xy <- sf::st_coordinates(pts)
            xvals <- xy[, 1]
            yvals <- xy[, 2]
        }
    }

    map_plot <- .as_map_plot(record$map, lon = record$lon, lat = record$lat)
    bmap <- ggplot2::ggplot_build(map_plot)
    pp <- bmap$layout$panel_params[[1]]
    xr <- pp$x$continuous_range
    yr <- pp$y$continuous_range
    if (is.null(xr) || is.null(yr)) {
        stop("the map inset must use continuous coordinates", call. = FALSE)
    }
    nx <- (xvals - xr[1]) / (xr[2] - xr[1])
    ny <- (yvals - yr[1]) / (yr[2] - yr[1])
    out <- nx < 0 | nx > 1 | ny < 0 | ny > 1
    if (any(out)) {
        warning(sum(out), " tip coordinate(s) fall outside the map range and were clamped to the map edge",
                call. = FALSE)
        nx <- pmin(pmax(nx, 0), 1)
        ny <- pmin(pmax(ny, 0), 1)
    }

    tree_build <- ggplot2::ggplot_build(plot)
    tree_layout_tbl <- tree_build$layout$layout
    panel_index <- 1L
    if (!is.null(tree_layout_tbl$.panel)) {
        hit <- which(as.character(tree_layout_tbl$.panel) == "Tree")
        if (length(hit)) {
            panel_index <- as.integer(as.character(tree_layout_tbl$PANEL[hit[1]]))
        }
    }
    pp_tree <- tree_build$layout$panel_params[[panel_index]]
    tr_x <- pp_tree$x$continuous_range
    tr_y <- pp_tree$y$continuous_range
    if (is.null(tr_x) || is.null(tr_y)) {
        stop("the tree plot must use continuous x and y coordinates", call. = FALSE)
    }
    tr_x <- as.numeric(tr_x)
    tr_y <- as.numeric(tr_y)

    if (identical(record$anchor, "npc")) {
        nx_center <- record$npcx
        ny_center <- record$npcy
    } else {
        ## node-anchored inset: mirror ggtree::inset()'s geometry
        row <- as.integer(as.character(record$node))
        xx <- if (record$x == "node") td$x[row] else td$branch[row]
        yy <- td$y[row]
        xx <- xx - record$hjust
        yy <- yy - record$vjust
        if (isTRUE(record$reverse_x)) xx <- -xx
        if (isTRUE(record$reverse_y)) yy <- -yy
        nx_center <- (as.numeric(xx) - tr_x[1]) / diff(tr_x)
        ny_center <- (as.numeric(yy) - tr_y[1]) / diff(tr_y)
    }
    tx_num <- tr_x[1] +
        (nx_center - record$width / 2 + nx * record$width) * diff(tr_x)
    ty <- tr_y[1] +
        (ny_center - record$height / 2 + ny * record$height) * diff(tr_y)
    tx <- if (inherits(td$x, "Date")) {
        as.Date(tx_num, origin = "1970-01-01")
    } else {
        tx_num
    }

    seg <- tips[keep, , drop = FALSE]
    seg$.xend <- tx
    seg$.yend <- ty
    if (".panel" %in% colnames(td)) {
        seg$.panel <- factor("Tree", levels = levels(td$.panel))
    }
    mapping <- ggplot2::aes(x = .data$x, y = .data$y,
                            xend = .data$.xend, yend = .data$.yend)
    if (!is.null(object$mapping)) {
        mapping <- utils::modifyList(mapping, object$mapping)
    }
    params <- c(list(data = seg, mapping = mapping), object$params)
    geom_fun <- if (object$geom == "curve") {
        ggplot2::geom_curve
    } else {
        ggplot2::geom_segment
    }
    if (object$geom == "curve") {
        params$curvature <- object$curvature
    }
    layer <- do.call(geom_fun, params)
    ggplot2::ggplot_add(layer, plot, object_name, ...)
}
