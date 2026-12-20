#' Chord diagram for migration flows
#'
#' Draws a chord diagram from a directed transition table (for example the
#' output of [migration_summary()]). Arcs represent locations and ribbons
#' represent transitions; ribbon width is proportional to the transition
#' count. The function returns a list of ggplot2 layers, so it can be added
#' to a plot with \code{+}.
#'
#' @param data a data frame with columns \code{from}, \code{to} and
#'   \code{count}.
#' @param palette optional named character vector of colours for the states.
#' @param alpha ribbon transparency.
#' @param label logical; draw state labels around the circle.
#' @param ... additional arguments passed to the ribbon
#'   \code{ggplot2::geom_polygon()}.
#' @return a list of ggplot2 layers.
#' @export
#' @examples
#' file <- system.file("extdata", "nextstrain.json", "minimal_v2.json",
#'                     package = "treeio")
#' tr <- treeio::read.nextstrain.json(file)
#' ms <- migration_summary(tr, "region")
#' ggplot2::ggplot() + geom_migration_chord(ms)
geom_migration_chord <- function(data, palette = NULL, alpha = 0.6,
                                 label = TRUE, ...) {
    if (!is.data.frame(data) ||
        !all(c("from", "to", "count") %in% names(data))) {
        stop("`data` should contain from, to and count columns", call. = FALSE)
    }
    data <- data[!is.na(data$from) & !is.na(data$to) &
                 !is.na(data$count) & data$count > 0, , drop = FALSE]
    if (!nrow(data)) {
        stop("no non-zero transitions to draw", call. = FALSE)
    }
    states <- sort(unique(c(as.character(data$from), as.character(data$to))))
    if (length(states) < 2) {
        stop("at least two states are needed for a chord diagram", call. = FALSE)
    }
    out <- tapply(data$count, as.character(data$from), sum)
    inn <- tapply(data$count, as.character(data$to), sum)
    total <- pmax(ifelse(is.na(out[states]), 0, out[states]),
                  ifelse(is.na(inn[states]), 0, inn[states]))
    if (sum(total) <= 0) {
        stop("total transition count is zero", call. = FALSE)
    }
    if (is.null(palette)) {
        palette <- grDevices::hcl.colors(length(states), "Dark 3")
        names(palette) <- states
    }
    palette <- palette[states]

    ## angular ranges, with a small gap between arcs
    gap <- 0.06
    n <- length(states)
    unit <- (2 * pi - n * gap) / sum(total)
    starts <- numeric(n)
    ends <- numeric(n)
    cursor <- -pi / 2
    for (i in seq_len(n)) {
        width <- total[i] * unit
        starts[i] <- cursor
        ends[i] <- cursor + width
        cursor <- ends[i] + gap
    }
    names(starts) <- names(ends) <- states

    chord_point <- function(angle, r = 1) {
        data.frame(x = r * cos(angle), y = r * sin(angle))
    }
    arc_data <- do.call(rbind, lapply(seq_len(n), function(i) {
        a <- seq(starts[i], ends[i], length.out = 60)
        inner <- chord_point(a, 0.94)
        outer <- chord_point(rev(a), 1)
        df <- rbind(inner, outer)
        df$state <- states[i]
        df$group <- paste0("arc_", i)
        df
    }))

    ## ribbon polygons: quadratic Bezier via the centre, with width
    ## proportional to the count at each end
    max_count <- max(data$count)
    ribbons <- vector("list", nrow(data))
    for (k in seq_len(nrow(data))) {
        from <- as.character(data$from[k])
        to <- as.character(data$to[k])
        cnt <- data$count[k]
        ## position within the source arc, ordered by count
        from_rows <- which(as.character(data$from) == from)
        from_rows <- from_rows[order(data$count[from_rows])]
        off <- sum(data$count[from_rows][seq_len(which(from_rows == k))]) /
            max(total[from], 1)
        src_a <- starts[from] + off * (ends[from] - starts[from])
        to_rows <- which(as.character(data$to) == to)
        to_rows <- to_rows[order(data$count[to_rows])]
        off2 <- sum(data$count[to_rows][seq_len(which(to_rows == k))]) /
            max(total[to], 1)
        tgt_a <- starts[to] + off2 * (ends[to] - starts[to])

        t <- seq(0, 1, length.out = 60)
        p0 <- chord_point(src_a)
        p2 <- chord_point(tgt_a)
        cx <- (1 - t)^2 * p0$x + t^2 * p2$x
        cy <- (1 - t)^2 * p0$y + t^2 * p2$y
        dx <- 2 * t * p2$x - 2 * (1 - t) * p0$x
        dy <- 2 * t * p2$y - 2 * (1 - t) * p0$y
        len <- sqrt(dx^2 + dy^2)
        len[len == 0] <- 1
        nx <- -dy / len
        ny <- dx / len
        half_src <- (cnt / max(total[from], 1)) *
            (ends[from] - starts[from]) / 2
        half_tgt <- (cnt / max(total[to], 1)) *
            (ends[to] - starts[to]) / 2
        half <- (1 - t) * half_src + t * half_tgt
        upper <- data.frame(x = cx + nx * half, y = cy + ny * half)
        lower <- data.frame(x = cx - nx * half, y = cy - ny * half)
        df <- rbind(upper, lower[rev(seq_len(nrow(lower))), , drop = FALSE])
        df$group <- paste0("ribbon_", k)
        df$from <- from
        df$to <- to
        df$count <- cnt
        ribbons[[k]] <- df
    }
    ribbon_data <- do.call(rbind, ribbons)

    label_data <- do.call(rbind, lapply(seq_len(n), function(i) {
        ang <- (starts[i] + ends[i]) / 2
        df <- chord_point(ang, 1.05)
        df$state <- states[i]
        df$hjust <- if (cos(ang) >= 0) 0 else 1
        df$vjust <- if (sin(ang) >= 0) 0 else 1
        df
    }))

    dot_args <- list(...)
    ribbon_layer <- do.call(ggplot2::geom_polygon,
        c(list(data = ribbon_data,
               mapping = ggplot2::aes(x = .data$x, y = .data$y,
                                      group = .data$group,
                                      fill = .data$from),
               alpha = alpha, colour = NA, inherit.aes = FALSE), dot_args))
    arc_layer <- ggplot2::geom_polygon(
        data = arc_data,
        mapping = ggplot2::aes(x = .data$x, y = .data$y,
                               group = .data$group, fill = .data$state),
        colour = "grey30", linewidth = 0.2, inherit.aes = FALSE)
    layers <- list(arc_layer, ribbon_layer)
    if (isTRUE(label)) {
        layers[[length(layers) + 1L]] <- ggplot2::geom_text(
            data = label_data,
            mapping = ggplot2::aes(x = .data$x, y = .data$y,
                                   label = .data$state,
                                   hjust = .data$hjust, vjust = .data$vjust),
            size = 3, inherit.aes = FALSE)
    }
    layers
}

#' Flow map for migration flows
#'
#' Draws directed migration links on a map. Node positions are supplied by a
#' \code{locations} table with one row per state and longitude/latitude
#' columns. Arrow thickness scales with the transition count and node size
#' with the total flow through that state.
#'
#' @param data a data frame with \code{from}, \code{to} and \code{count}.
#' @param locations a data frame with state IDs and coordinates. State IDs
#'   must be in a column named \code{state}, \code{name}, \code{region} or
#'   the first character column; coordinates default to \code{lon}/\code{lat}.
#' @param map optional basemap: an \code{sf} object (drawn with
#'   \code{geom_sf()}) or a data frame with \code{long}, \code{lat} and
#'   \code{group} columns (drawn with \code{geom_polygon()}).
#' @param arrow arrow specification, see \code{grid::arrow()}.
#' @param curvature curvature of the links.
#' @param ... additional arguments passed to the link \code{geom_curve()}.
#' @return a list of ggplot2 layers.
#' @export
#' @examples
#' ms <- data.frame(from = c("A", "B"), to = c("B", "A"), count = c(3, 1))
#' loc <- data.frame(state = c("A", "B"), lon = c(0, 10), lat = c(0, 10))
#' ggplot2::ggplot() + geom_migration_flowmap(ms, loc)
geom_migration_flowmap <- function(data, locations, map = NULL,
                                   arrow = grid::arrow(length = grid::unit(0.15, "cm"),
                                                       type = "closed"),
                                   curvature = 0.2, ...) {
    if (!is.data.frame(data) ||
        !all(c("from", "to", "count") %in% names(data))) {
        stop("`data` should contain from, to and count columns", call. = FALSE)
    }
    if (!is.data.frame(locations)) {
        stop("`locations` should be a data frame", call. = FALSE)
    }
    state_col <- intersect(c("state", "name", "region", "location"),
                           names(locations))
    if (length(state_col)) {
        state_col <- state_col[1]
    } else {
        chr <- names(locations)[vapply(locations, is.character, logical(1))]
        if (!length(chr)) {
            stop("no state column found in `locations`", call. = FALSE)
        }
        state_col <- chr[1]
    }
    lon_col <- intersect(c("lon", "longitude", "long", "x"), names(locations))
    lat_col <- intersect(c("lat", "latitude", "y"), names(locations))
    if (!length(lon_col) || !length(lat_col)) {
        stop("longitude/latitude columns not found in `locations`", call. = FALSE)
    }
    locations$state <- as.character(locations[[state_col]])
    locations$lon <- as.numeric(locations[[lon_col]])
    locations$lat <- as.numeric(locations[[lat_col]])
    if (anyNA(locations$state) || anyNA(locations$lon) || anyNA(locations$lat)) {
        stop("`locations` contains missing state IDs or coordinates", call. = FALSE)
    }

    data$from <- as.character(data$from)
    data$to <- as.character(data$to)
    data <- data[data$from %in% locations$state & data$to %in% locations$state &
                 !is.na(data$count) & data$count > 0, , drop = FALSE]
    if (!nrow(data)) {
        stop("no transitions match the locations", call. = FALSE)
    }
    edges <- data
    edges$lon <- locations$lon[match(edges$from, locations$state)]
    edges$lat <- locations$lat[match(edges$from, locations$state)]
    edges$lonend <- locations$lon[match(edges$to, locations$state)]
    edges$latend <- locations$lat[match(edges$to, locations$state)]
    out <- tapply(data$count, data$from, sum)
    inn <- tapply(data$count, data$to, sum)
    nodes <- locations
    nodes$flow <- ifelse(is.na(out[nodes$state]), 0, out[nodes$state]) +
        ifelse(is.na(inn[nodes$state]), 0, inn[nodes$state])

    layers <- list()
    if (!is.null(map)) {
        if (inherits(map, "sf")) {
            layers[[length(layers) + 1L]] <- ggplot2::geom_sf(
                data = map, fill = "grey90", colour = "white",
                linewidth = 0.15, inherit.aes = FALSE)
        } else if (is.data.frame(map) &&
                   all(c("long", "lat", "group") %in% names(map))) {
            layers[[length(layers) + 1L]] <- ggplot2::geom_polygon(
                data = map,
                mapping = ggplot2::aes(x = .data$long, y = .data$lat,
                                       group = .data$group),
                fill = "grey90", colour = "white", linewidth = 0.15,
                inherit.aes = FALSE)
        } else {
            stop("`map` should be an sf object or a data frame with long/lat/group",
                 call. = FALSE)
        }
    }
    link_args <- list(...)
    layers[[length(layers) + 1L]] <- do.call(ggplot2::geom_curve,
        c(list(data = edges,
               mapping = ggplot2::aes(x = .data$lon, y = .data$lat,
                                      xend = .data$lonend,
                                      yend = .data$latend,
                                      linewidth = .data$count,
                                      colour = .data$from),
               arrow = arrow, curvature = curvature, inherit.aes = FALSE),
          link_args))
    layers[[length(layers) + 1L]] <- ggplot2::geom_point(
        data = nodes,
        mapping = ggplot2::aes(x = .data$lon, y = .data$lat,
                               size = .data$flow),
        colour = "grey30", inherit.aes = FALSE)
    layers[[length(layers) + 1L]] <- ggplot2::geom_text(
        data = nodes,
        mapping = ggplot2::aes(x = .data$lon, y = .data$lat,
                               label = .data$state),
        size = 3, vjust = -1, inherit.aes = FALSE)
    layers
}
