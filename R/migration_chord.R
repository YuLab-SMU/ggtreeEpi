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
#' Transitions that start and end in the same state carry no chord and are
#' dropped with a warning; at least two distinct states are required.
#'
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
    data$from <- as.character(data$from)
    data$to <- as.character(data$to)
    ## a self-loop has no chord: both ends sit at the same angle
    self_loop <- data$from == data$to
    if (any(self_loop)) {
        warning(sum(self_loop), " transition(s) that start and end in the ",
                "same state cannot be drawn as chords and were dropped",
                call. = FALSE)
        data <- data[!self_loop, , drop = FALSE]
    }
    if (!nrow(data)) {
        stop("no transitions between different states to draw; ",
             "transition_summary() only counts branches on which the state ",
             "changes, so within-state transmission is not a transition",
             call. = FALSE)
    }
    states <- sort(unique(c(data$from, data$to)))
    if (length(states) < 2) {
        stop("a chord diagram needs at least two states, but the data ",
             "contain only ", states, call. = FALSE)
    }
    out <- tapply(data$count, data$from, sum)
    inn <- tapply(data$count, data$to, sum)
    outv <- as.numeric(out[states]); outv[is.na(outv)] <- 0
    innv <- as.numeric(inn[states]); innv[is.na(innv)] <- 0
    total <- outv + innv
    names(total) <- states
    if (sum(total) <= 0) {
        stop("total transition count is zero", call. = FALSE)
    }
    if (is.null(palette)) {
        palette <- grDevices::hcl.colors(length(states), "Dark 3")
        names(palette) <- states
    }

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

    r_in <- 0.94
    ## allocate one arc segment per transition end, so that incoming and
    ## outgoing ribbons never overlap on the arc
    ends_df <- rbind(
        data.frame(k = seq_len(nrow(data)), state = data$from,
                   count = data$count, role = "from",
                   stringsAsFactors = FALSE),
        data.frame(k = seq_len(nrow(data)), state = data$to,
                   count = data$count, role = "to",
                   stringsAsFactors = FALSE))
    ends_df$angle_mid <- NA_real_
    ends_df$half_angle <- NA_real_
    for (s in states) {
        idx <- which(ends_df$state == s)
        idx <- idx[order(ends_df$role[idx], ends_df$k[idx])]
        cum <- 0
        for (j in idx) {
            w <- ends_df$count[j]
            a0 <- starts[s] + (cum / total[s]) * (ends[s] - starts[s])
            a1 <- starts[s] + ((cum + w) / total[s]) * (ends[s] - starts[s])
            ends_df$angle_mid[j] <- (a0 + a1) / 2
            ends_df$half_angle[j] <- (a1 - a0) / 2
            cum <- cum + w
        }
    }

    arc_data <- do.call(rbind, lapply(seq_len(n), function(i) {
        a <- seq(starts[i], ends[i], length.out = 80)
        inner <- chord_point(a, r_in)
        outer <- chord_point(rev(a), 1)
        df <- rbind(inner, outer)
        df$state <- states[i]
        df$group <- paste0("arc_", i)
        df
    }))

    ## ribbon polygons bounded by two quadratic Bezier curves; each boundary
    ## starts and ends on the inner arc radius so it meets the arc cleanly
    ribbons <- vector("list", nrow(data))
    for (k in seq_len(nrow(data))) {
        from <- data$from[k]
        to <- data$to[k]
        cnt <- data$count[k]
        src <- ends_df[ends_df$k == k & ends_df$role == "from", , drop = FALSE]
        tgt <- ends_df[ends_df$k == k & ends_df$role == "to", , drop = FALSE]
        if (!nrow(src) || !nrow(tgt)) next
        t <- seq(0, 1, length.out = 80)
        r_ctrl <- 0.35 * r_in
        make_boundary <- function(sign) {
            a0 <- src$angle_mid + sign * src$half_angle
            a1 <- tgt$angle_mid - sign * tgt$half_angle
            p0 <- chord_point(a0, r_in)
            p1 <- chord_point(a0, r_ctrl)
            p2 <- chord_point(a1, r_ctrl)
            p3 <- chord_point(a1, r_in)
            data.frame(
                x = (1 - t)^3 * p0$x + 3 * (1 - t)^2 * t * p1$x +
                    3 * (1 - t) * t^2 * p2$x + t^3 * p3$x,
                y = (1 - t)^3 * p0$y + 3 * (1 - t)^2 * t * p1$y +
                    3 * (1 - t) * t^2 * p2$y + t^3 * p3$y)
        }
        ## boundary 1: src(mid + half) -> tgt(mid - half)
        ## boundary 2: src(mid - half) -> tgt(mid + half)
        upper <- make_boundary(1)
        lower <- make_boundary(-1)
        arc_pts <- function(mid, half, n = 30) {
            a <- seq(mid - half, mid + half, length.out = n)
            chord_point(a, r_in)
        }
        tgt_arc <- arc_pts(tgt$angle_mid, tgt$half_angle)
        src_arc <- arc_pts(src$angle_mid, src$half_angle)
        parts <- list(
            upper,
            tgt_arc,
            lower[rev(seq_len(nrow(lower))), , drop = FALSE],
            src_arc
        )
        df <- do.call(rbind, parts)
        df$group <- paste0("ribbon_", k)
        df$from <- from
        df$to <- to
        df$count <- cnt
        ribbons[[k]] <- df
    }
    ribbon_data <- do.call(rbind, ribbons)

    label_data <- do.call(rbind, lapply(seq_len(n), function(i) {
        ang <- (starts[i] + ends[i]) / 2
        df <- chord_point(ang, 1.04)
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
    layers <- list(ribbon_layer, arc_layer)
    if (!is.null(palette)) {
        layers[[length(layers) + 1L]] <- ggplot2::scale_fill_manual(
            values = palette, name = "state")
    }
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
