suppressPackageStartupMessages({
    library(ggplot2)
    library(ggtree)
})

make_time_tree <- function() {
    ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
}

test_that("facet_clade_freq adds an x-aligned panel", {
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    md <- data.frame(label = tr$tip.label,
                     clade = c("X", "X", "Y", "Y"))
    p <- p %<+% md

    q <- facet_clade_freq(p, clade = "clade", binwidth = "year")
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    xr <- lapply(b$layout$panel_params, function(z) z$x$continuous_range)
    expect_equal(xr[[1]], xr[[2]])
    expect_equal(levels(q$data$.panel), c("Tree", "Clade frequency"))

    layer <- b$data[[length(b$data)]]
    expect_true(all(layer$ymax <= 1 + 1e-8))
    expect_true(nrow(layer) >= 2)
})

test_that("facet_clade_freq resolves a clade from the nearest ancestor", {
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    d <- p$data
    root <- d$node[d$parent == d$node]
    kids <- sort(setdiff(d$node[d$parent == root], root))
    d$clade <- NA_character_
    d$clade[d$node == kids[1]] <- "X"
    d$clade[d$node == kids[2]] <- "Y"

    res <- ggtreeEpi:::.nearest_tip_state(d, "clade")
    labels <- d$label[d$isTip]
    names(res) <- labels
    tips_left <- d$label[d$node %in% d$node[d$parent == kids[1]]]
    expect_true(all(res[tips_left] == "X"))
    expect_true(all(res[setdiff(tr$tip.label, tips_left)] == "Y"))
})

test_that(".bin_time groups Date values into common bins", {
    d <- as.Date(c("2020-01-15", "2020-01-20", "2020-03-10"))
    b <- ggtreeEpi:::.bin_time(d, "month")
    expect_equal(b$mid[1], b$mid[2])
    expect_true(b$mid[3] > b$mid[1])
    expect_true(b$width >= 28 && b$width <= 31)
})

test_that("facet_sampling counts every sampled tip once", {
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    q <- facet_sampling(p, binwidth = "year")
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    layer <- b$data[[length(b$data)]]
    expect_equal(sum(layer$ymax - layer$ymin), 4)
})

test_that("geom_migration draws one arrow per state change", {
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    d <- p$data
    root <- d$node[d$parent == d$node]
    kids <- sort(setdiff(d$node[d$parent == root], root))
    d$state <- "A"
    left <- c(kids[1], d$node[d$parent == kids[1]])
    d$state[d$node %in% left] <- "B"
    p$data <- d

    q <- p + geom_migration("state")
    b <- ggplot_build(q)
    layer <- b$data[[length(b$data)]]
    expect_equal(nrow(layer), 1)
    expect_true(layer$xend[1] >= layer$x[1])
})

test_that("geom_migration rejects a missing trait", {
    tr <- make_time_tree()
    p <- ggtree(tr)
    expect_error(p + geom_migration("not_a_column"), "not found")
})

test_that("inset_map adds a map inset to a ggtree plot", {
    skip_if_not_installed("ggimage")
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    map <- data.frame(lon = c(0, 10), lat = c(0, 10))
    root <- p$data$node[p$data$parent == p$data$node][1]
    q <- inset_map(p, map, node = root, width = 0.2, height = 0.2)
    expect_s3_class(q, "ggtree")
    b <- ggplot_build(q)
    expect_true(length(b$data) > 1)
})

test_that("inset_map accepts an sf map", {
    skip_if_not_installed("ggimage")
    skip_if_not_installed("sf")
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    map <- sf::st_read(system.file("shape/nc.shp", package = "sf"), quiet = TRUE)
    root <- p$data$node[p$data$parent == p$data$node][1]
    q <- inset_map(p, map, node = root, width = 0.2, height = 0.2)
    expect_s3_class(q, "ggtree")
})

test_that("geom_tip_link links tips to the recorded map inset", {
    skip_if_not_installed("ggimage")
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    md <- data.frame(label = tr$tip.label,
                     lon = c(0, 2, 8, 10), lat = c(0, 2, 8, 10))
    p <- p %<+% md
    root <- p$data$node[p$data$parent == p$data$node][1]
    map <- data.frame(lon = c(0, 10), lat = c(0, 10))
    q <- inset_map(p, map, node = root, width = 0.2, height = 0.2)
    q2 <- q + geom_tip_link()
    b <- ggplot_build(q2)
    seg <- b$data[[length(b$data)]]
    expect_equal(nrow(seg), 4)
    expect_true(all(is.finite(seg$xend)))
    expect_true(all(is.finite(seg$yend)))
    pp <- ggplot_build(p)$layout$panel_params[[1]]
    xr <- as.numeric(pp$x$continuous_range)
    xx <- as.numeric(p$data$x[root])
    span <- 0.2 * diff(xr)
    expect_true(all(seg$xend >= xx - span / 2 & seg$xend <= xx + span / 2))
})

test_that("geom_tip_link accepts coordinates from a separate data frame", {
    skip_if_not_installed("ggimage")
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    root <- p$data$node[p$data$parent == p$data$node][1]
    map <- data.frame(lon = c(0, 10), lat = c(0, 10))
    coords <- data.frame(label = tr$tip.label,
                         lon = c(0, 2, 8, 10), lat = c(0, 2, 8, 10))
    q <- inset_map(p, map, node = root, width = 0.2, height = 0.2)
    q2 <- q + geom_tip_link(data = coords)
    seg <- ggplot_build(q2)$data[[length(q2$layers)]]
    expect_equal(nrow(seg), 4)
})

test_that("geom_tip_link needs a map inset and coordinates", {
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    expect_error(p + geom_tip_link(), "no map inset")
    skip_if_not_installed("ggimage")
    root <- p$data$node[p$data$parent == p$data$node][1]
    map <- data.frame(lon = c(0, 10), lat = c(0, 10))
    q <- inset_map(p, map, node = root)
    expect_error(q + geom_tip_link(), "no `lon`/`lat`|lon.*lat")
})
