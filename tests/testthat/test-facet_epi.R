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

    q <- p + facet_clade_freq(clade = "clade", binwidth = "year")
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
    q <- p + facet_sampling(binwidth = "year")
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
    q <- p + inset_map(map, node = root, width = 0.2, height = 0.2)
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
    q <- p + inset_map(map, node = root, width = 0.2, height = 0.2)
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
    q <- p + inset_map(map, node = root, width = 0.2, height = 0.2)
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
    q <- p + inset_map(map, node = root, width = 0.2, height = 0.2)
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
    q <- p + inset_map(map, node = root)
    expect_error(q + geom_tip_link(), "no `lon`/`lat`|lon.*lat")
})

test_that("facet_timeseries draws a ribbon and line aligned with the tree", {
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    d <- data.frame(date = seq(as.Date("2018-01-01"), as.Date("2019-12-01"),
                               by = "month"))
    d$value <- seq_len(nrow(d))
    d$lower <- d$value - 1
    d$upper <- d$value + 1

    q <- p + facet_timeseries(d, mapping = ggplot2::aes(x = date, y = value,
                                                      ymin = lower, ymax = upper))
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    xr <- lapply(b$layout$panel_params, function(z) z$x$continuous_range)
    expect_equal(xr[[1]], xr[[2]])
    expect_equal(levels(q$data$.panel), c("Tree", "Time series"))
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_true(any(grepl("GeomRibbon", geoms)))
    expect_true(any(grepl("GeomLine", geoms)))
})

test_that("facet_timeseries uses time/value columns by default", {
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    d <- data.frame(time = as.Date(c("2018-01-01", "2019-01-01")),
                    value = c(1, 2))
    q <- p + facet_timeseries(d, geom = ggplot2::geom_point)
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    layer <- b$data[[length(b$data)]]
    expect_equal(nrow(layer), 2)
})

test_that("facet_timeseries validates the ribbon mapping", {
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    d <- data.frame(time = as.Date("2018-01-01"), value = 1)
    expect_error(p + facet_timeseries(d, ribbon = TRUE), "ymin")
})

test_that("inset_map can place a map at a panel position", {
    skip_if_not_installed("ggpp")
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    md <- data.frame(label = tr$tip.label,
                     lon = c(0, 2, 8, 10), lat = c(0, 2, 8, 10))
    p <- p %<+% md
    map <- data.frame(lon = c(0, 10), lat = c(0, 10))
    q <- p + inset_map(map, width = 0.3, height = 0.25,
                  position = "topright")
    q2 <- q + geom_tip_link()
    b <- ggplot_build(q2)
    seg <- b$data[[length(b$data)]]
    expect_equal(nrow(seg), 4)

    pp <- ggplot_build(p)$layout$panel_params[[1]]
    xr <- as.numeric(pp$x$continuous_range)
    yr <- as.numeric(pp$y$continuous_range)
    npcx <- 1 - 0.3 / 2 - 0.02
    npcy <- 1 - 0.25 / 2 - 0.02
    expect_true(all(seg$xend >= xr[1] + (npcx - 0.15) * diff(xr) &
                    seg$xend <= xr[1] + (npcx + 0.15) * diff(xr)))
    expect_true(all(seg$yend >= yr[1] + (npcy - 0.125) * diff(yr) &
                    seg$yend <= yr[1] + (npcy + 0.125) * diff(yr)))
})

test_that("inset_map validates width and height", {
    tr <- make_time_tree()
    p <- ggtree(tr)
    map <- data.frame(lon = c(0, 1), lat = c(0, 1))
    expect_error(p + inset_map(map, position = "center", width = 1.2),
                 "width")
})

test_that("inset_map can reserve space for a side-by-side map", {
    skip_if_not_installed("ggpp")
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    md <- data.frame(label = tr$tip.label,
                     lon = c(0, 2, 8, 10), lat = c(0, 2, 8, 10))
    p <- p %<+% md
    map <- data.frame(lon = c(0, 10), lat = c(0, 10))
    before <- ggplot_build(p)$layout$panel_params[[1]]$x$continuous_range

    q <- p + inset_map(map, width = 0.35, height = 0.3,
                  position = "right", reserve = "right")
    b <- ggplot_build(q)
    after <- b$layout$panel_params[[1]]$x$continuous_range
    expect_true(after[2] > before[2])
    q2 <- q + geom_tip_link()
    seg <- ggplot_build(q2)$data[[length(q2$layers)]]
    expect_equal(nrow(seg), 4)
    expect_true(all(is.finite(seg$xend)))

    root <- p$data$node[p$data$parent == p$data$node]
    expect_error(p + inset_map(map, node = root, reserve = "right"),
                 "reserve")
})

test_that("geom_mutation labels branch mutations", {
    file <- system.file("extdata", "nextstrain.json", "mutations_v2.json",
                        package = "treeio")
    tr <- treeio::read.nextstrain.json(file)
    p <- ggtree(tr)
    q <- p + geom_mutation()
    b <- ggplot_build(q)
    layer <- b$data[[length(b$data)]]
    expect_equal(nrow(layer), 4)
    expect_true(any(grepl("HA:A1G", layer$label, fixed = TRUE)))
    expect_true(any(grepl("MP:C2T", layer$label, fixed = TRUE)))

    q_ha <- p + geom_mutation(gene = "HA")
    b_ha <- ggplot_build(q_ha)
    layer_ha <- b_ha$data[[length(b_ha$data)]]
    expect_equal(nrow(layer_ha), 4)
    expect_true(all(!grepl("MP:", layer_ha$label, fixed = TRUE)))

    q_mp <- p + geom_mutation(gene = "MP")
    layer_mp <- ggplot_build(q_mp)$data[[length(q_mp$layers)]]
    expect_equal(layer_mp$label, "C2T")
})

test_that("geom_mutation errors when branch_attrs is absent", {
    tr <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
    expect_error(ggtree(tr) + geom_mutation(), "branch_attrs")
})

test_that("geom_migration supports curves and labels", {
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    d <- p$data
    root <- d$node[d$parent == d$node]
    kids <- sort(setdiff(d$node[d$parent == root], root))
    d$state <- "A"
    left <- c(kids[1], d$node[d$parent == kids[1]])
    d$state[d$node %in% left] <- "B"
    p$data <- d

    q <- p + geom_migration("state", geom = "curve", label = TRUE)
    b <- ggplot_build(q)
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_true(any(grepl("GeomCurve", geoms)))
    expect_true(any(grepl("GeomText", geoms)))
    last <- b$data[[length(b$data)]]
    expect_equal(last$label, "B")
})

test_that("geom_tip_link transforms coordinates for projected sf maps", {
    skip_if_not_installed("ggpp")
    skip_if_not_installed("sf")
    tr <- make_time_tree()
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    md <- data.frame(label = tr$tip.label,
                     lon = c(-80, -79, -78, -77),
                     lat = c(35, 35.5, 36, 36.5))
    p <- p %<+% md
    nc <- sf::st_read(system.file("shape/nc.shp", package = "sf"),
                      quiet = TRUE)
    nc_proj <- sf::st_transform(nc, 3857)
    q <- p + inset_map(nc_proj, width = 0.3, height = 0.3,
                       position = "topleft")
    q2 <- q + geom_tip_link(geom = "curve")
    b <- ggplot_build(q2)
    layer <- b$data[[length(b$data)]]
    expect_equal(nrow(layer), 4)
    expect_true(all(is.finite(layer$xend)))
    expect_true(all(is.finite(layer$yend)))
    geoms <- vapply(q2$layers, function(z) class(z$geom)[1], character(1))
    expect_true(any(grepl("GeomCurve", geoms)))
})

test_that("facet_clade_freq smooths trajectories with confidence ribbons", {
    set.seed(42)
    tr <- ape::rtree(30)
    tr$edge.length <- tr$edge.length * 2
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    md <- data.frame(label = tr$tip.label,
                     clade = sample(c("X", "Y"), 30, replace = TRUE))
    p <- p %<+% md
    q <- p + facet_clade_freq(clade = "clade", binwidth = "quarter",
                              smooth = TRUE)
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    geoms <- vapply(q$layers, function(z) class(z$geom)[1], character(1))
    expect_true(any(grepl("GeomRibbon", geoms)))
    expect_true(any(grepl("GeomLine", geoms)))
    rib_i <- which(grepl("GeomRibbon", geoms))
    rib <- b$data[[rib_i]]
    expect_true(all(rib$ymin >= 0 & rib$ymax <= 1))
})

test_that("facet_mutation_freq plots allele frequencies over time", {
    file <- system.file("extdata", "nextstrain.json", "mutations_v2.json",
                        package = "treeio")
    tr <- treeio::read.nextstrain.json(file)
    p <- ggtree(tr)
    q <- p + facet_mutation_freq(binwidth = 0.5)
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    expect_equal(levels(q$data$.panel),
                 c("Tree", "Mutation frequency"))
    layer <- b$data[[length(b$data)]]
    expect_true(all(layer$y >= 0 & layer$y <= 1))
    ld <- q$layers[[length(q$layers)]]$data
    expect_true(any(grepl("^HA:", ld$mutation)))
    expect_true(any(grepl("^MP:", ld$mutation)))

    q_mp <- p + facet_mutation_freq(genes = "MP", binwidth = 0.5)
    ld_mp <- q_mp$layers[[length(q_mp$layers)]]$data
    expect_true(all(grepl("^MP:", ld_mp$mutation)))
})

test_that("facet_entropy computes Shannon entropy over time", {
    file <- system.file("extdata", "nextstrain.json", "mutations_v2.json",
                        package = "treeio")
    tr <- treeio::read.nextstrain.json(file)
    p <- ggtree(tr)
    q <- p + facet_entropy(binwidth = 0.5)
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    layer <- b$data[[length(b$data)]]
    expect_true(all(layer$y >= 0))
    expect_true(max(layer$y) > 0)
    expect_error(p + facet_entropy(binwidth = 0.5, base = 1), "base")
})

test_that("mutation layers can share a base plot without scale conflicts", {
    file <- system.file("extdata", "nextstrain.json", "mutations_v2.json",
                        package = "treeio")
    tr <- treeio::read.nextstrain.json(file)
    p <- ggtree(tr) + geom_tippoint(aes(colour = country))
    q1 <- p + facet_mutation_freq(binwidth = 0.5)
    expect_s3_class(ggplotGrob(q1), "gtable")
    q2 <- p + facet_entropy(binwidth = 0.5)
    expect_s3_class(ggplotGrob(q2), "gtable")
})

test_that("facet_coverage computes sampled tips over case counts", {
    tr <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
    p <- ggtree(tr)
    cases <- data.frame(date = 2, cases = 4)
    q <- p + facet_coverage(cases)
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$sampled, 4)
    expect_equal(ld$coverage, 1)
    expect_equal(levels(q$data$.panel)[2], "Sequencing coverage")
})

test_that("facet_coverage handles Date axes and auto-detects columns", {
    tr <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:0.5):1);")
    p <- ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    dates <- seq(as.Date("2016-01-01"), as.Date("2019-12-31"), by = "year")
    cases <- data.frame(date = dates, cases = c(1, 10, 20, 40))
    q <- p + facet_coverage(cases, binwidth = "year")
    b <- ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    ld <- q$layers[[length(q$layers)]]$data
    expect_true(all(c("sampled", "cases", "coverage") %in% names(ld)))
    expect_true(all(ld$coverage >= 0))
    expect_error(p + facet_coverage(data.frame(date = dates, value = letters[1:4])),
                 "numeric")
})
