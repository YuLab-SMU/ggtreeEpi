test_that("geom_migration_chord builds a chord diagram", {
    ms <- data.frame(from = c("A", "A", "B", "C"),
                     to = c("B", "C", "A", "B"),
                     count = c(5, 3, 2, 1))
    layers <- geom_migration_chord(ms)
    expect_type(layers, "list")
    expect_true(length(layers) >= 3)
    q <- ggplot2::ggplot() + layers
    b <- ggplot2::ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_true(any(vapply(layers, function(l) inherits(l$geom, "GeomPolygon"),
                           logical(1))))
    expect_error(geom_migration_chord(data.frame(from = "A")), "from, to and count")
})

test_that("geom_migration_flowmap builds links and nodes", {
    ms <- data.frame(from = c("A", "B"), to = c("B", "A"), count = c(3, 1))
    loc <- data.frame(state = c("A", "B"), lon = c(0, 10), lat = c(0, 10))
    layers <- geom_migration_flowmap(ms, loc)
    expect_type(layers, "list")
    expect_true(length(layers) >= 3)
    q <- ggplot2::ggplot() + layers
    b <- ggplot2::ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    link_geom <- vapply(layers, function(l) class(l$geom)[1], character(1))
    expect_true(any(grepl("GeomCurve", link_geom)))
    expect_true(any(grepl("GeomPoint", link_geom)))
    expect_error(geom_migration_flowmap(ms, data.frame(state = "A")),
                 "longitude/latitude")
})

test_that("facet_importation counts transitions into a region", {
    tr <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
    p <- ggtree::ggtree(tr)
    p$data$region <- c("A", "B", "A", "B", "A", "A", "A")
    q <- p + facet_importation("region", region = "B", binwidth = 0.5)
    b <- ggplot2::ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    ld <- q$layers[[length(q$layers)]]$data
    expect_true(all(ld$count >= 1))
    expect_equal(levels(q$data$.panel)[2], "Importation")
    q2 <- p + facet_importation("region", region = "X", binwidth = 0.5)
    expect_length(ggplot2::ggplot_build(q2)$layout$panel_params, 1)
})

test_that("facet_epi_curve aligns an epidemic curve with the tree", {
    tr <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
    p <- ggtree::ggtree(tr)
    cases <- data.frame(time = c(1, 2, 3), cases = c(2, 5, 3))
    q <- p + facet_epi_curve(cases, binwidth = 0.5)
    b <- ggplot2::ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(ld$cases, c(2, 5, 3))
    expect_equal(levels(q$data$.panel)[2], "Epidemic curve")
    stacked <- data.frame(time = c(1, 1, 2), cases = c(1, 2, 3),
                          status = c("confirmed", "probable", "confirmed"))
    q2 <- p + facet_epi_curve(stacked,
        mapping = ggplot2::aes(x = time, y = cases, fill = status),
        binwidth = 0.5)
    expect_s3_class(ggplot2::ggplot_build(q2), "ggplot_built")
    expect_error(p + facet_epi_curve(data.frame(time = 1)),
                 "time and cases")
})

test_that("snp_clusters and geom_cluster highlight clusters", {
    d <- matrix(c(0, 1, 5, 9,
                  1, 0, 6, 10,
                  5, 6, 0, 4,
                  9, 10, 4, 0), nrow = 4,
                dimnames = list(letters[1:4], letters[1:4]))
    cl <- snp_clusters(d, threshold = 5)
    expect_equal(colnames(cl), c("label", "cluster"))
    expect_equal(nrow(cl), 4)
    expect_true(all(grepl("^cluster_", cl$cluster)))
    expect_error(snp_clusters(d, threshold = -1), "non-negative")

    tr <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
    p <- ggtree::ggtree(tr)
    p <- ggtree::`%<+%`(p, cl)
    q <- p + geom_cluster()
    b <- ggplot2::ggplot_build(q)
    expect_length(b$layout$panel_params, 1)
    expect_equal(nrow(q$layers[[length(q$layers)]]$data), 2)
})
