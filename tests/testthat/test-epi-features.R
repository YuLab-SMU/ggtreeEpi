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

test_that("facet_epi_curve counts line-list cases without y", {
    tr <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
    p <- ggtree::ggtree(tr)
    ll <- data.frame(onset = c(1, 1, 1, 2, 2))
    q <- p + facet_epi_curve(ll, mapping = ggplot2::aes(x = onset),
                             binwidth = 0.5)
    b <- ggplot2::ggplot_build(q)
    expect_length(b$layout$panel_params, 2)
    ld <- q$layers[[length(q$layers)]]$data
    expect_equal(sum(ld$.count), 5L)
    expect_true(all(c(".bin", ".count") %in% colnames(ld)))

    ## stacked by status
    ll2 <- data.frame(onset = c(1, 1, 2, 2),
                      status = c("confirmed", "probable", "confirmed", "confirmed"))
    q2 <- p + facet_epi_curve(ll2,
        mapping = ggplot2::aes(x = onset, fill = status), binwidth = 0.5)
    ld2 <- q2$layers[[length(q2$layers)]]$data
    expect_equal(sum(ld2$.count), 4L)
    expect_true("status" %in% colnames(ld2))
})

test_that("facet_coverage rejects negative case counts", {
    tr <- ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);")
    p <- ggtree::ggtree(tr)
    expect_error(
        p + facet_coverage(data.frame(time = c(1, 2), cases = c(-1, 5)),
                           binwidth = 0.5),
        "negative")
})

test_that("snp_clusters validates the distance matrix", {
    bad <- matrix(c(0, 1, 9, 0), 2, dimnames = list(c("a", "b"), c("a", "b")))
    expect_error(snp_clusters(bad, 5), "symmetric")
    neg <- matrix(c(0, -1, -1, 0), 2, dimnames = list(c("a", "b"), c("a", "b")))
    expect_error(snp_clusters(neg, 5), "negative")
    nz <- matrix(c(1, 1, 1, 1), 2, dimnames = list(c("a", "b"), c("a", "b")))
    expect_error(snp_clusters(nz, 5), "zero diagonal")
})

test_that("transmission_tree rejects a single case", {
    expect_error(
        transmission_tree(data.frame(case = "A", infector = NA, time = 0)),
        "at least two cases")
})

test_that("geom_migration_chord handles self-loops and a single state", {
    ## self-loops are dropped with a warning, remaining chords are kept
    mixed <- data.frame(from = c("A", "A", "B"), to = c("A", "B", "A"),
                        count = c(3, 2, 1))
    expect_warning(layers <- geom_migration_chord(mixed), "same state")
    expect_type(layers, "list")
    q <- ggplot2::ggplot() + layers
    expect_s3_class(ggplot2::ggplot_build(q), "ggplot_built")

    ## only self-loops: clear error explaining why nothing can be drawn
    only_self <- data.frame(from = "A", to = "A", count = 2)
    expect_error(suppressWarnings(geom_migration_chord(only_self)),
                 "no transitions between different states")
})

test_that("facet_clade_freq smooth models behave as documented", {
    set.seed(42)
    tr <- ape::rtree(40)
    tr$edge.length <- tr$edge.length * 2
    p <- ggtree::ggtree(tr, mrsd = as.Date("2020-01-01"), as.Date = TRUE)
    md <- data.frame(label = tr$tip.label,
                     clade = sample(c("A", "B", "C"), 40, TRUE,
                                    prob = c(.5, .3, .2)))
    p <- ggtree::`%<+%`(p, md)

    q <- p + facet_clade_freq("clade", binwidth = "quarter", smooth = TRUE)
    d <- q$layers[[length(q$layers)]]$data
    ## compositional: proportions sum to one at every fitted time point
    sums <- tapply(d$.fit, as.character(d$.x), sum)
    expect_true(all(abs(sums - 1) < 1e-8))
    expect_true(all(d$.lower <= d$.fit + 1e-9))
    expect_true(all(d$.fit <= d$.upper + 1e-9))
    expect_true(all(d$.lower >= 0 & d$.upper <= 1))

    ## independent model is still available
    q2 <- p + facet_clade_freq("clade", binwidth = "quarter", smooth = TRUE,
                               smooth_model = "independent")
    d2 <- q2$layers[[length(q2$layers)]]$data
    sums2 <- tapply(d2$.fit, as.character(d2$.x), sum)
    expect_false(isTRUE(all.equal(unname(sums2), rep(1, length(sums2)))))
})
