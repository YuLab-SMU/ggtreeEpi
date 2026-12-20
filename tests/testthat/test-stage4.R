test_that("transmission_tree converts infector data to a phylo tree", {
    cases <- data.frame(case = c("A", "B", "C", "D"),
                        infector = c(NA, "A", "B", "B"),
                        time = c(0, 1, 2, 3))
    tr <- transmission_tree(cases)
    expect_s3_class(tr, "phylo")
    expect_equal(sort(tr$tip.label), c("C", "D"))
    expect_equal(tr$Nnode, 2)
    expect_setequal(tr$node.label, c("A", "B"))
    expect_equal(nrow(tr$edge), 3)
    expect_s3_class(ggplot2::ggplot_build(ggtree(tr) + geom_tippoint() +
                                             geom_nodelab()), "ggplot_built")
    q <- ggtree(tr) + geom_tippoint() + geom_nodelab()
    expect_s3_class(ggplot2::ggplot_build(q), "ggplot_built")
})

test_that("transmission_tree handles unit branches and errors", {
    cases <- data.frame(case = c("A", "B"), infector = c(NA, "A"))
    tr <- transmission_tree(cases, time = NULL)
    expect_equal(tr$edge.length, 1)
    expect_error(transmission_tree(cases, time = "time"), "not found")
    bad <- data.frame(case = c("A", "B"), infector = c("B", "A"))
    expect_error(transmission_tree(bad, time = NULL), "root|cycle")
})

test_that("transmission_tree rejects decreasing times", {
    cases <- data.frame(case = c("A", "B"), infector = c(NA, "A"),
                        time = c(2, 1))
    expect_error(transmission_tree(cases), "time decreases")
})

test_that("geom_hpd adds an sf polygon layer", {
    skip_if_not_installed("sf")
    poly <- sf::st_sf(node = 1,
        geometry = sf::st_sfc(sf::st_polygon(list(
            rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0))))))
    q <- ggplot2::ggplot() + geom_hpd(poly, ggplot2::aes(fill = factor(node)))
    b <- ggplot2::ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_equal(nrow(b$data[[1]]), 1)
})
