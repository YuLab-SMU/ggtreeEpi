test_that("migration_summary counts transitions", {
    file <- system.file("extdata", "nextstrain.json", "minimal_v2.json",
                        package = "treeio")
    tr <- treeio::read.nextstrain.json(file)
    ms <- migration_summary(tr, "region")
    expect_s3_class(ms, "data.frame")
    expect_equal(colnames(ms), c("from", "to", "count", "proportion"))
    expect_true(all(ms$count > 0))
    expect_equal(sum(ms$proportion), 1, tolerance = 1e-8)
    expect_true(all(diff(ms$count) <= 0))
    m <- migration_summary(tr, "region", as_matrix = TRUE)
    expect_equal(sum(m), sum(ms$count))
    p <- ggtree(tr)
    expect_equal(migration_summary(p, "region"), ms)
})

test_that("geom_migration_matrix builds a tile layer", {
    file <- system.file("extdata", "nextstrain.json", "minimal_v2.json",
                        package = "treeio")
    tr <- treeio::read.nextstrain.json(file)
    ms <- migration_summary(tr, "region")
    q <- ggplot2::ggplot() + geom_migration_matrix(ms)
    b <- ggplot2::ggplot_build(q)
    expect_s3_class(b, "ggplot_built")
    expect_equal(nrow(b$data[[1]]), nrow(ms))
    m <- migration_summary(tr, "region", as_matrix = TRUE)
    q2 <- ggplot2::ggplot() + geom_migration_matrix(m)
    expect_s3_class(ggplot2::ggplot_build(q2), "ggplot_built")
})

test_that("geom_migration supports circular and fan layouts", {
    file <- system.file("extdata", "nextstrain.json", "minimal_v2.json",
                        package = "treeio")
    tr <- treeio::read.nextstrain.json(file)
    for (lay in c("circular", "fan", "inward_circular")) {
        p <- ggtree(tr, layout = lay) + geom_migration("region")
        expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
    }
})

test_that("geom_migration filters transitions by support", {
    file <- system.file("extdata", "nextstrain.json", "minimal_v2.json",
                        package = "treeio")
    tr <- treeio::read.nextstrain.json(file)
    p <- ggtree(tr)
    b0 <- ggplot2::ggplot_build(p + geom_migration("region"))
    n_all <- nrow(b0$data[[length(b0$data)]])
    p$data$support <- rep(c(0.1, 0.9), length.out = nrow(p$data))
    q <- p + geom_migration("region", prob = "support", min_prob = 0.5)
    b <- ggplot2::ggplot_build(q)
    expect_lt(nrow(b$data[[length(b$data)]]), n_all)
    expect_error(p + geom_migration("region", prob = "missing"),
                 "missing")
})

test_that("geom_mutation supports circular and fan layouts", {
    file <- system.file("extdata", "nextstrain.json", "mutations_v2.json",
                        package = "treeio")
    tr <- treeio::read.nextstrain.json(file)
    for (lay in c("circular", "fan")) {
        p <- ggtree(tr, layout = lay) + geom_mutation()
        expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
    }
})
