#' Clade frequency over time aligned with the tree
#'
#' Computes the proportion of sampled tips belonging to each clade in
#' successive time bins and adds the result as a panel sharing the x axis
#' with the tree (through [ggtree::facet_plot()] with `align = "x"`).
#'
#' The clade of a tip is its own value in `clade`; if a tip has no value, the
#' value of its nearest ancestor is used. This matches trees in which clade
#' membership is annotated on internal nodes as well as tips (e.g. Nextstrain
#' node attributes).
#'
#' @param clade name of the column in the plot data with the clade assignment.
#' @param time name of the column with the time of each tip. If `NULL`
#'   (default) the x coordinate of the tips is used, which is the sampling time
#'   for a time-scaled tree produced by `ggtree(..., mrsd = ..., as.Date = TRUE)`
#'   or `ggtree(..., as.Date = TRUE)` with decimal-year branch lengths. For a
#'   tree not scaled to time, pass a tip date column here.
#' @param binwidth bin width. For a `Date` time vector one of `"day"`, `"week"`,
#'   `"month"` (default), `"quarter"`, `"year"`, or a number of days. For a
#'   numeric (decimal-year) time vector a number in years; default `0.25`.
#' @param normalize logical; stack bars to proportions (default `TRUE`) or
#'   plot raw counts. Ignored when `smooth = TRUE`.
#' @param smooth logical; when `TRUE`, fit a logistic regression for each clade
#'   over time (a natural spline with `df` degrees of freedom) and draw smoothed
#'   proportion trajectories with an approximate confidence ribbon instead of
#'   stacked bars.
#' @param smooth_model how clades are modelled when `smooth = TRUE`.
#'   `"compositional"` (default) fits a multinomial logit through `K - 1`
#'   binomial contrasts against a reference clade, so the fitted proportions of
#'   all clades sum to one at every time point, which is the model implied by
#'   compositional clade frequencies. `"independent"` fits each clade on its own
#'   against all other clades; the marginal curves then need not sum to one, but
#'   each curve describes that clade's own trend.
#' @param level confidence level of the ribbon when `smooth = TRUE`.
#' @param df degrees of freedom of the natural spline when `smooth = TRUE`.
#'   `NULL` uses `min(2, number of bins - 1)`; `df = 1` gives a logistic
#'   (constant log-odds growth) fit.
#' @param panel panel label.
#' @param ... additional arguments passed to [ggtree::facet_plot()], such as
#'   `width` or ggplot2 layer parameters. `width` defaults to 0.8 of the bin width.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' tr <- ape::rtree(6)
#' p <- ggtree::ggtree(tr)
#' p$data$clade <- rep(c("A", "B"), length.out = nrow(p$data))
#' p + facet_clade_freq(clade = "clade", binwidth = 0.5)
facet_clade_freq <- function(clade, time = NULL, binwidth = NULL,
                             normalize = TRUE, smooth = FALSE, level = 0.95,
                             df = NULL,
                             smooth_model = c("compositional", "independent"),
                             panel = "Clade frequency", ...) {
    smooth_model <- match.arg(smooth_model)
    structure(list(clade = clade, time = time, binwidth = binwidth,
                   normalize = normalize, smooth = smooth, level = level,
                   df = df, smooth_model = smooth_model, panel = panel,
                   params = list(...)), class = "clade_freq_layer")
}

#' @method ggplot_add clade_freq_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.clade_freq_layer <- function(object, plot, object_name, ...) {
    p <- plot
    if (is.null(p$data) || !is.data.frame(p$data)) {
        stop("facet_clade_freq() can only be added to a ggtree plot", call. = FALSE)
    }
    td <- p$data
    tips <- td[td$isTip, , drop = FALSE]
    state <- .nearest_tip_state(td, object$clade)
    tms <- .tip_time(td, object$time)
    if (length(tms) != nrow(tips)) {
        stop("the number of time values does not match the tips", call. = FALSE)
    }
    keep <- !is.na(tms) & !is.na(state)
    if (any(!keep)) {
        warning(sum(!keep), " tip(s) without a clade assignment or time were dropped",
                call. = FALSE)
    }
    if (!any(keep)) {
        stop("no tips have both a clade assignment and a time", call. = FALSE)
    }
    b <- .bin_time(tms[keep], object$binwidth)
    df <- data.frame(bin = b$mid, clade = state[keep], stringsAsFactors = FALSE)
    counts <- stats::aggregate(list(count = rep(1L, nrow(df))),
                               by = list(bin = df$bin, clade = df$clade),
                               FUN = length)
    counts$clade <- factor(counts$clade, levels = sort(unique(state[keep])))
    counts <- counts[order(counts$bin, counts$clade), , drop = FALSE]

    if (isTRUE(object$smooth)) {
        bins <- sort(unique(counts$bin))
        if (length(bins) < 2) {
            stop("at least two time bins are needed for smoothing", call. = FALSE)
        }
        clades <- levels(counts$clade)
        grid <- expand.grid(bin = bins, clade = factor(clades, levels = clades),
                            KEEP.OUT.ATTRS = FALSE)
        grid <- merge(grid, counts, by = c("bin", "clade"), all.x = TRUE)
        grid$count[is.na(grid$count)] <- 0L
        totals <- stats::aggregate(list(total = counts$count),
                                   by = list(bin = counts$bin), FUN = sum)
        grid$total <- totals$total[match(as.character(grid$bin),
                                         as.character(totals$bin))]
        ndf <- object$df
        if (is.null(ndf)) {
            ndf <- min(2L, max(1L, length(bins) - 1L))
        }
        ndf <- as.integer(ndf)
        if (ndf < 1L || ndf > length(bins) - 1L) {
            stop("`df` should be between 1 and the number of time bins minus one",
                 call. = FALSE)
        }
        bin_num <- as.numeric(grid$bin)
        xgrid <- seq(min(bin_num), max(bin_num), length.out = 100)
        z <- stats::qnorm(1 - (1 - object$level) / 2)
        xx <- if (inherits(counts$bin, "Date")) {
            as.Date(xgrid, origin = "1970-01-01")
        } else {
            xgrid
        }
        fit_form <- function() {
            if (ndf == 1L) {
                cbind(success, failure) ~ x
            } else {
                cbind(success, failure) ~ splines::ns(x, df = ndf)
            }
        }
        fit_one <- function(success, failure, x) {
            fit_data <- data.frame(success = success, failure = failure,
                                   x = x)
            ## glm warns about non-integer successes and fitted 0/1
            ## probabilities on small bins; those fits are still usable, so
            ## muffle the warnings instead of discarding the model
            fit <- tryCatch(
                suppressWarnings(
                    stats::glm(fit_form(), data = fit_data,
                               family = stats::binomial())),
                error = function(e) NULL)
            if (is.null(fit)) return(NULL)
            tryCatch(stats::predict(fit, newdata = data.frame(x = xgrid),
                                    type = "link", se.fit = TRUE),
                     error = function(e) NULL)
        }

        if (identical(object$smooth_model, "compositional")) {
            ## multinomial logit via K - 1 binomial contrasts against a
            ## reference clade; normalising by softmax keeps the proportions
            ## summing to one at every time point
            totals_by_clade <- tapply(grid$count, grid$clade, sum)
            ref <- names(totals_by_clade)[which.max(totals_by_clade)]
            eta <- list()
            eta[[ref]] <- list(fit = rep(0, length(xgrid)),
                               se = rep(0, length(xgrid)))
            for (cl in setdiff(clades, ref)) {
                sub <- grid[grid$clade %in% c(cl, ref), , drop = FALSE]
                wide <- merge(
                    sub[sub$clade == cl, c("bin", "count")],
                    sub[sub$clade == ref, c("bin", "count")],
                    by = "bin", suffixes = c(".cl", ".ref"))
                if (!nrow(wide) || sum(wide$count.cl) == 0L) next
                pr <- fit_one(wide$count.cl, wide$count.ref,
                              as.numeric(wide$bin))
                if (is.null(pr)) next
                eta[[cl]] <- list(fit = as.numeric(pr$fit),
                                  se = as.numeric(pr$se.fit))
            }
            if (length(eta) < 2L) {
                stop("could not fit smoothed clade frequencies",
                     call. = FALSE)
            }
            fitted_clades <- names(eta)
            dropped <- setdiff(clades, fitted_clades)
            if (length(dropped)) {
                warning("could not fit a trajectory for clade(s) ",
                        paste(dropped, collapse = ", "),
                        "; they are omitted from the panel", call. = FALSE)
            }
            ## softmax denominator: the reference contributes exp(0) = 1
            exp_all <- lapply(eta, function(z) exp(z$fit))
            denom <- 1 + Reduce(`+`, exp_all[setdiff(fitted_clades, ref)])
            predictions <- list()
            for (cl in fitted_clades) {
                num <- exp_all[[cl]]
                se <- eta[[cl]]$se
                ## sum of the other clades' weights; p = 1 / (1 + rest/num)
                ## keeps the arithmetic stable when the linear predictor is
                ## large, where num/(denom...) would give Inf/Inf
                rest <- denom - num
                ## vary this clade's linear predictor only, holding the rest
                lo_num <- exp(eta[[cl]]$fit - z * se)
                hi_num <- exp(eta[[cl]]$fit + z * se)
                predictions[[length(predictions) + 1L]] <- data.frame(
                    .x = xx,
                    .fit = 1 / (1 + rest / num),
                    .lower = 1 / (1 + rest / lo_num),
                    .upper = 1 / (1 + rest / hi_num),
                    clade = factor(cl, levels = clades)
                )
            }
        } else {
            predictions <- list()
            for (cl in clades) {
                sub <- grid[grid$clade == cl, , drop = FALSE]
                pr <- fit_one(sub$count, sub$total - sub$count,
                              as.numeric(sub$bin))
                if (is.null(pr)) next
                predictions[[length(predictions) + 1L]] <- data.frame(
                    .x = xx,
                    .fit = stats::plogis(pr$fit),
                    .lower = stats::plogis(pr$fit - z * pr$se.fit),
                    .upper = stats::plogis(pr$fit + z * pr$se.fit),
                    clade = factor(cl, levels = clades)
                )
            }
        }
        if (!length(predictions)) {
            stop("could not fit smoothed clade frequencies", call. = FALSE)
        }
        pred <- do.call(rbind, predictions)
        line_args <- object$params
        line_args$width <- NULL
        line_args$position <- NULL
        p <- do.call(ggtree::facet_plot,
                     c(list(p = p, panel = object$panel, data = pred,
                            geom = ggplot2::geom_ribbon,
                            mapping = ggplot2::aes(x = .data$.x,
                                                   ymin = .data$.lower,
                                                   ymax = .data$.upper,
                                                   fill = .data$clade),
                            align = "x", alpha = 0.2, inherit.aes = FALSE)))
        return(do.call(ggtree::facet_plot,
                       c(list(p = p, panel = object$panel, data = pred,
                              geom = ggplot2::geom_line,
                              mapping = ggplot2::aes(x = .data$.x,
                                                     y = .data$.fit,
                                                     colour = .data$clade),
                              align = "x"), line_args)))
    }

    pos <- if (object$normalize) "fill" else "stack"
    args <- object$params
    if (is.null(args$width)) {
        args$width <- 0.8 * b$width
    }
    if (is.null(args$position)) {
        args$position <- pos
    }
    do.call(ggtree::facet_plot,
            c(list(p = p, panel = object$panel, data = counts,
                   geom = ggplot2::geom_col,
                   mapping = ggplot2::aes(x = .data$bin, y = .data$count,
                                          fill = .data$clade),
                   align = "x"),
              args))
}
