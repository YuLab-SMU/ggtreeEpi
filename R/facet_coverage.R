#' Sequencing coverage over time aligned with the tree
#'
#' Computes, for each time bin, the number of sampled tips divided by an
#' external case count and draws the coverage in a panel that shares the x axis
#' with the tree. Tip times and case times are binned with the same breaks.
#'
#' @param cases a data frame with a time column and a case count column.
#' @param time name of the column with the time of each tip, as in
#'   [facet_clade_freq()]. If `NULL`, the tip x coordinate is used.
#' @param cases_time name of the time column in `cases`. If `NULL`, a Date/POSIXt
#'   column or a column named time, date, week, month, year or t is used.
#' @param cases_value name of the case count column in `cases`. If `NULL`, a
#'   column named cases, count, n, value or incidence, or the first numeric
#'   column, is used.
#' @param binwidth bin width, as in [facet_clade_freq()]. The same breaks are
#'   applied to tip times and case times.
#' @param panel panel label.
#' @param ... additional arguments passed to [ggtree::facet_plot()], for
#'   example graphical parameters for the line layer.
#' @return a layer that can be added to a `ggtree` plot with `+`.
#' @export
#' @examples
#' \dontrun{
#' p <- ggtree(tr, mrsd = mrsd, as.Date = TRUE)
#' cases <- data.frame(date = seq(as.Date("2014-01-01"),
#'                                as.Date("2016-12-01"), by = "month"),
#'                     cases = 100)
#' p + facet_coverage(cases, binwidth = "year")
#' }
facet_coverage <- function(cases, time = NULL, cases_time = NULL,
                           cases_value = NULL, binwidth = NULL,
                           panel = "Sequencing coverage", ...) {
    structure(list(cases = cases, time = time, cases_time = cases_time,
                   cases_value = cases_value, binwidth = binwidth,
                   panel = panel, params = list(...)),
              class = "coverage_layer")
}

#' @method ggplot_add coverage_layer
#' @export
#' @importFrom ggplot2 ggplot_add
ggplot_add.coverage_layer <- function(object, plot, object_name, ...) {
    p <- plot
    td <- p$data
    if (is.null(td) || !is.data.frame(td)) {
        stop("facet_coverage() can only be added to a ggtree plot",
             call. = FALSE)
    }
    cases <- object$cases
    if (!is.data.frame(cases)) {
        stop("`cases` should be a data frame", call. = FALSE)
    }
    cases_time <- object$cases_time
    if (is.null(cases_time)) {
        date_cols <- names(cases)[vapply(cases,
            function(z) inherits(z, "Date") || inherits(z, "POSIXt"),
            logical(1))]
        if (length(date_cols)) {
            cases_time <- date_cols[1]
        } else {
            hit <- match(tolower(c("time", "date", "week", "month",
                                   "year", "t")),
                         tolower(names(cases)))
            hit <- hit[!is.na(hit)]
            if (length(hit)) cases_time <- names(cases)[hit[1]]
        }
    }
    if (is.null(cases_time) || !cases_time %in% names(cases)) {
        stop("could not find the case time column; supply `cases_time`",
             call. = FALSE)
    }
    cases_value <- object$cases_value
    if (is.null(cases_value)) {
        hit <- match(tolower(c("cases", "count", "n", "value", "incidence")),
                     tolower(names(cases)))
        hit <- hit[!is.na(hit)]
        if (length(hit)) {
            cases_value <- names(cases)[hit[1]]
        } else {
            num_cols <- names(cases)[vapply(cases, is.numeric, logical(1))]
            if (length(num_cols)) cases_value <- num_cols[1]
        }
    }
    if (is.null(cases_value) || !cases_value %in% names(cases)) {
        stop("could not find the case count column; supply `cases_value`",
             call. = FALSE)
    }
    if (!is.numeric(cases[[cases_value]])) {
        stop("`cases_value` should be a numeric column", call. = FALSE)
    }

    tip_times <- .tip_time(td, object$time)
    tip_times <- tip_times[!is.na(tip_times)]
    if (!length(tip_times)) {
        stop("no non-missing tip times", call. = FALSE)
    }
    case_times <- cases[[cases_time]]
    case_counts <- cases[[cases_value]]
    keep <- !is.na(case_times) & !is.na(case_counts)
    case_times <- case_times[keep]
    case_counts <- case_counts[keep]
    if (!length(case_times)) {
        stop("no non-missing case records", call. = FALSE)
    }
    case_times <- .as_time_like(case_times, tip_times)
    case_counts <- as.numeric(case_counts)
    if (anyNA(case_counts)) {
        stop("case counts should be numeric", call. = FALSE)
    }

    b <- .bin_time(c(tip_times, case_times), object$binwidth)
    tip_bin <- .bin_using_breaks(tip_times, b$breaks)
    case_bin <- .bin_using_breaks(case_times, b$breaks)
    sampled <- stats::aggregate(list(sampled = rep(1L, length(tip_bin))),
                                by = list(bin = tip_bin), FUN = sum)
    case_sum <- stats::aggregate(list(cases = case_counts),
                                 by = list(bin = case_bin), FUN = sum)
    dat <- merge(sampled, case_sum, by = "bin", all = TRUE)
    dat$sampled[is.na(dat$sampled)] <- 0L
    dat <- dat[!is.na(dat$cases) & dat$cases > 0, , drop = FALSE]
    if (!nrow(dat)) {
        stop("no time bin has a positive case count", call. = FALSE)
    }
    dat$coverage <- dat$sampled / dat$cases
    dat <- dat[order(dat$bin), , drop = FALSE]
    do.call(ggtree::facet_plot,
            c(list(p = p, panel = object$panel, data = dat,
                   geom = ggplot2::geom_line,
                   mapping = ggplot2::aes(x = .data$bin,
                                          y = .data$coverage),
                   align = "x"), object$params))
}
