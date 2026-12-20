## internal helpers ---------------------------------------------------------

## inspect the time column of a ggtree plot object
.tip_time <- function(tree_data, time = NULL) {
    tips <- tree_data[tree_data$isTip, , drop = FALSE]
    if (is.null(time)) {
        return(tips$x)
    }
    if (!time %in% names(tips)) {
        stop("column `", time, "` was not found in the tree data", call. = FALSE)
    }
    tips[[time]]
}

## resolve a tip's state, climbing to the nearest ancestor when the tip
## itself has no value (e.g. clade assigned to internal nodes only)
.nearest_tip_state <- function(tree_data, column) {
    if (!column %in% names(tree_data)) {
        stop("column `", column, "` was not found in the tree data", call. = FALSE)
    }
    state <- tree_data[[column]]
    if (is.factor(state)) {
        state <- as.character(state)
    }
    node <- tree_data$node
    parent <- tree_data$parent
    parent_index <- match(parent, node)
    tip_index <- which(tree_data$isTip)
    if (!length(tip_index)) {
        stop("no tips found in the tree data", call. = FALSE)
    }
    res <- lapply(tip_index, function(i) {
        k <- i
        repeat {
            v <- state[k]
            if (!is.na(v)) return(v)
            pk <- parent_index[k]
            if (is.na(pk) || pk == k) return(NA)
            k <- pk
        }
    })
    res <- unlist(res, use.names = FALSE)
    if (is.logical(res)) {
        res <- as.character(res)
    }
    res
}

## bin a Date or numeric time vector. Returns the bin midpoint for every
## input value and the width of the bins in the units of `x`.
.bin_time <- function(x, binwidth = NULL) {
    x <- x[!is.na(x)]
    if (!length(x)) {
        stop("no non-missing time values", call. = FALSE)
    }
    if (inherits(x, "Date")) {
        if (is.null(binwidth)) {
            binwidth <- "month"
        }
        rng <- range(x)
        if (is.numeric(binwidth)) {
            step <- as.numeric(binwidth)
            if (step <= 0) stop("`binwidth` must be positive", call. = FALSE)
            start <- as.Date(floor(as.numeric(rng[1]) / step) * step,
                             origin = "1970-01-01")
            end <- as.Date(ceiling(as.numeric(rng[2]) / step) * step,
                           origin = "1970-01-01")
            breaks <- seq(start, end + step, by = step)
        } else {
            binwidth <- match.arg(binwidth,
                                  c("day", "week", "month", "quarter", "year"))
            start <- switch(binwidth,
                day = rng[1],
                week = rng[1] - (as.integer(format(rng[1], "%u")) - 1L),
                month = as.Date(format(rng[1], "%Y-%m-01")),
                quarter = {
                    m <- as.integer(format(rng[1], "%m"))
                    as.Date(sprintf("%s-%02d-01", format(rng[1], "%Y"),
                                    ((m - 1L) %/% 3L) * 3L + 1L))
                },
                year = as.Date(sprintf("%s-01-01", format(rng[1], "%Y")))
            )
            by <- switch(binwidth,
                         day = "day", week = "week", month = "month",
                         quarter = "3 months", year = "year")
            pad <- switch(binwidth, day = 1, week = 7, month = 31,
                          quarter = 92, year = 366)
            breaks <- seq(start, rng[2] + pad, by = by)
        }
        if (.tails(breaks) <= rng[2]) {
            stop("internal error: time breaks do not cover the data", call. = FALSE)
        }
        bins <- cut(x, breaks = breaks, right = FALSE, include.lowest = TRUE)
        index <- as.integer(bins)
        mids_num <- (as.numeric(breaks[-length(breaks)]) +
                     as.numeric(breaks[-1])) / 2
        mids <- as.Date(mids_num, origin = "1970-01-01")
        width <- stats::median(as.numeric(diff(breaks)))
        return(list(mid = mids[index], width = width, breaks = breaks))
    }
    if (is.numeric(x)) {
        if (is.null(binwidth)) {
            binwidth <- 0.25
        }
        if (!is.numeric(binwidth) || binwidth <= 0) {
            stop("`binwidth` must be a positive number for numeric time",
                 call. = FALSE)
        }
        rng <- range(x)
        start <- floor(rng[1] / binwidth) * binwidth
        end <- ceiling(rng[2] / binwidth) * binwidth
        if (end <= rng[2]) {
            end <- end + binwidth
        }
        breaks <- seq(start, end, by = binwidth)
        bins <- cut(x, breaks = breaks, right = FALSE, include.lowest = TRUE)
        index <- as.integer(bins)
        mids <- breaks[-length(breaks)] + binwidth / 2
        return(list(mid = mids[index], width = binwidth, breaks = breaks))
    }
    stop("time should be a Date or numeric vector", call. = FALSE)
}

.tails <- function(x) x[length(x)]

.tree_layout <- function(plot) {
    layout <- tryCatch(get("layout", envir = plot$plot_env),
                       error = function(e) NULL)
    if (!is.character(layout) || length(layout) != 1) {
        layout <- attr(plot$data, "layout")
    }
    if (!is.character(layout) || length(layout) != 1) {
        return(NULL)
    }
    layout
}

## bin values using precomputed breaks from .bin_time()
.bin_using_breaks <- function(x, breaks) {
    idx <- as.integer(cut(x, breaks = breaks, right = FALSE,
                          include.lowest = TRUE))
    mids_num <- (as.numeric(breaks[-length(breaks)]) +
                 as.numeric(breaks[-1])) / 2
    if (inherits(breaks, "Date") || inherits(breaks, "POSIXt")) {
        mids <- as.Date(mids_num, origin = "1970-01-01")
    } else {
        mids <- mids_num
    }
    mids[idx]
}

## coerce an external time vector to the same class/scale as the tree time
.as_time_like <- function(x, template) {
    if (inherits(template, "Date")) {
        if (inherits(x, "Date")) return(x)
        if (inherits(x, "POSIXt")) return(as.Date(x))
        d <- suppressWarnings(tryCatch(as.Date(x), error = function(e) NULL))
        if (is.null(d) || anyNA(d[!is.na(x)])) {
            stop("case times could not be converted to Date", call. = FALSE)
        }
        return(d)
    }
    if (is.numeric(template)) {
        if (inherits(x, "Date") || inherits(x, "POSIXt")) {
            stop("case times should be numeric to match the tree time scale",
                 call. = FALSE)
        }
        num <- suppressWarnings(as.numeric(x))
        if (anyNA(num[!is.na(x)])) {
            stop("case times could not be converted to numeric", call. = FALSE)
        }
        return(num)
    }
    stop("unsupported tree time scale", call. = FALSE)
}

## resolve an aesthetic quosure to its column name (handles .data$x in ggplot2 3.5+)
.aesthetic_name <- function(x) {
    lbl <- rlang::as_label(x)
    sub("^\\.data\\$", "", lbl)
}

