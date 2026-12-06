# Plots of raw and cleaned quote data, made before any model is fitted.

.hfda_market_data <- function(data, columns) {
  if (!is.data.frame(data) || !nrow(data) ||
      !all(c("datetime", columns) %in% names(data)) ||
      !inherits(data$datetime, "POSIXct") || anyNA(data$datetime) ||
      is.unsorted(data$datetime)) {
    stop("data must have ordered POSIXct datetime and the requested columns", call. = FALSE)
  }
  for (column in columns) {
    if (!is.numeric(data[[column]]) || any(!is.finite(data[[column]]))) {
      stop(column, " must contain finite numeric values", call. = FALSE)
    }
  }
}

plot_quotes <- function(data, columns = c("BidTick", "AskTick", "Pure")) {
  if (!is.character(columns) || !length(columns) || anyNA(columns) ||
      anyDuplicated(columns) || "datetime" %in% columns) {
    stop("columns must contain unique price column names", call. = FALSE)
  }
  .hfda_market_data(data, columns)
  prices <- do.call(rbind, lapply(columns, function(column) {
    data.frame(datetime = data$datetime, price = data[[column]], series = column)
  }))
  ggplot2::ggplot(prices, ggplot2::aes(x = datetime, y = price, colour = series)) +
    ggplot2::geom_step() +
    ggplot2::labs(x = "Time", y = "Price in ticks", colour = NULL) +
    ggplot2::theme_bw()
}

# Raw quotes may contain missing Ask or Bid values from partial quote updates.
.hfda_raw_data <- function(data) {
  if (!is.data.frame(data) || !nrow(data) || !all(c("datetime", "Ask", "Bid") %in% names(data)) ||
      !inherits(data$datetime, "POSIXct") || anyNA(data$datetime) ||
      is.unsorted(data$datetime) || !is.numeric(data$Ask) || !is.numeric(data$Bid) ||
      any(is.infinite(data$Ask)) || any(is.infinite(data$Bid))) {
    stop("Raw quotes must have ordered POSIXct datetime and numeric Ask and Bid columns",
         call. = FALSE)
  }
}

# Plots raw Ask and Bid prices, as read by read_raw_quotes() in Cleaning.R.
plot_raw_quotes <- function(data) {
  .hfda_raw_data(data)
  prices <- rbind(data.frame(datetime = data$datetime, price = data$Ask, series = "Ask"),
                  data.frame(datetime = data$datetime, price = data$Bid, series = "Bid"))
  prices <- prices[!is.na(prices$price), , drop = FALSE]
  if (!nrow(prices)) stop("No raw Ask or Bid prices to plot", call. = FALSE)
  ggplot2::ggplot(prices, ggplot2::aes(x = datetime, y = price, colour = series)) +
    ggplot2::geom_step() +
    ggplot2::labs(x = "Time", y = "Price", colour = NULL) +
    ggplot2::theme_bw()
}

# The interval is [begin, end); empty bins are retained.
summarize_activity <- function(data, begin, end, interval_seconds = 3600,
                               price_column = "Pure") {
  if (!is.character(price_column) || length(price_column) != 1L ||
      is.na(price_column) || !nzchar(price_column)) stop("Invalid price column", call. = FALSE)
  .hfda_market_data(data, c("Return", price_column))
  if (!inherits(begin, "POSIXct") || length(begin) != 1L || is.na(begin) ||
      !inherits(end, "POSIXct") || length(end) != 1L || is.na(end) ||
      end <= begin || !is.numeric(interval_seconds) || length(interval_seconds) != 1L ||
      !is.finite(interval_seconds) || interval_seconds <= 0) {
    stop("begin and end must be ordered POSIXct values and interval_seconds positive",
         call. = FALSE)
  }
  n <- ceiling(as.numeric(difftime(end, begin, units = "secs")) / interval_seconds)
  if (!is.finite(n) || n > .Machine$integer.max) stop("Too many activity intervals", call. = FALSE)
  starts <- begin + seq.int(0, n - 1) * interval_seconds
  inside <- data$datetime >= begin & data$datetime < end
  selected <- data[inside, , drop = FALSE]
  bins <- floor(as.numeric(difftime(selected$datetime, begin, units = "secs")) /
                  interval_seconds) + 1L
  result <- data.frame(datetime = starts, observations = integer(n), changes = integer(n),
                       positive = integer(n), negative = integer(n), price_sd = NA_real_)
  if (length(bins)) {
    for (index in split(seq_along(bins), bins)) {
      i <- bins[index[1L]]
      returns <- selected$Return[index]
      result$observations[i] <- length(index)
      result$changes[i] <- sum(returns != 0)
      result$positive[i] <- sum(returns > 0)
      result$negative[i] <- sum(returns < 0)
      if (length(index) > 1L) result$price_sd[i] <- stats::sd(selected[[price_column]][index])
    }
  }
  result
}

plot_activity <- function(activity, measure = c("changes", "positive", "negative", "price_sd")) {
  measure <- match.arg(measure)
  if (!is.data.frame(activity) || !nrow(activity) ||
      !all(c("datetime", measure) %in% names(activity)) ||
      !inherits(activity$datetime, "POSIXct") || anyNA(activity$datetime) ||
      !is.numeric(activity[[measure]]) || any(is.infinite(activity[[measure]]))) {
    stop("activity must be a table from summarize_activity", call. = FALSE)
  }
  activity$value <- activity[[measure]]
  label <- c(changes = "Number of price changes", positive = "Number of positive changes",
             negative = "Number of negative changes",
             price_sd = "Price standard deviation (ticks)")[[measure]]
  ggplot2::ggplot(activity, ggplot2::aes(x = datetime, y = value)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::labs(x = "Interval start", y = label) + ggplot2::theme_bw()
}

plot_jumps <- function(data) {
  .hfda_market_data(data, "Return")
  jumps <- data[data$Return != 0, , drop = FALSE]
  if (!nrow(jumps)) stop("No nonzero returns to plot", call. = FALSE)
  ggplot2::ggplot(jumps, ggplot2::aes(x = datetime, y = Return)) +
    ggplot2::geom_point() + ggplot2::labs(x = "Time", y = "Jump") +
    ggplot2::theme_bw()
}

plot_interarrivals <- function(interarrivals, type = c("series", "distribution")) {
  type <- match.arg(type)
  if (!is.numeric(interarrivals) || length(interarrivals) < 2L ||
      any(!is.finite(interarrivals)) || any(interarrivals <= 0)) {
    stop("interarrivals must contain at least two positive finite values", call. = FALSE)
  }
  if (type == "distribution" &&
      (!is.finite(stats::sd(interarrivals)) || stats::sd(interarrivals) == 0)) {
    stop("A density plot requires nonconstant interarrivals", call. = FALSE)
  }
  data <- data.frame(index = seq_along(interarrivals), duration = interarrivals)
  if (type == "series") {
    ggplot2::ggplot(data, ggplot2::aes(x = index, y = duration)) +
      ggplot2::geom_line() + ggplot2::labs(x = "Event", y = "Interarrival (seconds)") +
      ggplot2::theme_bw()
  } else {
    ggplot2::ggplot(data, ggplot2::aes(x = duration)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
                              bins = 30, fill = "steelblue", colour = "white") +
      ggplot2::geom_density() +
      ggplot2::labs(x = "Interarrival (seconds)", y = "Density") +
      ggplot2::theme_bw()
  }
}

plot_acf_series <- function(series, lag_max = 100, confidence = 0.95) {
  if (is.numeric(series)) series <- list(Observed = series)
  if (!is.list(series) || !length(series) || is.null(names(series)) ||
      anyNA(names(series)) || any(!nzchar(names(series))) || anyDuplicated(names(series)) ||
      !is.numeric(lag_max) || length(lag_max) != 1L || !is.finite(lag_max) ||
      lag_max < 1 || lag_max != floor(lag_max) ||
      !is.numeric(confidence) || length(confidence) != 1L || !is.finite(confidence) ||
      confidence <= 0 || confidence >= 1) {
    stop("Provide named numeric series, a positive integer lag_max, and valid confidence",
         call. = FALSE)
  }
  rows <- lapply(names(series), function(name) {
    x <- series[[name]]
    if (!is.numeric(x) || length(x) < 2L || any(!is.finite(x)) ||
        !is.finite(stats::sd(x)) || stats::sd(x) == 0) {
      stop("Each series must have at least two finite, nonconstant observations: ", name,
           call. = FALSE)
    }
    values <- stats::acf(x, lag.max = min(lag_max, length(x) - 1L), plot = FALSE)
    data.frame(series = name, lag = as.numeric(values$lag), acf = as.numeric(values$acf),
               bound = stats::qnorm((1 + confidence) / 2) / sqrt(length(x)))
  })
  acf_data <- do.call(rbind, rows)
  bounds <- unique(acf_data[c("series", "bound")])
  ggplot2::ggplot(acf_data, ggplot2::aes(x = lag, y = acf)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_hline(data = bounds, ggplot2::aes(yintercept = bound),
                        linetype = "dashed") +
    ggplot2::geom_hline(data = bounds, ggplot2::aes(yintercept = -bound),
                        linetype = "dashed") +
    ggplot2::facet_wrap(~series) +
    ggplot2::labs(x = "Lag", y = "Autocorrelation") + ggplot2::theme_bw()
}

.hfda_data_plot_types <- c("quotes", "jumps", "price_changes", "price_sd",
                           "interarrival_series", "interarrival_distribution",
                           "acf_interarrivals", "acf_jumps", "acf_squared_jumps")

.hfda_data_plot_args <- function(instrument, begin, end, plots) {
  if (!is.character(instrument) || length(instrument) != 1L || is.na(instrument) ||
      !grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", instrument)) {
    stop("instrument must be one name of letters, digits, '.', '_' or '-'", call. = FALSE)
  }
  if (!inherits(begin, "POSIXct") || length(begin) != 1L || is.na(begin) ||
      !inherits(end, "POSIXct") || length(end) != 1L || is.na(end) || end <= begin) {
    stop("begin and end must be ordered POSIXct values", call. = FALSE)
  }
  if (!is.character(plots) || !length(plots) || anyNA(plots) || anyDuplicated(plots) ||
      any(!plots %in% .hfda_data_plot_types)) {
    stop("plots must be unique names from: ", paste(.hfda_data_plot_types, collapse = ", "),
         call. = FALSE)
  }
}

.hfda_time_stamp <- function(time) format(time, "%Y%m%dT%H%M%S", tz = "UTC")

.hfda_window_label <- function(kind, begin, end) {
  paste0(kind, " data, ", format(begin, "%Y-%m-%d %H:%M:%S", tz = "UTC"), " to ",
         format(end, "%Y-%m-%d %H:%M:%S", tz = "UTC"), " UTC")
}

.hfda_duration_label <- function(seconds) {
  for (unit in c("hour", "minute", "second")) {
    count <- seconds / c(hour = 3600, minute = 60, second = 1)[[unit]]
    if (count == floor(count)) {
      return(paste(format(count, scientific = FALSE), if (count == 1) unit else paste0(unit, "s")))
    }
  }
  paste(format(seconds), "seconds")
}

# Uses the rows in [begin, end) and titles each plot with the instrument and window.
data_plots <- function(data, instrument, begin, end, plots = .hfda_data_plot_types,
                       price_column = "Pure", interval_seconds = 3600, lag_max = 100,
                       scripts_dir = file.path("scripts", "modeling")) {
  .hfda_data_plot_args(instrument, begin, end, plots)
  .hfda_market_data(data, character())
  window <- data[data$datetime >= begin & data$datetime < end, , drop = FALSE]
  if (!nrow(window)) stop("No observations between begin and end", call. = FALSE)
  interarrival_plots <- c("interarrival_series", "interarrival_distribution", "acf_interarrivals")
  jump_plots <- c("acf_jumps", "acf_squared_jumps")
  if (any(plots %in% c(interarrival_plots, jump_plots))) {
    helper <- file.path(scripts_dir, "HighFrequencyFunctions.R")
    if (!file.exists(helper)) stop("Required script not found: ", helper, call. = FALSE)
    env <- new.env(parent = environment())
    source(helper, local = env)
    # The first entry is missing because it has no earlier price change in the window.
    if (any(plots %in% interarrival_plots)) {
      interarrivals <- env$extract_interarrivals(window)$interarrivals[-1L]
    }
    if (any(plots %in% jump_plots)) jumps <- env$extract_returns(window)$all_returns
  }
  if (any(plots %in% c("price_changes", "price_sd"))) {
    activity <- summarize_activity(window, begin, end, interval_seconds, price_column)
    interval <- .hfda_duration_label(interval_seconds)
  }
  build <- function(type) {
    switch(type,
      quotes = list(plot_quotes(window, unique(c("BidTick", "AskTick", price_column))),
                    "Quotes in ticks"),
      jumps = list(plot_jumps(window), "Price changes (jumps) in ticks"),
      price_changes = list(plot_activity(activity, "changes"),
                           paste("Number of price changes per", interval)),
      price_sd = list(plot_activity(activity, "price_sd"),
                      paste("Standard deviation of", price_column, "per", interval)),
      interarrival_series = list(plot_interarrivals(interarrivals, "series"),
                                 "Interarrival times between price changes"),
      interarrival_distribution = list(plot_interarrivals(interarrivals, "distribution"),
                                       "Distribution of interarrival times"),
      acf_interarrivals = list(plot_acf_series(list("Interarrival times" = interarrivals),
                                               lag_max),
                               "Autocorrelation of interarrival times"),
      acf_jumps = list(plot_acf_series(list(Jumps = jumps), lag_max),
                       "Autocorrelation of jumps"),
      acf_squared_jumps = list(plot_acf_series(list("Squared jumps" = jumps^2), lag_max),
                               "Autocorrelation of squared jumps"))
  }
  window_label <- .hfda_window_label("Clean", begin, end)
  result <- lapply(plots, function(type) {
    made <- tryCatch(build(type), error = function(e) {
      stop("Could not make the ", type, " plot: ", conditionMessage(e), call. = FALSE)
    })
    made[[1]] + ggplot2::labs(title = paste0(instrument, ": ", made[[2]]),
                              subtitle = window_label)
  })
  names(result) <- plots
  result
}

# Saves to <output_dir>/<market>/<instrument>/data/ with save_plot() from SavePlots.R,
# naming each file <instrument>_data_<plot>_<begin>_<end>.<device>.
# Every plot is made before any file is written. Other arguments go to data_plots().
save_data_plots <- function(data, instrument, begin, end, plots = .hfda_data_plot_types,
                            market = "FX", output_dir = file.path("results", "plots"),
                            device = c("pdf", "png"), overwrite = FALSE, ...) {
  device <- match.arg(device)
  .hfda_data_plot_args(instrument, begin, end, plots)
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("overwrite must be TRUE or FALSE", call. = FALSE)
  }
  file_names <- paste(plots, .hfda_time_stamp(begin), .hfda_time_stamp(end), sep = "_")
  paths <- plot_file(instrument, "data", file_names, market, output_dir, device)
  existing <- paths[file.exists(paths)]
  if (length(existing) && !overwrite) {
    stop("Output already exists: ", paste(basename(existing), collapse = ", "), call. = FALSE)
  }
  made <- data_plots(data, instrument, begin, end, plots, ...)
  square <- c("interarrival_distribution", "acf_interarrivals", "acf_jumps", "acf_squared_jumps")
  for (i in seq_along(plots)) {
    save_plot(made[[plots[i]]], instrument, "data", file_names[i], market, output_dir, device,
              width = if (plots[i] %in% square) 200 else 400, height = 200, overwrite = TRUE)
  }
  names(paths) <- plots
  invisible(paths)
}

# Saves one raw-quote plot of [begin, end) to <output_dir>/<market>/<instrument>/raw/,
# named <instrument>_raw_quotes_<begin>_<end>.<device>.
save_raw_plots <- function(data, instrument, begin, end, market = "FX",
                           output_dir = file.path("results", "plots"),
                           device = c("pdf", "png"), overwrite = FALSE) {
  device <- match.arg(device)
  .hfda_data_plot_args(instrument, begin, end, "quotes")
  .hfda_raw_data(data)
  window <- data[data$datetime >= begin & data$datetime < end, , drop = FALSE]
  if (!nrow(window)) stop("No observations between begin and end", call. = FALSE)
  plot <- plot_raw_quotes(window) +
    ggplot2::labs(title = paste0(instrument, ": Raw quotes"),
                  subtitle = .hfda_window_label("Raw", begin, end))
  save_plot(plot, instrument, "raw",
            paste("quotes", .hfda_time_stamp(begin), .hfda_time_stamp(end), sep = "_"),
            market, output_dir, device, overwrite = overwrite)
}

# Saves one quote plot per hour of [begin, end) to the hourly subfolder of data/ for
# cleaned quotes or raw/ for raw quotes. Hours without quotes are skipped and counted.
save_hourly_plots <- function(data, instrument, begin, end, kind = c("clean", "raw"),
                              market = "FX", output_dir = file.path("results", "plots"),
                              device = c("pdf", "png"), overwrite = FALSE) {
  kind <- match.arg(kind)
  device <- match.arg(device)
  .hfda_data_plot_args(instrument, begin, end, "quotes")
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("overwrite must be TRUE or FALSE", call. = FALSE)
  }
  if (kind == "clean") .hfda_market_data(data, c("BidTick", "AskTick", "Pure")) else {
    .hfda_raw_data(data)
  }
  starts <- seq(begin, end, by = 3600)
  starts <- starts[starts < end]
  ends <- starts + 3600
  ends[ends > end] <- end
  # Row ranges of each hour [start, end), found by binary search on the ordered times.
  times <- as.numeric(data$datetime)
  first <- findInterval(as.numeric(starts), times, left.open = TRUE) + 1L
  last <- findInterval(as.numeric(ends), times, left.open = TRUE)
  used <- which(first <= last)
  if (!length(used)) stop("No observations between begin and end", call. = FALSE)
  category <- if (kind == "clean") "data" else "raw"
  file_names <- paste("quotes", .hfda_time_stamp(starts[used]), .hfda_time_stamp(ends[used]),
                      sep = "_")
  paths <- plot_file(instrument, category, file_names, market, output_dir, device, "hourly")
  existing <- paths[file.exists(paths)]
  if (length(existing) && !overwrite) {
    stop("Output already exists for ", length(existing), " hour(s), such as ",
         basename(existing[1]), call. = FALSE)
  }
  for (k in seq_along(used)) {
    i <- used[k]
    window <- data[first[i]:last[i], , drop = FALSE]
    plot <- if (kind == "clean") plot_quotes(window) else plot_raw_quotes(window)
    plot <- plot + ggplot2::labs(
      title = paste0(instrument, if (kind == "clean") ": Quotes in ticks" else ": Raw quotes"),
      subtitle = .hfda_window_label(if (kind == "clean") "Clean" else "Raw", starts[i], ends[i]))
    save_plot(plot, instrument, category, file_names[k], market, output_dir, device,
              overwrite = TRUE, subfolder = "hourly")
  }
  skipped <- length(starts) - length(used)
  if (skipped) message("Skipped ", skipped, " hour(s) without quotes")
  invisible(paths)
}
