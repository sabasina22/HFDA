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
  ggplot2::ggplot(activity, ggplot2::aes(x = datetime, y = value)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::labs(x = "Interval start", y = measure) + ggplot2::theme_bw()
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

plot_jump_distribution <- function(jumps, fitted = list(), max_jump = max(jumps)) {
  if (!is.numeric(jumps) || !length(jumps) || any(!is.finite(jumps)) ||
      any(jumps <= 0 | jumps != floor(jumps)) ||
      !is.numeric(max_jump) || length(max_jump) != 1L || !is.finite(max_jump) ||
      max_jump < 1 || max_jump != floor(max_jump) || max_jump > .Machine$integer.max) {
    stop("jumps and max_jump must be positive integers", call. = FALSE)
  }
  if (!is.list(fitted) || (length(fitted) && (is.null(names(fitted)) ||
      anyNA(names(fitted)) || any(!nzchar(names(fitted))) || anyDuplicated(names(fitted)) ||
      "Empirical" %in% names(fitted)))) stop("fitted must be a uniquely named list", call. = FALSE)
  values <- tabulate(jumps[jumps <= max_jump], nbins = max_jump) / length(jumps)
  rows <- list(data.frame(jump = seq_len(max_jump), probability = values, model = "Empirical"))
  for (name in names(fitted)) {
    x <- fitted[[name]]
    if (!is.numeric(x) || length(x) < max_jump || any(!is.finite(x)) ||
        any(x < 0 | x > 1)) stop("Invalid fitted probabilities for ", name, call. = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(jump = seq_len(max_jump),
                                             probability = x[seq_len(max_jump)], model = name)
  }
  ggplot2::ggplot(do.call(rbind, rows),
                  ggplot2::aes(x = jump, y = probability, colour = model, shape = model)) +
    ggplot2::geom_point() + ggplot2::labs(x = "Jump magnitude", y = "Probability",
                                         colour = NULL, shape = NULL) +
    ggplot2::theme_bw()
}

plot_density_fits <- function(observations, fitted) {
  if (!is.numeric(observations) || length(observations) < 2L ||
      any(!is.finite(observations)) || !is.finite(stats::sd(observations)) ||
      stats::sd(observations) == 0 ||
      !is.data.frame(fitted) || !nrow(fitted) ||
      !all(c("x", "density", "model") %in% names(fitted)) ||
      !is.numeric(fitted$x) || !is.numeric(fitted$density) ||
      any(!is.finite(fitted$x)) || any(!is.finite(fitted$density)) ||
      any(fitted$density < 0) ||
      !(is.character(fitted$model) || is.factor(fitted$model)) ||
      anyNA(fitted$model) || any(!nzchar(as.character(fitted$model)))) {
    stop("Provide finite, nonconstant observations and fitted x, density, and model columns",
         call. = FALSE)
  }
  ggplot2::ggplot() +
    ggplot2::geom_density(data = data.frame(value = observations),
                          ggplot2::aes(x = value), colour = "black") +
    ggplot2::geom_line(data = fitted,
                       ggplot2::aes(x = x, y = density, colour = model)) +
    ggplot2::labs(x = "Value", y = "Density", colour = NULL) +
    ggplot2::theme_bw()
}

plot_normal_qq <- function(observations) {
  if (!is.numeric(observations) || length(observations) < 2L ||
      any(!is.finite(observations))) stop("Provide at least two finite observations", call. = FALSE)
  ggplot2::ggplot(data.frame(value = observations), ggplot2::aes(sample = value)) +
    ggplot2::stat_qq() + ggplot2::stat_qq_line() +
    ggplot2::labs(x = "Normal quantiles", y = "Observed quantiles") +
    ggplot2::theme_bw()
}
