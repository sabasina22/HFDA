plot_var <- function(results) {
  required <- c("end_time", "dist_time", "dist_jump", "alpha", "observed", "VaR", "ES",
                "exception")
  if (!is.data.frame(results) || !nrow(results) || !all(required %in% names(results))) {
    stop("results must be a nonempty result table from read_simulation_results", call. = FALSE)
  }
  if (length(unique(results$dist_time)) != 1L ||
      length(unique(results$dist_jump)) != 1L || length(unique(results$alpha)) != 1L) {
    stop("Select one time model, jump model, and probability before plotting", call. = FALSE)
  }
  if (anyDuplicated(results$end_time)) {
    stop("Forecast times must be unique; select a single horizon or result series", call. = FALSE)
  }
  results <- results[order(results$end_time), ]
  ggplot2::ggplot(results, ggplot2::aes(x = end_time)) +
    ggplot2::geom_line(ggplot2::aes(y = observed, colour = "Observed")) +
    ggplot2::geom_line(ggplot2::aes(y = VaR, colour = "VaR")) +
    ggplot2::geom_line(ggplot2::aes(y = ES, colour = "ES")) +
    ggplot2::geom_point(data = results[results$exception, , drop = FALSE],
                        ggplot2::aes(y = observed), colour = "red") +
    ggplot2::labs(x = "Forecast start", y = "Price", colour = NULL) +
    ggplot2::theme_bw()
}

plot_rate_distribution <- function(window, alpha = 0.05) {
  if (!is.numeric(window$rates) || length(window$rates) < 2L ||
      any(!is.finite(window$rates)) || !is.numeric(window$observed) ||
      length(window$observed) != 1L || !is.finite(window$observed) ||
      !is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("A forecast window with finite rates, an observed price, and valid alpha is required",
         call. = FALSE)
  }
  threshold <- unname(stats::quantile(window$rates, alpha))
  markers <- data.frame(price = c(window$observed, threshold,
                                  mean(window$rates[window$rates <= threshold])),
                        measure = c("Observed", "VaR", "ES"))
  ggplot2::ggplot(data.frame(price = window$rates), ggplot2::aes(x = price)) +
    ggplot2::geom_density() +
    ggplot2::geom_point(data = markers,
                        ggplot2::aes(x = price, y = 0, colour = measure),
                        inherit.aes = FALSE, size = 2) +
    ggplot2::labs(x = "Price", y = "Density", colour = NULL) +
    ggplot2::theme_bw()
}

plot_likelihood <- function(results, component = c("time", "positive", "negative")) {
  component <- match.arg(component)
  column <- paste0(component, "_nll")
  if (!is.data.frame(results) || !nrow(results) ||
      !all(c("alpha", "dist_time", "dist_jump", column) %in% names(results)) ||
      length(unique(results$alpha)) != 1L) {
    stop("Select one probability from a nonempty result table", call. = FALSE)
  }
  results <- results[!is.na(results[[column]]), , drop = FALSE]
  if (!nrow(results)) stop("No likelihood values are available for this component", call. = FALSE)
  results$log_likelihood <- -results[[column]]
  results$model <- paste(results$dist_time, results$dist_jump, sep = " / ")
  ggplot2::ggplot(results, ggplot2::aes(x = model, y = log_likelihood)) +
    ggplot2::geom_boxplot() +
    ggplot2::labs(x = "Time / jump model", y = "Log-likelihood") +
    ggplot2::theme_bw()
}

plot_parameter_summary <- function(summary, x_column, colour_column = NULL) {
  if (!is.data.frame(summary) || !nrow(summary) ||
      !is.character(x_column) || length(x_column) != 1L || is.na(x_column) ||
      !all(c(x_column, "parameter", "mean", "lower", "upper") %in% names(summary)) ||
      anyNA(summary[c(x_column, "parameter", "mean")]) ||
      !is.numeric(summary$mean) || any(!is.finite(summary$mean)) ||
      !is.numeric(summary$lower) || !is.numeric(summary$upper) ||
      any(is.infinite(summary$lower)) || any(is.infinite(summary$upper))) {
    stop("Provide a parameter summary and a valid x_column", call. = FALSE)
  }
  if (!is.null(colour_column) &&
      (!is.character(colour_column) || length(colour_column) != 1L ||
       is.na(colour_column) || !colour_column %in% names(summary) ||
       anyNA(summary[[colour_column]]))) stop("Invalid colour_column", call. = FALSE)
  summary$x_value <- summary[[x_column]]
  summary$series <- if (is.null(colour_column)) "Estimate" else summary[[colour_column]]
  if (anyDuplicated(summary[c("x_value", "parameter", "series")])) {
    stop("Select unique parameter estimates per x and series", call. = FALSE)
  }
  ggplot2::ggplot(summary,
                  ggplot2::aes(x = x_value, y = mean, colour = series, group = series)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper),
                           width = 0.15, na.rm = TRUE) +
    ggplot2::facet_wrap(~parameter, scales = "free_y") +
    ggplot2::labs(x = x_column, y = "Mean estimate", colour = NULL) +
    ggplot2::theme_bw()
}

# Legacy results need an explicit starting price and horizon when not recorded.
plot_sample_paths <- function(window, indices = 1:2, observed = NULL,
                              initial_price = window$initial_price,
                              horizon_seconds = window$horizon_seconds,
                              alpha = 0.05) {
  paths <- window$paths
  if (!is.list(paths) || !length(paths)) {
    stop("No saved paths; run the simulator with store_paths = TRUE", call. = FALSE)
  }
  if (!is.numeric(indices) || !length(indices) || any(!is.finite(indices)) ||
      any(indices != floor(indices)) || any(indices < 1 | indices > length(paths)) ||
      anyDuplicated(indices)) stop("indices must identify distinct saved paths", call. = FALSE)
  if (!is.numeric(initial_price) || length(initial_price) != 1L ||
      !is.finite(initial_price) || !is.numeric(horizon_seconds) ||
      length(horizon_seconds) != 1L || !is.finite(horizon_seconds) ||
      horizon_seconds <= 0 || !inherits(window$end_time, "POSIXct") ||
      length(window$end_time) != 1L || is.na(window$end_time)) {
    stop("A finite initial_price, positive horizon_seconds, and forecast end_time are required",
         call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1 || !is.numeric(window$rates) ||
      !length(window$rates) || any(!is.finite(window$rates))) {
    stop("A valid alpha and finite terminal rates are required", call. = FALSE)
  }
  if (!is.null(observed) &&
      (!is.data.frame(observed) || !all(c("datetime", "price") %in% names(observed)) ||
       !inherits(observed$datetime, "POSIXct") || anyNA(observed$datetime) ||
       !is.numeric(observed$price) || any(!is.finite(observed$price)) ||
       is.unsorted(observed$datetime))) {
    stop("observed must have ordered POSIXct datetime and finite numeric price columns",
         call. = FALSE)
  }
  path_data <- lapply(indices, function(i) {
    path <- paths[[i]]
    if (!is.list(path) || !is.numeric(path$times) || !is.numeric(path$jump) ||
        length(path$times) != length(path$jump) || any(!is.finite(path$times)) ||
        any(path$times < 0) || any(path$times[-1L] == 0) || any(!is.finite(path$jump)) ||
        any(cumsum(path$times) >= horizon_seconds)) {
      stop("Invalid saved path at index ", i, call. = FALSE)
    }
    if (i > length(window$rates) ||
        !isTRUE(all.equal(initial_price + sum(path$jump), window$rates[i]))) {
      stop("Saved path does not match its terminal rate at index ", i, call. = FALSE)
    }
    data.frame(datetime = window$end_time + c(0, cumsum(path$times), horizon_seconds),
               price = initial_price + c(0, cumsum(path$jump), sum(path$jump)),
               path = paste("Path", i))
  })
  path_data <- do.call(rbind, path_data)
  threshold <- unname(stats::quantile(window$rates, alpha))
  risk <- data.frame(datetime = window$end_time + horizon_seconds,
                     price = c(threshold, mean(window$rates[window$rates <= threshold])),
                     measure = c("VaR", "ES"))
  p <- ggplot2::ggplot(path_data, ggplot2::aes(x = datetime, y = price, group = path)) +
    ggplot2::geom_step(colour = "grey55") +
    ggplot2::geom_point(data = risk, ggplot2::aes(x = datetime, y = price, colour = measure),
                        inherit.aes = FALSE, size = 2) +
    ggplot2::labs(x = "Time", y = "Price", colour = NULL) +
    ggplot2::theme_bw()
  if (!is.null(observed) && nrow(observed)) {
    p <- p + ggplot2::geom_step(data = observed, ggplot2::aes(x = datetime, y = price),
                               inherit.aes = FALSE, colour = "black")
  }
  p
}
