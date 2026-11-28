.hfda_quote_ticks <- function(df, tik, round_ticks = FALSE) {
  data <- as.data.frame(df)
  if (!all(c("Ask", "Bid") %in% names(data)) ||
      !is.numeric(data$Ask) || !is.numeric(data$Bid) ||
      any(!is.finite(data$Ask)) || any(!is.finite(data$Bid))) {
    stop("Ask and Bid must be finite numeric columns", call. = FALSE)
  }
  if (!is.numeric(tik) || length(tik) != 1L || !is.finite(tik) || tik <= 0) {
    stop("tik must be a positive finite number", call. = FALSE)
  }
  ask <- data$Ask * tik
  bid <- data$Bid * tik
  if (any(!is.finite(ask)) || any(!is.finite(bid))) {
    stop("Scaled Ask and Bid values must be finite", call. = FALSE)
  }
  data$AskTick <- if (round_ticks) round(ask) else ask
  data$BidTick <- if (round_ticks) round(bid) else bid
  data
}

.hfda_returns <- function(df, allow_empty = FALSE) {
  data <- as.data.frame(df)
  if (!"Return" %in% names(data) || !is.numeric(data$Return) ||
      any(!is.finite(data$Return)) || any(data$Return != round(data$Return))) {
    stop("Return must contain finite whole-tick values", call. = FALSE)
  }
  if (!allow_empty && !nrow(data)) {
    stop("Return data must not be empty", call. = FALSE)
  }
  data
}

.hfda_midpoint <- function(ask, bid) {
  midpoint <- (ask + bid) / 2
  overflow <- !is.finite(midpoint)
  midpoint[overflow] <- ask[overflow] / 2 + bid[overflow] / 2
  midpoint
}

.hfda_pure_quote_ticks <- function(df, tik) {
  data <- .hfda_quote_ticks(df, tik)
  for (column in c("AskTick", "BidTick")) {
    ticks <- data[[column]]
    tolerance <- pmin(1e-6, 1e-8 + 8 * .Machine$double.eps * abs(ticks))
    if (any(abs(ticks) > 2^51 - 1) ||
        any(abs(ticks - round(ticks)) > tolerance)) {
      stop("Pure-price quotes must lie on the whole-tick grid", call. = FALSE)
    }
    data[[column]] <- round(ticks)
  }
  if (any(data$AskTick <= data$BidTick)) {
    stop("Pure-price quotes must have Ask strictly above Bid", call. = FALSE)
  }
  data
}

.hfda_half_tick_midpoint <- function(ask, bid) {
  midpoint <- .hfda_midpoint(ask, bid)
  ifelse(midpoint == floor(midpoint), midpoint - 0.5, midpoint)
}

.hfda_tick_returns <- function(prices) {
  returns <- if (length(prices)) round(c(0, diff(prices))) else numeric()
  if (any(!is.finite(returns))) {
    stop("Price changes must be finite", call. = FALSE)
  }
  returns
}

Cleaning_High_Frequency <- function(df, tik) {
  data <- .hfda_pure_quote_ticks(df, tik)
  # Plain vectors keep data-frame column access out of the per-row loop.
  ask <- data$AskTick
  bid <- data$BidTick
  n <- nrow(data)
  pure <- numeric(n)
  if (n) {
    pure[1] <- .hfda_half_tick_midpoint(ask[1], bid[1])
    if (n > 1L) {
      for (i in 2:n) {
        previous <- pure[i - 1L]
        pure[i] <- if (previous < bid[i]) {
          bid[i] + 0.5
        } else if (previous > ask[i]) {
          ask[i] - 0.5
        } else {
          previous
        }
      }
    }
  }
  data$Pure <- pure
  data$Return <- .hfda_tick_returns(pure)
  data
}

Cleaning_High_Frequency_bid <- function(df, tik) {
  data <- .hfda_quote_ticks(df, tik, round_ticks = TRUE)
  data$Return <- .hfda_tick_returns(data$BidTick)
  data
}

Cleaning_High_Frequency_ask <- function(df, tik) {
  data <- .hfda_quote_ticks(df, tik, round_ticks = TRUE)
  data$Return <- .hfda_tick_returns(data$AskTick)
  data
}

Cleaning_High_Frequency_mid <- function(df, tik) {
  data <- .hfda_pure_quote_ticks(df, tik)
  pure <- .hfda_half_tick_midpoint(data$AskTick, data$BidTick)
  data$Pure <- pure
  data$Return <- .hfda_tick_returns(pure)
  data
}

Returns_High_Frequency <- function(df) {
  data <- .hfda_returns(df)
  returns <- data$Return
  n <- length(returns)
  list(
    "all_returns" = round(returns[returns != 0]),
    "positive" = round(returns[returns > 0]),
    "positive_proportion" = sum(returns > 0) / n,
    "negative" = round(returns[returns < 0]),
    "negative_proportion" = sum(returns < 0) / n,
    "zero_proportion" = sum(returns == 0) / n
  )
}

Interarival_High_Frequency <- function(df) {
  data <- .hfda_returns(df, allow_empty = TRUE)
  if (!"timestamp" %in% names(data) || !is.numeric(data$timestamp) ||
      any(!is.finite(data$timestamp)) || is.unsorted(data$timestamp)) {
    stop("timestamp must contain ordered finite Unix milliseconds", call. = FALSE)
  }
  n <- nrow(data)
  time_differences <- diff(data$timestamp)
  if (any(!is.finite(time_differences))) {
    stop("Timestamp differences must be finite", call. = FALSE)
  }
  data$timediff <- if (n) c(NA_real_, time_differences) else numeric()
  data$jumps <- ifelse(data$Return == 0, 0, 1)
  jump_times <- data$timestamp[data$Return != 0]
  jump_differences <- diff(jump_times)
  if (any(!is.finite(jump_differences))) {
    stop("Interarrival times must be finite", call. = FALSE)
  }
  interarrival <- if (length(jump_times)) {
    c(NA_real_, jump_differences / 1000)
  } else numeric()
  list("interarivalTimes" = interarrival, "df" = data)
}
