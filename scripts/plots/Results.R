.result_scalar <- function(x) {
  if (is.null(x)) return(NA_real_)
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
    stop("Result likelihood values must be finite numeric scalars")
  }
  as.numeric(x)
}

.result_models <- function(node) {
  if (!is.list(node) || !length(node)) stop("Invalid or empty model list")
  if (any(c("Data", "dist_time", "dist_jump") %in% names(node))) return(list(node))
  unlist(lapply(node, .result_models), recursive = FALSE)
}

# Each row represents one forecast window and one lower-tail probability.
read_simulation_results <- function(files, probabilities = c(0.01, 0.025, 0.05, 0.1)) {
  if (!is.character(files) || !length(files) || anyNA(files) ||
      any(!nzchar(files)) || any(!file.exists(files))) {
    stop("files must name existing simulation result files")
  }
  if (!is.numeric(probabilities) || !length(probabilities) ||
      any(!is.finite(probabilities)) || any(probabilities <= 0 | probabilities >= 1) ||
      anyDuplicated(probabilities)) {
    stop("probabilities must be unique numbers strictly between 0 and 1")
  }
  rows <- list()
  for (file in files) {
    models <- readRDS(file)
    if (!is.list(models) || !length(models)) stop("Invalid model list in ", file)
    for (model in .result_models(models)) {
      if (!is.list(model) || !is.character(model$dist_time) ||
          length(model$dist_time) != 1L || is.na(model$dist_time) ||
          !is.character(model$dist_jump) || length(model$dist_jump) != 1L ||
          is.na(model$dist_jump) || !is.list(model$Data) || !length(model$Data)) {
        stop("Invalid model result in ", file)
      }
      for (window in model$Data) {
        if (!is.list(window) || !is.numeric(window$rates) || !length(window$rates) ||
            any(!is.finite(window$rates)) || !is.numeric(window$observed) ||
            length(window$observed) != 1L || !is.finite(window$observed) ||
            !inherits(window$beginTime, "POSIXct") || length(window$beginTime) != 1L ||
            is.na(window$beginTime) || !inherits(window$endTime, "POSIXct") ||
            length(window$endTime) != 1L || is.na(window$endTime)) {
          stop("Invalid forecast window in ", file)
        }
        quantiles <- unname(stats::quantile(window$rates, probabilities))
        for (i in seq_along(probabilities)) {
          row <- data.frame(
            file = file, dist_time = model$dist_time, dist_jump = model$dist_jump,
            beginTime = window$beginTime, endTime = window$endTime,
            alpha = probabilities[i], observed = window$observed,
            VaR = quantiles[i],
            ES = mean(window$rates[window$rates <= quantiles[i]]),
            exception = window$observed <= quantiles[i],
            time_nll = if (model$dist_time %in% c("bootstrap", "bootsrap")) {
              NA_real_
            } else .result_scalar(window$time_par$value),
            positive_nll = .result_scalar(window$jump_par$positiveJumps$value),
            negative_nll = .result_scalar(window$jump_par$negativeJumps$value)
          )
          row$time_parameters <- list(window$time_par$par)
          row$positive_parameters <- list(window$jump_par$positiveJumps$parameters)
          row$negative_parameters <- list(window$jump_par$negativeJumps$parameters)
          row$markov_probabilities <- list(window$Markov_probs$prob)
          row$garch <- list(window$garch)
          rows[[length(rows) + 1L]] <- row
        }
      }
    }
  }
  if (!length(rows)) stop("No forecast windows found")
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

# Input files represent repeated runs; group_columns must distinguish horizons.
summarize_exception_variation <- function(results,
                                          group_columns = c("day", "dist_time",
                                                            "dist_jump", "alpha")) {
  required <- c("file", "endTime", "exception", group_columns)
  if (!is.data.frame(results) || !nrow(results) || !is.character(group_columns) ||
      !length(group_columns) || anyNA(group_columns) || anyDuplicated(group_columns) ||
      "file" %in% group_columns ||
      !all(setdiff(required, "day") %in% names(results)) ||
      !inherits(results$endTime, "POSIXct") || anyNA(results$endTime) ||
      !is.logical(results$exception) || anyNA(results$exception)) {
    stop("Provide a nonempty result table and valid grouping columns")
  }
  results$day <- as.Date(results$endTime, tz = "UTC")
  columns <- c("file", group_columns)
  if (anyNA(results[columns]) || anyDuplicated(results[c(columns, "endTime")])) {
    stop("Each file and group must contain unique forecast times and nonmissing labels")
  }
  groups <- unique(results[columns])
  rate_rows <- lapply(seq_len(nrow(groups)), function(i) {
    selected <- rep(TRUE, nrow(results))
    for (column in columns) selected <- selected & results[[column]] == groups[[column]][i]
    cbind(groups[i, , drop = FALSE],
          data.frame(windows = sum(selected), exception_rate = mean(results$exception[selected])))
  })
  rates <- do.call(rbind, rate_rows)
  groups <- unique(rates[group_columns])
  summaries <- lapply(seq_len(nrow(groups)), function(i) {
    selected <- rep(TRUE, nrow(rates))
    for (column in group_columns) selected <- selected & rates[[column]] == groups[[column]][i]
    x <- rates$exception_rate[selected]
    cbind(groups[i, , drop = FALSE],
          data.frame(runs = length(x), mean = mean(x), sd = stats::sd(x)))
  })
  summary <- do.call(rbind, summaries)
  rownames(rates) <- rownames(summary) <- NULL
  list(rates = rates, summary = summary)
}

.count_log_probability <- function(count, probability) {
  if (count == 0) return(0)
  count * log(probability)
}

# group marks independent sequences, so transitions across days can be excluded.
backtest_var <- function(exceptions, alpha, group = rep(1L, length(exceptions))) {
  if (!(is.logical(exceptions) || is.numeric(exceptions)) || !length(exceptions) ||
      anyNA(exceptions) || any(!exceptions %in% c(0, 1))) {
    stop("exceptions must be a nonempty sequence of TRUE/FALSE or 0/1")
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) stop("alpha must be strictly between 0 and 1")
  if (length(group) != length(exceptions) || anyNA(group)) {
    stop("group must contain one nonmissing sequence label per exception")
  }
  x <- as.integer(exceptions)
  n <- length(x)
  failures <- sum(x)
  ll_null <- .count_log_probability(failures, alpha) +
    .count_log_probability(n - failures, 1 - alpha)
  rate <- failures / n
  ll_unrestricted <- .count_log_probability(failures, rate) +
    .count_log_probability(n - failures, 1 - rate)
  lr_uc <- max(0, 2 * (ll_unrestricted - ll_null))
  counts <- matrix(0, 2, 2)
  if (n > 1L) {
    for (i in seq_len(n - 1L)) {
      if (group[i] == group[i + 1L]) {
        counts[x[i] + 1L, x[i + 1L] + 1L] <- counts[x[i] + 1L, x[i + 1L] + 1L] + 1
      }
    }
  }
  transitions <- sum(counts)
  if (transitions) {
    pooled <- sum(counts[, 2L]) / transitions
    conditional <- ifelse(rowSums(counts) > 0, counts[, 2L] / pmax(1, rowSums(counts)), 0)
    ll_independent <- .count_log_probability(sum(counts[, 2L]), pooled) +
      .count_log_probability(sum(counts[, 1L]), 1 - pooled)
    ll_conditional <- sum(vapply(seq_len(2), function(i) {
      .count_log_probability(counts[i, 2L], conditional[i]) +
        .count_log_probability(counts[i, 1L], 1 - conditional[i])
    }, numeric(1)))
    lr_ind <- max(0, 2 * (ll_conditional - ll_independent))
    lr_cc <- lr_uc + lr_ind
  } else {
    lr_ind <- lr_cc <- NA_real_
  }
  data.frame(n = n, exceptions = failures, exception_rate = rate,
             transitions = transitions, lr_uc = lr_uc,
             p_uc = stats::pchisq(lr_uc, 1, lower.tail = FALSE),
             lr_ind = lr_ind, p_ind = stats::pchisq(lr_ind, 1, lower.tail = FALSE),
             lr_cc = lr_cc, p_cc = stats::pchisq(lr_cc, 2, lower.tail = FALSE))
}

test_sign_dependence <- function(returns) {
  if (!is.numeric(returns) || any(!is.finite(returns))) {
    stop("returns must contain finite numeric values")
  }
  signs <- as.integer(returns[returns != 0] > 0)
  if (length(signs) < 2L) stop("At least two nonzero returns are required")
  counts <- table(factor(head(signs, -1), levels = 0:1, labels = c("-1", "1")),
                  factor(tail(signs, -1), levels = 0:1, labels = c("-1", "1")))
  dimnames(counts) <- list(from = c("-1", "1"), to = c("-1", "1"))
  test <- backtest_var(signs, alpha = 0.5)
  list(transition_counts = counts, lr = test$lr_ind, df = 1L, p_value = test$p_ind)
}

summarize_model_parameters <- function(results, kind = c("garch", "markov"),
                                       group_columns = c("dist_time", "dist_jump"),
                                       confidence = 0.95) {
  kind <- match.arg(kind)
  column <- if (kind == "garch") "garch" else "markov_probabilities"
  if (!is.data.frame(results) || !nrow(results) || !is.character(group_columns) ||
      !length(group_columns) || anyNA(group_columns) || anyDuplicated(group_columns) ||
      !all(c("alpha", column, group_columns) %in% names(results)) ||
      !is.list(results[[column]]) || length(unique(results$alpha)) != 1L ||
      anyNA(results[c("alpha", group_columns)]) ||
      !is.numeric(confidence) || length(confidence) != 1L ||
      !is.finite(confidence) || confidence <= 0 || confidence >= 1) {
    stop("Select one probability and provide valid parameter and grouping columns")
  }
  values <- lapply(results[[column]], function(x) {
    if (kind == "garch") {
      if (!is.numeric(x) || length(x) != 3L || any(!is.finite(x))) {
        stop("Each result must contain three finite GARCH coefficients")
      }
      setNames(as.numeric(x), c("omega", "alpha1", "beta1"))
    } else {
      if (!is.matrix(x) || !is.numeric(x) || !identical(dim(x), c(2L, 2L)) ||
          any(!is.finite(x)) || any(x < 0 | x > 1) ||
          any(abs(rowSums(x) - 1) > 1e-8)) {
        stop("Each result must contain a valid 2-by-2 Markov probability matrix")
      }
      if (!is.null(rownames(x)) || !is.null(colnames(x))) {
        if (is.null(rownames(x)) || is.null(colnames(x)) ||
            !setequal(rownames(x), c("-1", "1")) ||
            !setequal(colnames(x), c("-1", "1"))) {
          stop("Named Markov matrices must use -1 and 1 for both dimensions")
        }
        x <- x[c("-1", "1"), c("-1", "1"), drop = FALSE]
      }
      setNames(c(x[1, 1], x[1, 2], x[2, 1], x[2, 2]),
               c("P(-1,-1)", "P(-1,1)", "P(1,-1)", "P(1,1)"))
    }
  })
  groups <- unique(results[group_columns])
  summary <- list()
  for (i in seq_len(nrow(groups))) {
    selected <- rep(TRUE, nrow(results))
    for (column in group_columns) selected <- selected & results[[column]] == groups[[column]][i]
    matrix <- do.call(rbind, values[selected])
    for (j in seq_len(ncol(matrix))) {
      x <- matrix[, j]
      n <- length(x)
      standard_deviation <- stats::sd(x)
      margin <- if (n > 1L) {
        stats::qt((1 + confidence) / 2, df = n - 1L) * standard_deviation / sqrt(n)
      } else NA_real_
      summary[[length(summary) + 1L]] <- cbind(
        groups[i, , drop = FALSE],
        data.frame(parameter = colnames(matrix)[j], n = n, mean = mean(x),
                   sd = standard_deviation, lower = mean(x) - margin,
                   upper = mean(x) + margin)
      )
    }
  }
  output <- do.call(rbind, summary)
  rownames(output) <- NULL
  output
}

adjust_bh <- function(results, p_column = "P-value LR_cc", q = 0.05) {
  if (!is.data.frame(results) || !is.character(p_column) ||
      length(p_column) != 1L || is.na(p_column) || !p_column %in% names(results)) {
    stop("results must contain the selected p-value column")
  }
  p <- results[[p_column]]
  if (!is.numeric(p) || !length(p) || any(!is.finite(p)) || any(p < 0 | p > 1) ||
      !is.numeric(q) || length(q) != 1L || !is.finite(q) || q <= 0 || q >= 1) {
    stop("p-values must be between 0 and 1 and q strictly between 0 and 1")
  }
  results[["BH-adjusted p-value"]] <- stats::p.adjust(p, method = "BH")
  results[["BH reject"]] <- results[["BH-adjusted p-value"]] <= q
  results
}

summarize_bh <- function(results, group_columns = c("FX Pair", "Alpha"),
                         p_column = "P-value LR_cc", q = 0.05) {
  results <- adjust_bh(results, p_column, q)
  if (!is.character(group_columns) || !length(group_columns) ||
      anyNA(group_columns) || anyDuplicated(group_columns) ||
      !all(group_columns %in% names(results)) || anyNA(results[group_columns])) {
    stop("group_columns must name nonmissing grouping columns")
  }
  groups <- unique(results[group_columns])
  summary <- lapply(seq_len(nrow(groups)), function(i) {
    in_group <- rep(TRUE, nrow(results))
    for (column in group_columns) {
      in_group <- in_group & results[[column]] == groups[[column]][i]
    }
    p <- results[[p_column]][in_group]
    adjusted <- results[["BH-adjusted p-value"]][in_group]
    cbind(groups[i, , drop = FALSE],
          data.frame(Number_of_tests = length(p), Raw_rejections = sum(p <= q),
                     BH_rejections = sum(results[["BH reject"]][in_group]),
                     Minimum_raw_p = min(p), Minimum_BH_p = min(adjusted)))
  })
  result <- do.call(rbind, summary)
  rownames(result) <- NULL
  result
}
