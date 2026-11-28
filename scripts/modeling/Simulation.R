.simulation_run_window <- function(task, data, time_distributions, jump_distributions,
                                   simulations, model, price_column, store_paths = FALSE,
                                   legacy_price_windows = FALSE) {
  assign(".Random.seed", task$seed, envir = .GlobalEnv)
  tryCatch({
    legacy <- legacy_price_windows && price_column %in% c("BidTick", "AskTick")
    if (legacy) {
      train <- data[data$datetime > task$begin & data$datetime < task$end, ]
      test <- data[data$datetime > task$end & data$datetime < task$end + task$increment, ]
    } else {
      train <- data[data$datetime >= task$begin & data$datetime < task$end, ]
      test <- data[data$datetime >= task$end & data$datetime < task$end + task$increment, ]
    }
    if (!nrow(train) || !nrow(test)) {
      stop("Training and test windows must both contain observations")
    }

    returns <- Returns_High_Frequency(train)
    if (!length(returns$positive) || !length(returns$negative)) {
      stop("Training window must contain both positive and negative returns")
    }
    interarrivals <- Interarival_High_Frequency(train)$interarivalTimes
    if (length(interarrivals) < 2L) {
      stop("Training window must contain at least two price changes")
    }
    arrival_times <- round(interarrivals[-1L], digits = 3)
    if (!length(arrival_times) || any(!is.finite(arrival_times)) ||
        any(arrival_times <= 0)) {
      stop("Training interarrival times must be positive after rounding")
    }
    last_jump <- tail(train$timestamp[train$Return != 0], 1L)
    # The CSV validator allows up to one millisecond of datetime rounding.
    elapsed_since_jump <- max(0, (as.numeric(task$end) * 1000 - last_jump) / 1000)

    garch <- if (model == "markov") fit_interarrivals_garch(arrival_times) else NULL
    innovations <- if (model == "markov") garch$res.stand else arrival_times
    time_fits <- lapply(time_distributions, function(distribution) {
      fit_innovations(innovations, distribution)
    })
    jump_fits <- lapply(jump_distributions, function(distribution) {
      fit_jumps(returns, distribution)
    })
    markov_probs <- if (model == "markov") {
      calculate_transition_matrix(sign(returns$all_returns))
    } else NULL
    initial_price <- if (legacy) test[[price_column]][1L] else tail(train[[price_column]], 1)
    observed <- tail(test[[price_column]], 1)

    lapply(seq_along(time_distributions), function(i) {
      lapply(seq_along(jump_distributions), function(j) {
        if (model == "markov") {
          paths <- samplePath_markov(
            simulations, task$increment, returns, jump_distributions[j],
            arrival_times, time_distributions[i], times_par = time_fits[[i]],
            jumps_par = jump_fits[[j]], garch = garch,
            markov_probs = markov_probs, keep_paths = store_paths,
            elapsed_since_jump = elapsed_since_jump
          )
        } else {
          paths <- samplePath_iid(
            simulations, task$increment, returns, jump_distributions[j],
            arrival_times, time_distributions[i],
            times_par = time_fits[[i]], jumps_par = jump_fits[[j]],
            keep_paths = store_paths, elapsed_since_jump = elapsed_since_jump
          )
        }
        terminal_jumps <- if (store_paths) {
          vapply(paths$paths, function(path) sum(path$jump), numeric(1))
        } else paths$terminal_jumps
        rates <- initial_price + terminal_jumps
        VaR <- unname(stats::quantile(rates, 0.05))
        result <- list("jump_par" = paths$jump_par,
                       "time_par" = paths$innovations_fit,
                       "Markov_probs" = if (model == "markov") paths$Markov_probs else NULL,
                       "rates" = rates,
                       "VaR" = VaR,
                       "observed" = observed,
                       "beginTime" = task$begin,
                       "endTime" = task$end)
        if (store_paths) {
          result$paths <- list(paths = paths$paths)
          result$initial_price <- initial_price
          result$horizon_seconds <- task$increment
        }
        if (model == "markov") {
          result$garch <- c(garch$alpha0, garch$alpha1, garch$beta1)
          result$garch_convergence <- garch$convergence
          result["garch_message"] <- list(garch$message)
          result$garch_algorithm <- garch$algorithm
          result$garch_attempts <- garch$attempts
        }
        result
      })
    })
  }, error = function(e) {
    stop(toupper(model), " window ", format(task$begin, tz = "UTC"), " to ",
         format(task$end, tz = "UTC"), ": ", conditionMessage(e),
         call. = FALSE)
  })
}

# Runs on a worker, where the sourced scripts and the exported hfda_data live.
.simulation_worker <- function(task, times, jumps, n, model, price_column, store_paths,
                               legacy_price_windows) {
  warnings <- character()
  value <- withCallingHandlers(
    .simulation_run_window(task, hfda_data, times, jumps, n, model, price_column,
                           store_paths, legacy_price_windows),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = unique(warnings))
}

.simulation_save_rds <- function(object, destination, overwrite) {
  temporary <- tempfile(pattern = ".simulation-", tmpdir = dirname(destination))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (overwrite) {
    published <- file.rename(temporary, destination)
  } else {
    published <- suppressWarnings(file.link(temporary, destination))
    if (!published && file.exists(destination)) {
      stop("Output already exists: ", destination)
    }
  }
  if (!published) stop("Could not publish simulation output to ", destination)
}

run_simulation <- function(data_file, output_dir, dates,
                               horizons = c(10, 20, 60), simulations = 5000,
                               time_distributions = c("bootsrap", "CTS", "exp", "gamma"),
                               jump_distributions = "PoissonTweedie",
                               seed = 1L, workers = 1L, training_hours = 9,
                               first_forecast = "12:00:00",
                               last_forecast = "20:50:00",
                               scripts_dir = file.path("scripts", "modeling"),
                               overwrite = FALSE, model = "iid",
                               price_column = "Pure", store_paths = FALSE,
                               legacy_price_windows = FALSE) {
  positive_integer <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x > 0 && x == floor(x) && x <= .Machine$integer.max
  }
  if (!positive_integer(simulations) || !positive_integer(workers) ||
      !positive_integer(seed) || !length(horizons) ||
      any(!vapply(horizons, positive_integer, logical(1))) ||
      anyDuplicated(horizons) ||
      length(training_hours) != 1L || !is.finite(training_hours) ||
      training_hours <= 0) {
    stop("Invalid simulations, workers, seed, horizons, or training_hours")
  }
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("overwrite must be TRUE or FALSE")
  }
  if (!is.logical(store_paths) || length(store_paths) != 1L || is.na(store_paths)) {
    stop("store_paths must be TRUE or FALSE")
  }
  if (!is.logical(legacy_price_windows) || length(legacy_price_windows) != 1L ||
      is.na(legacy_price_windows)) {
    stop("legacy_price_windows must be TRUE or FALSE")
  }
  if (!is.character(model) || length(model) != 1L || is.na(model) ||
      !model %in% c("iid", "markov")) {
    stop("model must be 'iid' or 'markov'")
  }
  if (!is.character(price_column) || length(price_column) != 1L ||
      is.na(price_column) || !price_column %in% c("Pure", "BidTick", "AskTick")) {
    stop("price_column must be 'Pure', 'BidTick', or 'AskTick'")
  }
  dates <- as.character(dates)
  parsed_dates <- as.Date(dates, format = "%Y-%m-%d")
  if (!length(dates) || anyNA(parsed_dates) ||
      any(format(parsed_dates, "%Y-%m-%d") != dates) || anyDuplicated(dates)) {
    stop("dates must contain unique dates in YYYY-MM-DD format")
  }
  if (!file.exists(data_file)) stop("Data file not found: ", data_file)
  scripts_dir <- normalizePath(scripts_dir, mustWork = TRUE)
  for (file in c("HighFrequencyFunctions.R", "LikelihoodFunctions.R",
                 "SamplePath.R", "Simulation.R")) {
    if (!file.exists(file.path(scripts_dir, file))) {
      stop("Required script not found: ", file.path(scripts_dir, file))
    }
  }
  # Model names come from the lists the fitting and sampling code dispatch on.
  models <- new.env(parent = globalenv())
  source(file.path(scripts_dir, "LikelihoodFunctions.R"), local = models)
  canonical_times <- replace(time_distributions,
                             models$.hfda_is_bootstrap(time_distributions), "bootstrap")
  if (!is.character(time_distributions) || !length(time_distributions) ||
      any(!time_distributions %in% models$.hfda_arrival_models) ||
      anyDuplicated(canonical_times)) {
    stop("time_distributions must be distinct values from: ",
         paste(models$.hfda_arrival_models, collapse = ", "),
         " ('bootsrap' and 'bootstrap' are the same model)")
  }
  if (!is.character(jump_distributions) || !length(jump_distributions) ||
      any(!jump_distributions %in% models$.hfda_simulated_jumps) ||
      anyDuplicated(jump_distributions)) {
    stop("jump_distributions must be distinct values from: ",
         paste(models$.hfda_simulated_jumps, collapse = ", "))
  }

  data <- readr::read_csv(data_file, show_col_types = FALSE)
  required <- c("datetime", "timestamp", "Return", price_column)
  if (!all(required %in% names(data))) {
    stop("Input data must contain: ", paste(required, collapse = ", "))
  }
  if (!inherits(data$datetime, "POSIXct") || anyNA(data$datetime) ||
      !is.numeric(data$timestamp) || !is.numeric(data$Return) ||
      !is.numeric(data[[price_column]]) ||
      any(!is.finite(data$timestamp)) || any(!is.finite(data$Return)) ||
      any(!is.finite(data[[price_column]])) || is.unsorted(data$datetime) ||
      is.unsorted(data$timestamp)) {
    stop("Input must have ordered, finite datetime, timestamp, Return, and ",
         price_column, " columns")
  }
  if (any(abs(as.numeric(data$datetime) - data$timestamp / 1000) > 0.001)) {
    stop("timestamp must represent datetime in Unix milliseconds")
  }
  if (any(data$Return != round(data$Return))) {
    stop("Return must contain whole-tick values")
  }
  if (any(data$Return[-1L] != round(diff(data[[price_column]])))) {
    stop("Return does not match the tick changes in ", price_column,
         ". Clean quotes using the selected price.")
  }

  # Check every forecast time and output path before any simulation starts.
  label <- if (price_column == "Pure" && model == "iid") {
    "IID"
  } else {
    paste(toupper(price_column), toupper(model), sep = "_")
  }
  plan <- list()
  for (horizon in horizons) {
    for (day in dates) {
      first <- as.POSIXct(paste(day, first_forecast), tz = "UTC")
      last <- as.POSIXct(paste(day, last_forecast), tz = "UTC")
      if (is.na(first) || is.na(last) || first > last) {
        stop("Invalid forecast times for ", day)
      }
      output_file <- file.path(output_dir, sprintf("%s_%s_%smin.rds", day, label, horizon))
      if (file.exists(output_file) && !overwrite) {
        stop("Output already exists: ", output_file)
      }
      plan[[length(plan) + 1L]] <- list(
        horizon = horizon, output_file = output_file,
        forecast_times = seq(first, last, by = horizon * 60)
      )
    }
  }

  # Workers only need rows that fall inside some training or test window.
  window_start <- min(do.call(c, lapply(plan, function(item) {
    item$forecast_times - training_hours * 3600
  })))
  window_end <- max(do.call(c, lapply(plan, function(item) {
    item$forecast_times + item$horizon * 60
  })))
  hfda_data <- data[data$datetime >= window_start & data$datetime < window_end, ]
  rm(data)

  if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE)) {
    stop("Could not create output directory: ", output_dir)
  }

  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  next_seed <- get(".Random.seed", envir = .GlobalEnv)

  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(path) {
    for (file in c("HighFrequencyFunctions.R", "LikelihoodFunctions.R",
                   "SamplePath.R", "Simulation.R")) {
      source(file.path(path, file), local = .GlobalEnv)
    }
    NULL
  }, scripts_dir)
  parallel::clusterExport(cl, "hfda_data", envir = environment())
  # A function sent to workers carries its environment with it. Detach the
  # worker so the caller's data and function copies are never serialized.
  worker <- .simulation_worker
  environment(worker) <- globalenv()

  output_files <- character()
  for (item in plan) {
    tasks <- lapply(item$forecast_times, function(end) {
      task <- list(begin = end - training_hours * 3600, end = end,
                   increment = item$horizon * 60, seed = next_seed)
      next_seed <<- parallel::nextRNGStream(next_seed)
      task
    })
    window_results <- parallel::parLapply(
      cl, tasks, worker, times = time_distributions, jumps = jump_distributions,
      n = simulations, model = model, price_column = price_column,
      store_paths = store_paths, legacy_price_windows = legacy_price_windows
    )
    windows <- lapply(seq_along(window_results), function(index) {
      result <- window_results[[index]]
      if (length(result$warnings)) {
        warning("Window ", format(tasks[[index]]$begin, tz = "UTC"), " to ",
                format(tasks[[index]]$end, tz = "UTC"), ": ",
                paste(result$warnings, collapse = "; "), call. = FALSE)
      }
      lapply(result$value, function(time_models) {
        lapply(time_models, function(jump_model) {
          jump_model$warnings <- result$warnings
          jump_model
        })
      })
    })
    allModels <- lapply(seq_along(time_distributions), function(i) {
      lapply(seq_along(jump_distributions), function(j) {
        allData <- lapply(windows, function(window) window[[i]][[j]])
        list("Data" = allData, "dist_time" = time_distributions[i],
             "dist_jump" = jump_distributions[j],
             "numberOfVaR" = vapply(allData, function(x) {
               as.numeric(x$VaR >= x$observed)
             }, numeric(1)))
      })
    })
    .simulation_save_rds(allModels, item$output_file, overwrite)
    output_files <- c(output_files, item$output_file)
  }
  invisible(output_files)
}

run_iid_simulation <- function(...) run_simulation(..., model = "iid")
