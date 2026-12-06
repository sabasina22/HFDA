# Fixed random-stream numbers of the simulated models. Each window simulates every
# time-model/jump-model pair from its own substream of the window's L'Ecuyer stream,
# so a pair's draws do not depend on which other models are in the run. Give new
# models new numbers and never renumber, or earlier results cannot be reproduced.
# Time-model numbers must stay below 16.
.hfda_time_streams <- c(bootstrap = 1L, CTS = 2L, exp = 3L, gamma = 4L)
.hfda_jump_streams <- c(DiscreteStable = 1L, DiscreteTruncatedStable = 2L, pRDTS = 3L,
                        PoissonTweedie = 4L, Exponential = 5L, Pareto = 6L,
                        Poisson = 7L, NegativeBinomial = 8L)

.hfda_model_seed <- function(seed, time_model, jump_model) {
  steps <- .hfda_jump_streams[[jump_model]] * 16L + .hfda_time_streams[[time_model]]
  for (step in seq_len(steps)) seed <- parallel::nextRNGSubStream(seed)
  seed
}

.hfda_run_window <- function(task, data, time_distributions, jump_distributions,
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
      stop("Training and test windows must both contain observations", call. = FALSE)
    }

    returns <- extract_returns(train)
    if (!length(returns$positive) || !length(returns$negative)) {
      stop("Training window must contain both positive and negative returns", call. = FALSE)
    }
    interarrivals <- extract_interarrivals(train)$interarrivals
    if (length(interarrivals) < 2L) {
      stop("Training window must contain at least two price changes", call. = FALSE)
    }
    arrival_times <- round(interarrivals[-1L], digits = 3)
    if (!length(arrival_times) || any(!is.finite(arrival_times)) ||
        any(arrival_times <= 0)) {
      stop("Training interarrival times must be positive after rounding", call. = FALSE)
    }
    last_jump <- tail(train$timestamp[train$Return != 0], 1L)
    # The CSV validator allows up to one millisecond of datetime rounding.
    elapsed_since_jump <- max(0, (as.numeric(task$end) * 1000 - last_jump) / 1000)

    garch <- if (model == "markov") fit_interarrivals_garch(arrival_times) else NULL
    innovations <- if (model == "markov") garch$innovations else arrival_times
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
        assign(".Random.seed",
               .hfda_model_seed(task$seed, time_distributions[i], jump_distributions[j]),
               envir = .GlobalEnv)
        if (model == "markov") {
          simulated <- simulate_paths_markov(
            simulations, task$increment, returns, jump_distributions[j],
            arrival_times, time_distributions[i], time_fit = time_fits[[i]],
            jump_fit = jump_fits[[j]], garch = garch,
            markov_probs = markov_probs, keep_paths = store_paths,
            elapsed_since_jump = elapsed_since_jump
          )
        } else {
          simulated <- simulate_paths_iid(
            simulations, task$increment, returns, jump_distributions[j],
            arrival_times, time_distributions[i],
            time_fit = time_fits[[i]], jump_fit = jump_fits[[j]],
            keep_paths = store_paths, elapsed_since_jump = elapsed_since_jump
          )
        }
        terminal_jumps <- if (store_paths) {
          vapply(simulated$paths, function(path) sum(path$jump), numeric(1))
        } else simulated$terminal_jumps
        # VaR and exceptions are computed from rates by read_simulation_results().
        result <- list("jump_fit" = simulated$jump_fit,
                       "time_fit" = simulated$time_fit,
                       "markov_probs" = if (model == "markov") simulated$markov_probs else NULL,
                       "rates" = initial_price + terminal_jumps,
                       "observed" = observed,
                       "begin_time" = task$begin,
                       "end_time" = task$end)
        if (store_paths) {
          result$paths <- simulated$paths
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
.hfda_simulation_worker <- function(task, times, jumps, n, model, price_column, store_paths,
                                    legacy_price_windows) {
  warnings <- character()
  value <- withCallingHandlers(
    .hfda_run_window(task, hfda_data, times, jumps, n, model, price_column,
                     store_paths, legacy_price_windows),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = unique(warnings))
}

.hfda_save_rds <- function(object, destination, overwrite) {
  temporary <- tempfile(pattern = ".simulation-", tmpdir = dirname(destination))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(object, temporary)
  if (overwrite) {
    published <- file.rename(temporary, destination)
  } else {
    published <- suppressWarnings(file.link(temporary, destination))
    if (!published && file.exists(destination)) {
      stop("Output already exists: ", destination, call. = FALSE)
    }
  }
  if (!published) stop("Could not publish simulation output to ", destination, call. = FALSE)
}

run_simulation <- function(data_file, output_dir, dates,
                           horizons = c(10, 20, 60), simulations = 5000,
                           time_distributions = c("bootstrap", "CTS", "exp", "gamma"),
                           jump_distributions = c("PoissonTweedie", "Pareto",
                                                  "DiscreteStable", "Poisson",
                                                  "NegativeBinomial"),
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
    stop("Invalid simulations, workers, seed, horizons, or training_hours", call. = FALSE)
  }
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("overwrite must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(store_paths) || length(store_paths) != 1L || is.na(store_paths)) {
    stop("store_paths must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(legacy_price_windows) || length(legacy_price_windows) != 1L ||
      is.na(legacy_price_windows)) {
    stop("legacy_price_windows must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.character(model) || length(model) != 1L || is.na(model) ||
      !model %in% c("iid", "markov")) {
    stop("model must be 'iid' or 'markov'", call. = FALSE)
  }
  if (!is.character(price_column) || length(price_column) != 1L ||
      is.na(price_column) || !price_column %in% c("Pure", "BidTick", "AskTick")) {
    stop("price_column must be 'Pure', 'BidTick', or 'AskTick'", call. = FALSE)
  }
  dates <- as.character(dates)
  parsed_dates <- as.Date(dates, format = "%Y-%m-%d")
  if (!length(dates) || anyNA(parsed_dates) ||
      any(format(parsed_dates, "%Y-%m-%d") != dates) || anyDuplicated(dates)) {
    stop("dates must contain unique dates in YYYY-MM-DD format", call. = FALSE)
  }
  if (!file.exists(data_file)) stop("Data file not found: ", data_file, call. = FALSE)
  scripts_dir <- normalizePath(scripts_dir, mustWork = TRUE)
  for (file in c("HighFrequencyFunctions.R", "LikelihoodFunctions.R",
                 "SamplePath.R", "Simulation.R")) {
    if (!file.exists(file.path(scripts_dir, file))) {
      stop("Required script not found: ", file.path(scripts_dir, file), call. = FALSE)
    }
  }
  # Model names come from the lists the fitting and sampling code dispatch on.
  models <- new.env(parent = globalenv())
  source(file.path(scripts_dir, "LikelihoodFunctions.R"), local = models)
  if (!is.character(time_distributions) || !length(time_distributions) ||
      any(!time_distributions %in% models$.hfda_arrival_models) ||
      anyDuplicated(time_distributions)) {
    stop("time_distributions must be distinct values from: ",
         paste(models$.hfda_arrival_models, collapse = ", "), call. = FALSE)
  }
  if (!is.character(jump_distributions) || !length(jump_distributions) ||
      any(!jump_distributions %in% models$.hfda_simulated_jumps) ||
      anyDuplicated(jump_distributions)) {
    stop("jump_distributions must be distinct values from: ",
         paste(models$.hfda_simulated_jumps, collapse = ", "), call. = FALSE)
  }
  unnumbered <- c(setdiff(time_distributions, names(.hfda_time_streams)),
                  setdiff(jump_distributions, names(.hfda_jump_streams)))
  if (length(unnumbered)) {
    stop("No random-stream number for: ", paste(unnumbered, collapse = ", "),
         "; add one in Simulation.R", call. = FALSE)
  }

  data <- readr::read_csv(data_file, show_col_types = FALSE)
  required <- c("datetime", "timestamp", "Return", price_column)
  if (!all(required %in% names(data))) {
    stop("Input data must contain: ", paste(required, collapse = ", "), call. = FALSE)
  }
  if (!inherits(data$datetime, "POSIXct") || anyNA(data$datetime) ||
      !is.numeric(data$timestamp) || !is.numeric(data$Return) ||
      !is.numeric(data[[price_column]]) ||
      any(!is.finite(data$timestamp)) || any(!is.finite(data$Return)) ||
      any(!is.finite(data[[price_column]])) || is.unsorted(data$datetime) ||
      is.unsorted(data$timestamp)) {
    stop("Input must have ordered, finite datetime, timestamp, Return, and ",
         price_column, " columns", call. = FALSE)
  }
  if (any(abs(as.numeric(data$datetime) - data$timestamp / 1000) > 0.001)) {
    stop("timestamp must represent datetime in Unix milliseconds", call. = FALSE)
  }
  if (any(data$Return != round(data$Return))) {
    stop("Return must contain whole-tick values", call. = FALSE)
  }
  if (any(data$Return[-1L] != round(diff(data[[price_column]])))) {
    stop("Return does not match the tick changes in ", price_column,
         ". Clean quotes using the selected price.", call. = FALSE)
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
        stop("Invalid forecast times for ", day, call. = FALSE)
      }
      # One file per jump model, holding every time model simulated with it.
      files <- file.path(output_dir, sprintf("%s_%s_%s_%smin.rds", day, label,
                                             jump_distributions, horizon))
      existing <- files[file.exists(files)]
      if (length(existing) && !overwrite) {
        stop("Output already exists: ", existing[1], call. = FALSE)
      }
      plan[[length(plan) + 1L]] <- list(
        horizon = horizon, files = files,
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
    stop("Could not create output directory: ", output_dir, call. = FALSE)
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
  worker <- .hfda_simulation_worker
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
    all_models <- lapply(seq_along(time_distributions), function(i) {
      lapply(seq_along(jump_distributions), function(j) {
        model_windows <- lapply(windows, function(window) window[[i]][[j]])
        list("windows" = model_windows, "dist_time" = time_distributions[i],
             "dist_jump" = jump_distributions[j])
      })
    })
    # Each file keeps the nested time-model/jump-model layout with one jump model.
    for (j in seq_along(jump_distributions)) {
      .hfda_save_rds(lapply(all_models, function(time_models) time_models[j]),
                     item$files[j], overwrite)
    }
    output_files <- c(output_files, item$files)
  }
  invisible(output_files)
}

run_iid_simulation <- function(...) run_simulation(..., model = "iid")
