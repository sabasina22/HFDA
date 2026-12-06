env <- new.env(parent = globalenv())
source("scripts/modeling/SamplePath.R", local = env)
source("scripts/modeling/Simulation.R", local = env)

set.seed(7)
garch_data <- c(sample(2:8, 700, replace = TRUE), 85, 100)
real_garch_fit <- get("garchFit", envir = env, inherits = TRUE)
seen <- list()
env$garchFit <- function(formula, data, ..., algorithm) {
  seen[[algorithm]] <<- data
  if (algorithm %in% c("nlminb", "lbfgsb")) stop("forced optimizer failure")
  real_garch_fit(formula, data, ..., algorithm = algorithm)
}
garch_actual <- env$fit_interarrivals_garch(garch_data)
stopifnot(identical(seen$nlminb, garch_data),
          identical(seen$lbfgsb, garch_data),
          identical(seen[["nlminb+nm"]], garch_data),
          garch_actual$algorithm == "nlminb+nm", garch_actual$convergence == 0,
          garch_actual$last_duration == 100, length(garch_actual$innovations) == length(garch_data),
          identical(garch_actual$attempts$nlminb, "forced optimizer failure"))
env$garchFit <- function(...) stop("forced GARCH failure")
stopifnot(inherits(try(env$fit_interarrivals_garch(garch_data), silent = TRUE),
                   "try-error"))
nonconverged <- real_garch_fit(~garch(1, 1), garch_data, include.mean = FALSE,
                               trace = FALSE, cond.dist = "QMLE",
                               algorithm = "nlminb+nm")
nonconverged@fit$convergence <- 1L
nonconverged@fit$message <- "forced nonconvergence"
env$garchFit <- function(...) nonconverged
failure <- try(env$fit_interarrivals_garch(garch_data), silent = TRUE)
stopifnot(inherits(failure, "try-error"),
          grepl("forced nonconvergence", as.character(failure)))
rm("garchFit", envir = env)

env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  c(2, 4, rep(7, n - 2))
}
draw_garch <- function(horizon) {
  env$simulate_garch(horizon, 1, 0, 0, 1, 1, 1, "bootstrap", 0)$durations
}
stopifnot(identical(draw_garch(1), numeric()),
          identical(draw_garch(2), numeric()),
          identical(draw_garch(6), 2),
          identical(draw_garch(8), c(2, 4)))
sigma1 <- sqrt(1 + 0.5 * 2^2 + 0.25)
duration1 <- 2 * sigma1
sigma2 <- sqrt(1 + 0.5 * duration1^2 + 0.25 * sigma1^2)
stopifnot(isTRUE(all.equal(
  env$simulate_garch(20, 1, 0.5, 0.25, 2, 1, 1, "bootstrap", 0)$durations,
  c(duration1, 4 * sigma2)
)))
env$simulate_innovations <- function(n, innovations, distribution, parameters) rep(1, n)
stopifnot(length(draw_garch(502)) == 501L)
calls <- 0L
env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  calls <<- calls + 1L
  if (calls == 1L) c(rep(1, 499), 2) else rep(3, n)
}
batch <- draw_garch(502)
stopifnot(length(batch) == 500L, tail(batch, 1) == 2, calls == 2L)
env$simulate_innovations <- function(n, innovations, distribution, parameters) rep(0, n)
stopifnot(inherits(try(draw_garch(1), silent = TRUE), "try-error"))
# Durations below the clock's resolution give simultaneous events.
env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  c(1, 1e-300, 1e-17, rep(1, n - 3))
}
stopifnot(identical(draw_garch(2.5), c(1, 1e-300, 1e-17, 1)))
calls <- 0L
env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  calls <<- calls + 1L
  if (calls == 1L) rep(1, n) else rep(1e-20, n)
}
stalled <- tryCatch(draw_garch(1000), error = conditionMessage)
stopifnot(grepl("too small to advance the clock", stalled, fixed = TRUE), calls == 2L)

env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  c(2, 4, rep(7, n - 2))
}
env$simulate_jumps <- function(n_pos, n_neg, distribution, positive_par, negative_par) {
  list(positive_sample = rep(1, n_pos), negative_sample = rep(-1, n_neg))
}
garch <- list(alpha0 = 1, alpha1 = 0, beta1 = 0, last_duration = 1,
              last_sigma = 1, innovations = 1, convergence = 0L, message = NULL)
jumps <- list(positive_jumps = list(parameters = 1),
              negative_jumps = list(parameters = 1), positive_probability = 1)
transitions <- env$calculate_transition_matrix(c(1, -1, 1, -1, 1))
stopifnot(identical(unname(transitions$prob), matrix(c(0, 1, 1, 0), 2)),
          inherits(try(env$calculate_transition_matrix(c(1, 1, -1)),
                       silent = TRUE), "try-error"))
markov <- function(horizon, keep_paths = TRUE) {
  env$simulate_paths_markov(1, horizon, list(all_returns = -1), "Poisson", 1, "bootstrap",
                        time_fit = list(par = 0), jump_fit = jumps,
                        garch = garch, markov_probs = transitions,
                        keep_paths = keep_paths)
}
stopifnot(identical(markov(1)$paths[[1]]$jump, numeric()),
          identical(markov(8)$paths[[1]]$times, c(2, 4)),
          identical(markov(8)$paths[[1]]$jump, c(1, -1)),
          identical(markov(8, FALSE)$terminal_jumps, 0))
negative_first <- env$simulate_paths_markov(
  1, 8, list(all_returns = 1), "Poisson", 1, "bootstrap",
  time_fit = list(par = 0), jump_fit = jumps, garch = garch,
  markov_probs = transitions
)
stopifnot(identical(negative_first$paths[[1]]$jump, c(-1, 1)))

window_env <- new.env(parent = globalenv())
source("scripts/modeling/HighFrequencyFunctions.R", local = window_env)
source("scripts/modeling/Simulation.R", local = window_env)
window_env$calculate_transition_matrix <- env$calculate_transition_matrix
window_env$fit_interarrivals_garch <- function(interarrivals) garch
window_env$fit_innovations <- function(interarrivals, distribution) {
  observed_arrivals <<- interarrivals
  list(par = distribution)
}
window_env$fit_jumps <- function(returns, distribution) list(distribution = distribution)
real_extract_returns <- window_env$extract_returns
window_env$extract_returns <- function(df) {
  training <<- df
  real_extract_returns(df)
}
window_env$simulate_paths_iid <- function(m, increment, returns, distribution_jumps,
                                      interarrivals, distribution_time, time_fit,
                                      jump_fit, keep_paths, elapsed_since_jump) {
  seen_elapsed <<- elapsed_since_jump
  list(terminal_jumps = rep(0, m), jump_fit = jump_fit,
       time_fit = time_fit)
}
window_env$simulate_paths_markov <- function(m, increment, returns, distribution_jumps,
                                         interarrivals, distribution_time, time_fit,
                                         jump_fit, garch, markov_probs, keep_paths,
                                         elapsed_since_jump) {
  seen_elapsed <<- elapsed_since_jump
  stopifnot(identical(time_fit$par, distribution_time),
            identical(jump_fit$distribution, distribution_jumps), !keep_paths)
  list(terminal_jumps = rep(0, m), jump_fit = jump_fit,
       time_fit = time_fit, markov_probs = markov_probs)
}
base <- as.POSIXct("2024-07-15 11:00:00", tz = "UTC")
date_times <- base + seq(0, 4200, by = 20)
returns <- rep(c(1, -1), length.out = length(date_times))
returns[date_times == base + 3580] <- 0
data <- data.frame(datetime = date_times, timestamp = as.numeric(date_times) * 1000,
                   Return = returns, Pure = seq_along(date_times),
                   BidTick = 1000 + seq_along(date_times),
                   AskTick = 2000 + seq_along(date_times))
set.seed(1)
task <- list(begin = base, end = base + 3600, increment = 600, seed = c(10407L, 1:6))
for (model in c("iid", "markov")) for (price in c("Pure", "BidTick", "AskTick")) {
  for (legacy_windows in c(FALSE, TRUE)) {
    window <- window_env$.hfda_run_window(task, data, "bootstrap", "Poisson",
                                                3, model, price,
                                                legacy_price_windows = legacy_windows)[[1]][[1]]
    legacy <- legacy_windows && price != "Pure"
    test <- if (legacy) {
      data[data$datetime > task$end & data$datetime < task$end + task$increment, ]
    } else {
      data[data$datetime >= task$end & data$datetime < task$end + task$increment, ]
    }
    expected_start <- if (legacy) test[[price]][1L] else
      tail(data[[price]][data$datetime < task$end], 1)
    stopifnot(identical(window$rates, rep(as.numeric(expected_start), 3)),
              window$observed == tail(test[[price]], 1),
              min(training$datetime) == task$begin + if (legacy) 20 else 0,
              max(training$datetime) < task$end, seen_elapsed == 40)
    if (model == "iid") {
      stopifnot(length(observed_arrivals) == sum(training$Return != 0) - 1L,
                is.null(window$markov_probs))
    } else {
      stopifnot(identical(window$garch, c(1, 0, 0)),
                all(rowSums(window$markov_probs$prob) == 1))
    }
  }
}

origin_only <- task
origin_only$increment <- 20
window <- window_env$.hfda_run_window(origin_only, data, "bootstrap", "Poisson",
                                            3, "iid", "BidTick")[[1]][[1]]
stopifnot(window$observed == data$BidTick[data$datetime == task$end])
err <- tryCatch(window_env$.hfda_run_window(origin_only, data, "bootstrap", "Poisson",
                                                   3, "iid", "BidTick",
                                                   legacy_price_windows = TRUE),
                error = identity)
stopifnot(inherits(err, "error"),
          grepl("Training and test windows must both contain observations",
                conditionMessage(err), fixed = TRUE))

check_invalid_input <- function(input_data, pattern) {
  input <- tempfile(fileext = ".csv")
  on.exit(unlink(input), add = TRUE)
  utils::write.csv(input_data, input, row.names = FALSE)
  err <- tryCatch(env$run_simulation(input, tempfile(), dates = "2024-07-15",
                                    price_column = "BidTick"),
                  error = identity)
  stopifnot(inherits(err, "error"), grepl(pattern, conditionMessage(err), fixed = TRUE))
}
check_invalid_input(transform(data, BidTick = 1000),
                    "Return does not match the tick changes in BidTick")
check_invalid_input(transform(data, Return = replace(Return, 1L, 0.5)),
                    "Return must contain whole-tick values")

atomic_dir <- tempfile()
dir.create(atomic_dir)
on.exit(unlink(atomic_dir, recursive = TRUE), add = TRUE)
atomic_output <- file.path(atomic_dir, "result.rds")
env$.hfda_save_rds("first", atomic_output, FALSE)
err <- tryCatch(env$.hfda_save_rds("second", atomic_output, FALSE), error = identity)
stopifnot(inherits(err, "error"), grepl("Output already exists", conditionMessage(err), fixed = TRUE),
          identical(readRDS(atomic_output), "first"))
env$.hfda_save_rds("second", atomic_output, TRUE)
stopifnot(identical(readRDS(atomic_output), "second"))
env$saveRDS <- function(object, file) {
  writeLines("partial", file)
  stop("forced serialization failure")
}
err <- tryCatch(env$.hfda_save_rds("third", atomic_output, TRUE), error = identity)
rm("saveRDS", envir = env)
stopifnot(inherits(err, "error"), identical(conditionMessage(err), "forced serialization failure"),
          identical(readRDS(atomic_output), "second"),
          identical(list.files(atomic_dir, all.files = TRUE, no.. = TRUE), basename(atomic_output)))

# Real Markov/GARCH runs use a fresh worker cluster and must be reproducible.
set.seed(7)
offsets <- cumsum(sample(2:8, 1200, replace = TRUE))
offsets <- offsets[offsets < 4800]
date_times <- base + offsets
returns <- rep(c(1, -1), length.out = length(offsets))
data <- data.frame(datetime = date_times, timestamp = as.numeric(date_times) * 1000,
                   Return = returns, BidTick = 1000 + cumsum(returns))
input <- tempfile(fileext = ".csv")
output1 <- tempfile()
output2 <- tempfile()
output3 <- tempfile()
utils::write.csv(data, input, row.names = FALSE)
on.exit(unlink(c(input, output1, output2, output3), recursive = TRUE), add = TRUE)
run <- function(output, workers, store_paths = FALSE, dates = "2024-07-15") {
  env$run_simulation(input, output, dates = dates, horizons = 10,
                     simulations = 5, time_distributions = "bootstrap",
                     jump_distributions = "Poisson", seed = 42, workers = workers,
                     training_hours = 1, first_forecast = "12:00:00",
                     last_forecast = "12:10:00", model = "markov",
                     price_column = "BidTick", store_paths = store_paths)
}
set.seed(99)
before <- .Random.seed
observed_warnings <- character()
capture_run <- function(output, workers) {
  withCallingHandlers(run(output, workers), warning = function(w) {
    observed_warnings <<- c(observed_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
}
one <- readRDS(capture_run(output1, 1)[[1]])
two <- readRDS(capture_run(output2, 2)[[1]])
stopifnot(identical(before, .Random.seed), identical(one, two),
          length(one[[1]][[1]]$windows) == 2L,
          length(one[[1]][[1]]$windows[[1]]$rates) == 5L,
          length(one[[1]][[1]]$windows[[1]]$garch) == 3L,
          one[[1]][[1]]$windows[[1]]$garch_convergence == 0,
          any(grepl("boundary", observed_warnings)),
          any(grepl("boundary", one[[1]][[1]]$windows[[1]]$warnings)),
          !is.null(one[[1]][[1]]$windows[[1]]$markov_probs))
stored <- suppressWarnings(readRDS(run(output3, 1, TRUE)[[1]]))

# Each jump model is saved to its own file, named after it.
split_output <- tempfile()
on.exit(unlink(split_output, recursive = TRUE), add = TRUE)
split_files <- suppressWarnings(env$run_simulation(
  input, split_output, dates = "2024-07-15", horizons = 10, simulations = 5,
  time_distributions = "bootstrap", jump_distributions = c("Poisson", "NegativeBinomial"),
  seed = 42, workers = 1, training_hours = 1, first_forecast = "12:00:00",
  last_forecast = "12:10:00", model = "markov", price_column = "BidTick"))
split_poisson <- readRDS(split_files[1])
split_negative <- readRDS(split_files[2])
stopifnot(identical(basename(split_files),
                    c("2024-07-15_BIDTICK_MARKOV_Poisson_10min.rds",
                      "2024-07-15_BIDTICK_MARKOV_NegativeBinomial_10min.rds")),
          length(split_poisson) == 1L, length(split_poisson[[1]]) == 1L,
          split_poisson[[1]][[1]]$dist_jump == "Poisson",
          split_negative[[1]][[1]]$dist_jump == "NegativeBinomial",
          length(split_negative[[1]][[1]]$windows) == 2L,
          # Each model pair has its own random stream, so it matches a Poisson-only run.
          identical(split_poisson[[1]][[1]]$windows[[1]]$rates, one[[1]][[1]]$windows[[1]]$rates))

# A model pair draws the same numbers whatever other models run with it.
pair_run <- function(output, times, jumps) {
  suppressWarnings(env$run_simulation(
    input, output, dates = "2024-07-15", horizons = 10, simulations = 5,
    time_distributions = times, jump_distributions = jumps, seed = 42, workers = 1,
    training_hours = 1, first_forecast = "12:00:00", last_forecast = "12:10:00",
    model = "markov", price_column = "BidTick"))
}
joint_dir <- tempfile()
alone_dir <- tempfile()
on.exit(unlink(c(joint_dir, alone_dir), recursive = TRUE), add = TRUE)
joint <- readRDS(pair_run(joint_dir, c("bootstrap", "exp"), c("Poisson", "NegativeBinomial"))[2])
alone <- readRDS(pair_run(alone_dir, "exp", "NegativeBinomial"))
rates <- function(model) lapply(model$windows, `[[`, "rates")
stopifnot(joint[[2]][[1]]$dist_time == "exp",
          joint[[2]][[1]]$dist_jump == "NegativeBinomial",
          identical(rates(joint[[2]][[1]]), rates(alone[[1]][[1]])),
          !identical(rates(joint[[1]][[1]]), rates(joint[[2]][[1]])),
          setequal(names(env$.hfda_jump_streams), env$.hfda_simulated_jumps),
          setequal(names(env$.hfda_time_streams), env$.hfda_arrival_models),
          !anyDuplicated(env$.hfda_jump_streams), !anyDuplicated(env$.hfda_time_streams),
          max(env$.hfda_time_streams) < 16L)

# Workers must run the scripts they source, not copies sent from the caller.
isolated_output <- tempfile()
on.exit(unlink(isolated_output, recursive = TRUE), add = TRUE)
env$.hfda_run_window <- function(...) stop("caller copy used")
isolated <- suppressWarnings(readRDS(run(isolated_output, 2)[[1]]))
rm(".hfda_run_window", envir = env)
stopifnot(identical(isolated, one))

# An existing later output stops the run before any earlier output is written.
planned_output <- tempfile()
dir.create(planned_output)
on.exit(unlink(planned_output, recursive = TRUE), add = TRUE)
later_output <- file.path(planned_output, "2024-07-16_BIDTICK_MARKOV_Poisson_10min.rds")
saveRDS("existing", later_output)
err <- tryCatch(run(planned_output, 1, dates = c("2024-07-15", "2024-07-16")),
                error = identity)
stopifnot(inherits(err, "error"),
          grepl("Output already exists", conditionMessage(err), fixed = TRUE),
          identical(list.files(planned_output), basename(later_output)),
          identical(readRDS(later_output), "existing"))

# Model names are checked against the shared lists before any data is read.
check_models <- function(times, jumps, pattern) {
  err <- tryCatch(env$run_simulation(input, tempfile(), dates = "2024-07-15",
                                     time_distributions = times,
                                     jump_distributions = jumps),
                  error = identity)
  stopifnot(inherits(err, "error"), grepl(pattern, conditionMessage(err), fixed = TRUE))
}
check_models(c("bootstrap", "bootstrap"), "Poisson", "time_distributions must be distinct")
check_models("bootsrap", "Poisson", "time_distributions must be distinct")
check_models("weibull", "Poisson", "time_distributions must be distinct")
check_models("exp", "BetaPrime", "jump_distributions must be distinct")
check_models("exp", c("Poisson", "Poisson"), "jump_distributions must be distinct")

source("scripts/plots/Results.R")
source("scripts/plots/Plots.R")
# Exceptions straight from the saved rates, as a check on read_simulation_results().
exceptions_at <- function(model, alpha) {
  vapply(model$windows, function(window) {
    unname(window$observed <= stats::quantile(window$rates, alpha))
  }, logical(1))
}
stopifnot(is.null(one[[1]][[1]]$numberOfVaR), is.null(one[[1]][[1]]$windows[[1]]$VaR))
real_results <- read_simulation_results(file.path(output1, "2024-07-15_BIDTICK_MARKOV_Poisson_10min.rds"),
                                        0.05)
stopifnot(nrow(real_results) == 2L,
          identical(real_results$exception, exceptions_at(one[[1]][[1]], 0.05)),
          identical(real_results$garch[[1]], one[[1]][[1]]$windows[[1]]$garch),
          inherits(plot_sample_paths(stored[[1]][[1]]$windows[[1]]), "ggplot"))
garch_summary <- summarize_model_parameters(real_results, "garch")
markov_summary <- summarize_model_parameters(real_results, "markov")
stopifnot(nrow(garch_summary) == 3L, all(garch_summary$n == 2L),
          nrow(markov_summary) == 4L, all(markov_summary$n == 2L))
for (k in seq_along(one[[1]][[1]]$windows)) {
  plain <- one[[1]][[1]]$windows[[k]]
  with_paths <- stored[[1]][[1]]$windows[[k]]
  stopifnot(length(with_paths$paths) == length(plain$rates),
            identical(with_paths$rates, with_paths$initial_price +
                        vapply(with_paths$paths, function(x) sum(x$jump), numeric(1))),
            with_paths$horizon_seconds == 600)
  with_paths[c("paths", "initial_price", "horizon_seconds")] <- NULL
  stopifnot(identical(plain, with_paths))
}
