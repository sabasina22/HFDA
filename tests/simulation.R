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
          garch_actual$S_n == 100, length(garch_actual$res.stand) == length(garch_data),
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

env$simulate_innovations <- function(n, res.stand, distribution, parameters) {
  c(2, 4, rep(7, n - 2))
}
draw_garch <- function(horizon) {
  env$simulate_garch(horizon, 1, 0, 0, 1, 1, 1, "bootstrap", 0)$seq_Sn
}
stopifnot(identical(draw_garch(1), numeric()),
          identical(draw_garch(2), numeric()),
          identical(draw_garch(6), 2),
          identical(draw_garch(8), c(2, 4)))
sigma1 <- sqrt(1 + 0.5 * 2^2 + 0.25)
duration1 <- 2 * sigma1
sigma2 <- sqrt(1 + 0.5 * duration1^2 + 0.25 * sigma1^2)
stopifnot(isTRUE(all.equal(
  env$simulate_garch(20, 1, 0.5, 0.25, 2, 1, 1, "bootstrap", 0)$seq_Sn,
  c(duration1, 4 * sigma2)
)))
env$simulate_innovations <- function(n, res.stand, distribution, parameters) rep(1, n)
stopifnot(length(draw_garch(502)) == 501L)
calls <- 0L
env$simulate_innovations <- function(n, res.stand, distribution, parameters) {
  calls <<- calls + 1L
  if (calls == 1L) c(rep(1, 499), 2) else rep(3, n)
}
batch <- draw_garch(502)
stopifnot(length(batch) == 500L, tail(batch, 1) == 2, calls == 2L)
env$simulate_innovations <- function(n, res.stand, distribution, parameters) rep(0, n)
stopifnot(inherits(try(draw_garch(1), silent = TRUE), "try-error"))

env$simulate_innovations <- function(n, res.stand, distribution, parameters) {
  c(2, 4, rep(7, n - 2))
}
env$simulate_jumps <- function(n_pos, n_neg, distribution, positive_par, negative_par) {
  list(positive_sample = rep(1, n_pos), negative_sample = rep(-1, n_neg))
}
garch <- list(alpha0 = 1, alpha1 = 0, beta1 = 0, S_n = 1,
              sigma_n = 1, res.stand = 1, convergence = 0L, message = NULL)
jumps <- list(positiveJumps = list(parameters = 1),
              negativeJumps = list(parameters = 1), positiveProp = 1)
transitions <- env$calculate_transition_matrix(c(1, -1, 1, -1, 1))
stopifnot(identical(unname(transitions$prob), matrix(c(0, 1, 1, 0), 2)),
          inherits(try(env$calculate_transition_matrix(c(1, 1, -1)),
                       silent = TRUE), "try-error"))
markov <- function(horizon, keep_paths = TRUE) {
  env$samplePath_markov(1, horizon, list(all_returns = -1), "Poisson", 1, "bootstrap",
                        times_par = list(par = 0), jumps_par = jumps,
                        garch = garch, markov_probs = transitions,
                        keep_paths = keep_paths)
}
stopifnot(identical(markov(1)$paths[[1]]$jump, numeric()),
          identical(markov(8)$paths[[1]]$times, c(2, 4)),
          identical(markov(8)$paths[[1]]$jump, c(1, -1)),
          identical(markov(8, FALSE)$terminal_jumps, 0))
negative_first <- env$samplePath_markov(
  1, 8, list(all_returns = 1), "Poisson", 1, "bootstrap",
  times_par = list(par = 0), jumps_par = jumps, garch = garch,
  markov_probs = transitions
)
stopifnot(identical(negative_first$paths[[1]]$jump, c(-1, 1)))

window_env <- new.env(parent = globalenv())
source("scripts/modeling/HighFrequencyFunctions.R", local = window_env)
source("scripts/modeling/Simulation.R", local = window_env)
window_env$calculate_transition_matrix <- env$calculate_transition_matrix
window_env$fit_interarrivals_garch <- function(arrivalTimes) garch
window_env$fit_innovations <- function(arrivalTimes, distribution) {
  observed_arrivals <<- arrivalTimes
  list(par = distribution)
}
window_env$fit_jumps <- function(returns, distribution) list(distribution = distribution)
extract_returns <- window_env$Returns_High_Frequency
window_env$Returns_High_Frequency <- function(df) {
  training <<- df
  extract_returns(df)
}
window_env$samplePath_iid <- function(m, increment, returns, distribution_jumps,
                                      arrivalTimes, distribution_time, times_par,
                                      jumps_par, keep_paths) {
  list(terminal_jumps = rep(0, m), jump_par = jumps_par,
       innovations_fit = times_par)
}
window_env$samplePath_markov <- function(m, increment, returns, distribution_jumps,
                                         arrivalTimes, distribution_time, times_par,
                                         jumps_par, garch, markov_probs, keep_paths) {
  stopifnot(identical(times_par$par, distribution_time),
            identical(jumps_par$distribution, distribution_jumps), !keep_paths)
  list(terminal_jumps = rep(0, m), jump_par = jumps_par,
       innovations_fit = times_par, Markov_probs = markov_probs)
}
base <- as.POSIXct("2024-07-15 11:00:00", tz = "UTC")
date_times <- base + seq(0, 4200, by = 20)
returns <- rep(c(1, -1), length.out = length(date_times))
data <- data.frame(datetime = date_times, timestamp = as.numeric(date_times) * 1000,
                   Return = returns, Pure = seq_along(date_times),
                   BidTick = 1000 + seq_along(date_times),
                   AskTick = 2000 + seq_along(date_times))
set.seed(1)
task <- list(begin = base, end = base + 3600, increment = 600, seed = .Random.seed)
for (model in c("iid", "markov")) for (price in c("Pure", "BidTick", "AskTick")) {
  window <- window_env$.simulation_run_window(task, data, "bootstrap", "Poisson",
                                              3, model, price)[[1]][[1]]
  test <- if (price == "Pure") {
    data[data$datetime >= task$end & data$datetime < task$end + task$increment, ]
  } else {
    data[data$datetime > task$end & data$datetime < task$end + task$increment, ]
  }
  expected_start <- if (price == "Pure") {
    tail(data[[price]][data$datetime < task$end], 1)
  } else test[[price]][1]
  stopifnot(identical(window$rates, rep(as.numeric(expected_start), 3)),
            window$observed == tail(test[[price]], 1),
            min(training$datetime) == task$begin + if (price == "Pure") 0 else 20,
            max(training$datetime) < task$end)
  if (model == "iid") {
    stopifnot(length(observed_arrivals) == nrow(training) - 1L)
  }
  if (model == "markov") {
    stopifnot(identical(window$garch, c(1, 0, 0)),
              all(rowSums(window$Markov_probs$prob) == 1))
  } else stopifnot(is.null(window$Markov_probs))
}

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
run <- function(output, workers, store_paths = FALSE) {
  env$run_simulation(input, output, dates = "2024-07-15", horizons = 10,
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
          length(one[[1]][[1]]$Data) == 2L,
          length(one[[1]][[1]]$Data[[1]]$rates) == 5L,
          length(one[[1]][[1]]$Data[[1]]$garch) == 3L,
          one[[1]][[1]]$Data[[1]]$garch_convergence == 0,
          any(grepl("boundary", observed_warnings)),
          any(grepl("boundary", one[[1]][[1]]$Data[[1]]$warnings)),
          !is.null(one[[1]][[1]]$Data[[1]]$Markov_probs))
stored <- suppressWarnings(readRDS(run(output3, 1, TRUE)[[1]]))
source("scripts/plots/Results.R")
source("scripts/plots/Plots.R")
real_results <- read_simulation_results(file.path(output1, "2024-07-15_BIDTICK_MARKOV_10min.rds"),
                                        0.05)
stopifnot(nrow(real_results) == 2L,
          identical(real_results$exception, as.logical(one[[1]][[1]]$numberOfVaR)),
          identical(real_results$garch[[1]], one[[1]][[1]]$Data[[1]]$garch),
          inherits(plot_sample_paths(stored[[1]][[1]]$Data[[1]]), "ggplot"))
for (k in seq_along(one[[1]][[1]]$Data)) {
  plain <- one[[1]][[1]]$Data[[k]]
  with_paths <- stored[[1]][[1]]$Data[[k]]
  stopifnot(length(with_paths$paths$paths) == length(plain$rates),
            identical(with_paths$rates, with_paths$initial_price +
                        vapply(with_paths$paths$paths, function(x) sum(x$jump), numeric(1))),
            with_paths$horizon_seconds == 600)
  with_paths[c("paths", "initial_price", "horizon_seconds")] <- NULL
  stopifnot(identical(plain, with_paths))
}
