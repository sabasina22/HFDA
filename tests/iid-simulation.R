env <- new.env(parent = globalenv())
source("scripts/modeling/SamplePath.R", local = env)
source("scripts/modeling/Simulation.R", local = env)

arrivals <- c(0.5, 0.8, 1, 1.3, 1.5, 2, 3, 4, 0.9, 1.8, 2.4, 1.1)
for (distribution in c("bootsrap", "bootstrap", "exp", "gamma", "CTS")) {
  capture.output(fit <- env$fit_innovations(arrivals, distribution))
  draws <- env$simulate_innovations(20, arrivals, distribution, fit$par)
  stopifnot(length(draws) == 20L, all(is.finite(draws)), all(draws > 0))
}
stopifnot(identical(env$simulate_innovations(3, 5, "bootstrap", 0), rep(5, 3)),
          inherits(try(env$fit_innovations(c(0, 1), "exp"), silent = TRUE),
                   "try-error"))
attempts <- 0L
env$optim <- function(...) {
  attempts <<- attempts + 1L
  if (attempts == 1L) stop("first attempt failed")
  list(par = c(1, 1), value = 5, convergence = 0)
}
gamma <- env$fit_innovations(arrivals, "gamma")
stopifnot(attempts == 2L, gamma$value == 5,
          inherits(try(env$fit_innovations(arrivals, "unsupported"), silent = TRUE),
                   "try-error"))
env$optim <- function(...) stop("all attempts failed")
stopifnot(inherits(try(env$fit_innovations(arrivals, "gamma"), silent = TRUE),
                   "try-error"))
rm("optim", envir = env)

times_fit <- list(par = 1, value = 0)
jumps_fit <- list(
  positiveJumps = list(parameters = 1),
  negativeJumps = list(parameters = 1),
  positiveProp = 1
)
env$simulate_innovations <- function(n, res.stand, distribution, parameters) {
  c(2, 4, rep(7, n - 2))
}
env$simulate_jumps <- function(n_pos, n_neg, distribution, positive_par, negative_par) {
  list(positive_sample = rep(1, n_pos), negative_sample = rep(-1, n_neg))
}
draw <- function(horizon, keep_paths = TRUE) {
  env$samplePath_iid(1, horizon, NULL, "Poisson", 1, "exp",
                     times_par = times_fit, jumps_par = jumps_fit,
                     keep_paths = keep_paths)
}
stopifnot(
  identical(draw(1)$paths[[1]]$times, numeric()),
  identical(draw(1)$paths[[1]]$jump, numeric()),
  identical(draw(2)$paths[[1]]$times, numeric()),
  identical(draw(6)$paths[[1]]$times, 2),
  identical(draw(8)$paths[[1]]$times, c(2, 4)),
  identical(draw(8, FALSE)$terminal_jumps, 2)
)
env$simulate_innovations <- function(n, res.stand, distribution, parameters) {
  rep(1, n)
}
stopifnot(length(draw(501)$paths[[1]]$times) == 500L,
          length(draw(502)$paths[[1]]$times) == 501L)
calls <- 0L
env$simulate_innovations <- function(n, res.stand, distribution, parameters) {
  calls <<- calls + 1L
  if (calls == 1L) c(rep(1, 499), 2) else rep(3, n)
}
batch_path <- draw(502)$paths[[1]]$times
stopifnot(length(batch_path) == 500L, tail(batch_path, 1) == 2, calls == 2L)
env$simulate_innovations <- function(n, res.stand, distribution, parameters) {
  rep(0, n)
}
stopifnot(inherits(try(draw(1), silent = TRUE), "try-error"))

source("scripts/modeling/SamplePath.R", local = env)
env$simulate_jumps <- function(n_pos, n_neg, distribution, positive_par, negative_par) {
  list(positive_sample = rep(1, n_pos), negative_sample = rep(-1, n_neg))
}
set.seed(12)
counts <- env$samplePath_iid(
  2000, 1, NULL, "Poisson", 1, "exp", times_par = times_fit,
  jumps_par = jumps_fit, keep_paths = FALSE
)$terminal_jumps
stopifnot(abs(mean(counts) - 1) < 0.12,
          abs(mean(counts == 0) - exp(-1)) < 0.05)

base <- as.POSIXct("2024-07-15 11:00:00", tz = "UTC")
date_times <- base + seq(0, 80 * 60, by = 20)
returns <- rep(c(0, 1, -1, 2, -2, 1, -1, 0), length.out = length(date_times))
data <- data.frame(datetime = date_times, timestamp = as.numeric(date_times) * 1000,
                   Return = returns, Pure = 100 + cumsum(returns))

window_env <- new.env(parent = globalenv())
source("scripts/modeling/HighFrequencyFunctions.R", local = window_env)
source("scripts/modeling/Simulation.R", local = window_env)
window_env$time_fits <- 0L
window_env$jump_fits <- 0L
window_env$fit_innovations <- function(arrivalTimes, distribution) {
  window_env$time_fits <- window_env$time_fits + 1L
  list(par = distribution)
}
window_env$fit_jumps <- function(returns, distribution) {
  window_env$jump_fits <- window_env$jump_fits + 1L
  list(distribution = distribution)
}
window_env$samplePath_iid <- function(m, increment, returns, distribution_jumps,
                                      arrivalTimes, distribution_time, times_par,
                                      jumps_par, keep_paths) {
  stopifnot(identical(times_par$par, distribution_time),
            identical(jumps_par$distribution, distribution_jumps))
  list(terminal_jumps = rep(0, m), jump_par = jumps_par,
       innovations_fit = times_par)
}
set.seed(1)
window <- window_env$.simulation_run_window(
  list(begin = base, end = base + 3600, increment = 600, seed = .Random.seed),
  data, c("bootstrap", "exp"), c("DiscreteStable", "Pareto"), 3, "iid", "Pure"
)
stopifnot(window_env$time_fits == 2L, window_env$jump_fits == 2L,
          identical(window[[1]][[1]]$rates,
                    rep(tail(data$Pure[data$datetime < base + 3600], 1), 3)),
          window[[1]][[1]]$observed ==
            tail(data$Pure[data$datetime >= base + 3600 &
                             data$datetime < base + 4200], 1))

input <- tempfile(fileext = ".csv")
output1 <- tempfile()
output2 <- tempfile()
output3 <- tempfile()
utils::write.csv(data, input, row.names = FALSE)
on.exit(unlink(c(input, output1, output2, output3), recursive = TRUE), add = TRUE)

run <- function(output, workers, store_paths = FALSE) {
  env$run_iid_simulation(
    input, output, dates = "2024-07-15", horizons = 10,
    simulations = 30, time_distributions = c("bootstrap", "exp"),
    jump_distributions = "DiscreteStable", seed = 42, workers = workers,
    training_hours = 1, first_forecast = "12:00:00",
    last_forecast = "12:10:00", store_paths = store_paths
  )
}
set.seed(99)
before <- .Random.seed
files1 <- run(output1, 1)
stopifnot(identical(before, .Random.seed))
files2 <- run(output2, 2)
one <- readRDS(files1[[1]])
two <- readRDS(files2[[1]])
stopifnot(identical(one, two), length(one) == 2L,
          length(one[[1]][[1]]$Data) == 2L)
first <- one[[1]][[1]]$Data[[1]]
stopifnot(first$beginTime == base,
          first$endTime == base + 3600,
          first$observed == tail(data$Pure[data$datetime >= first$endTime &
                                            data$datetime < first$endTime + 600], 1),
          length(first$rates) == 30L,
          identical(first$Markov_probs, NULL))
stopifnot(inherits(try(run(output1, 1), silent = TRUE), "try-error"))
stored <- readRDS(run(output3, 1, TRUE)[[1]])
source("scripts/plots/Results.R")
source("scripts/plots/Plots.R")
real_results <- read_simulation_results(files1, 0.05)
stopifnot(nrow(real_results) == 4L,
          all(is.na(real_results$time_nll[real_results$dist_time == "bootstrap"])),
          identical(real_results$exception[real_results$dist_time == "bootstrap"],
                    as.logical(one[[1]][[1]]$numberOfVaR)),
          inherits(plot_sample_paths(stored[[1]][[1]]$Data[[1]]), "ggplot"))
for (i in seq_along(one)) for (j in seq_along(one[[i]])) {
  for (k in seq_along(one[[i]][[j]]$Data)) {
    plain <- one[[i]][[j]]$Data[[k]]
    with_paths <- stored[[i]][[j]]$Data[[k]]
    stopifnot(length(with_paths$paths$paths) == length(plain$rates),
              identical(with_paths$rates, with_paths$initial_price +
                          vapply(with_paths$paths$paths, function(x) sum(x$jump), numeric(1))),
              with_paths$horizon_seconds == 600)
    with_paths[c("paths", "initial_price", "horizon_seconds")] <- NULL
    stopifnot(identical(plain, with_paths))
  }
}
