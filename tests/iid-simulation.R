env <- new.env(parent = globalenv())
source("scripts/modeling/SamplePath.R", local = env)
source("scripts/modeling/Simulation.R", local = env)

arrivals <- c(0.5, 0.8, 1, 1.3, 1.5, 2, 3, 4, 0.9, 1.8, 2.4, 1.1)
for (distribution in c("bootstrap", "exp", "gamma", "CTS")) {
  capture.output(fit <- env$fit_innovations(arrivals, distribution))
  draws <- env$simulate_innovations(20, arrivals, distribution, fit$par)
  stopifnot(length(draws) == 20L, all(is.finite(draws)), all(draws > 0))
}
stopifnot(identical(env$simulate_innovations(3, 5, "bootstrap", 0), rep(5, 3)),
          inherits(try(env$fit_innovations(c(0, 1), "exp"), silent = TRUE),
                   "try-error"))
short_arrivals <- (2:7) / 1000
short_gamma <- env$fit_innovations(short_arrivals, "gamma")
stopifnot(short_gamma$par[2] > 1000, short_gamma$value < -29.7,
          isTRUE(all.equal(short_gamma$value, -sum(dgamma(
            short_arrivals, shape = short_gamma$par[1], rate = short_gamma$par[2], log = TRUE
          )))))
test_returns <- list(positive = c(1, 2), negative = c(-1, -2),
                     positive_proportion = 0.5, negative_proportion = 0.5)
stopifnot(env$fit_jumps(test_returns, "Poisson")$positive_probability == 0.5)
attempts <- 0L
env$optim <- function(...) {
  attempts <<- attempts + 1L
  if (attempts == 1L) stop("first attempt failed")
  list(par = c(1, 1), value = 5, convergence = 0)
}
gamma <- env$fit_innovations(arrivals, "gamma")
stopifnot(attempts == 2L, gamma$value == 5 + length(arrivals) * log(mean(arrivals)),
          inherits(try(env$fit_innovations(arrivals, "unsupported"), silent = TRUE),
                   "try-error"))
attempts <- 0L
env$optim <- function(par, fn, lower, upper, method) {
  attempts <<- attempts + 1L
  if (attempts == 1L) return(list(par = upper, value = 8, convergence = 0L))
  list(par = c(2, 2), value = 5, convergence = 0L)
}
gamma <- env$fit_innovations(arrivals, "gamma")
stopifnot(attempts == 2L, all(gamma$attempts[[1L]]$boundary), !any(gamma$boundary))
env$optim <- function(...) stop("all attempts failed")
stopifnot(inherits(try(env$fit_innovations(arrivals, "gamma"), silent = TRUE),
                   "try-error"))
rm("optim", envir = env)

times_fit <- list(par = 1, value = 0)
jumps_fit <- list(
  positive_jumps = list(parameters = 1),
  negative_jumps = list(parameters = 1),
  positive_probability = 1
)
env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  c(2, 4, rep(7, n - 2))
}
env$simulate_jumps <- function(n_pos, n_neg, distribution, positive_par, negative_par) {
  list(positive_sample = rep(1, n_pos), negative_sample = rep(-1, n_neg))
}
draw <- function(horizon, keep_paths = TRUE) {
  env$simulate_paths_iid(1, horizon, NULL, "Poisson", 1, "exp",
                     time_fit = times_fit, jump_fit = jumps_fit,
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
env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  rep(1, n)
}
stopifnot(length(draw(501)$paths[[1]]$times) == 500L,
          length(draw(502)$paths[[1]]$times) == 501L)
calls <- 0L
env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  calls <<- calls + 1L
  if (calls == 1L) c(rep(1, 499), 2) else rep(3, n)
}
batch_path <- draw(502)$paths[[1]]$times
stopifnot(length(batch_path) == 500L, tail(batch_path, 1) == 2, calls == 2L)
env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  rep(0, n)
}
stopifnot(inherits(try(draw(1), silent = TRUE), "try-error"))
# Durations below the clock's resolution give simultaneous events.
env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  c(1, 1e-300, 1e-17, rep(1, n - 3))
}
simultaneous <- draw(2.5)$paths[[1]]
stopifnot(identical(simultaneous$times, c(1, 1e-300, 1e-17, 1)),
          identical(simultaneous$jump, rep(1, 4)))
calls <- 0L
env$simulate_innovations <- function(n, innovations, distribution, parameters) {
  calls <<- calls + 1L
  if (calls == 1L) rep(1, n) else rep(1e-20, n)
}
stalled <- tryCatch(draw(1000), error = conditionMessage)
stopifnot(grepl("too small to advance the clock", stalled, fixed = TRUE), calls == 2L)

source("scripts/modeling/SamplePath.R", local = env)
env$simulate_jumps <- function(n_pos, n_neg, distribution, positive_par, negative_par) {
  list(positive_sample = rep(1, n_pos), negative_sample = rep(-1, n_neg))
}
set.seed(12)
counts <- env$simulate_paths_iid(
  2000, 1, NULL, "Poisson", 1, "exp", time_fit = times_fit,
  jump_fit = jumps_fit, keep_paths = FALSE
)$terminal_jumps
stopifnot(abs(mean(counts) - 1) < 0.12,
          abs(mean(counts == 0) - exp(-1)) < 0.05)

residual_path <- function(age, horizon) {
  env$simulate_paths_iid(1, horizon, NULL, "Poisson", 100, "bootstrap",
                     jump_fit = jumps_fit, elapsed_since_jump = age)$paths[[1L]]$times
}
stopifnot(identical(residual_path(50, 60), 50),
          identical(residual_path(50, 50), numeric()),
          identical(residual_path(100, 60), 0),
          grepl("bootstrap support", as.character(try(residual_path(101, 60), silent = TRUE))))
for (duration in c(2.4, 0.06)) {
  bootstrap_path <- env$simulate_paths_iid(1, 60, NULL, "Poisson", duration, "bootstrap",
                                       jump_fit = jumps_fit)$paths[[1L]]
  stopifnot(length(bootstrap_path$times) == round(60 / duration) - 1L)
}
stopifnot(identical(env$.hfda_conditional_waits(1, 0.017, 3.4, "bootstrap", 0, scale = 0.005), 0),
          length(env$simulate_garch(60, 1, 0, 0, 1, 1, 2.4, "bootstrap", 0)$durations) == 24L)
second_wait <- sqrt(1 + 0.5 * 3^2 + 0.25 * (1 + 0.5 * 2^2 + 0.25))
conditioned_garch <- env$simulate_garch(1.01 + second_wait, 1, 0.5, 0.25, 2, 1, 1,
                                        "bootstrap", 0, first_wait = 1, elapsed_since_jump = 2)
stopifnot(isTRUE(all.equal(conditioned_garch$durations, c(1, second_wait))))
set.seed(32)
tail_waits <- env$.hfda_conditional_waits(5000, 2, numeric(), "gamma", c(3, 1.5))
expected <- pgamma(3, 3, rate = 1.5, lower.tail = FALSE) /
  pgamma(2, 3, rate = 1.5, lower.tail = FALSE)
stopifnot(abs(mean(tail_waits > 1) - expected) < 0.025)
set.seed(32)
cts_waits <- env$.hfda_conditional_waits(20, 0.5, numeric(), "CTS", c(0.3, 1, 1))
stopifnot(length(cts_waits) == 20L, all(cts_waits > 0))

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
window_env$fit_innovations <- function(interarrivals, distribution) {
  window_env$time_fits <- window_env$time_fits + 1L
  list(par = distribution)
}
window_env$fit_jumps <- function(returns, distribution) {
  window_env$jump_fits <- window_env$jump_fits + 1L
  list(distribution = distribution)
}
window_env$simulate_paths_iid <- function(m, increment, returns, distribution_jumps,
                                      interarrivals, distribution_time, time_fit,
                                      jump_fit, keep_paths, elapsed_since_jump) {
  stopifnot(identical(time_fit$par, distribution_time),
            identical(jump_fit$distribution, distribution_jumps),
            identical(elapsed_since_jump, 20))
  list(terminal_jumps = rep(0, m), jump_fit = jump_fit,
       time_fit = time_fit)
}
set.seed(1)
window <- window_env$.hfda_run_window(
  list(begin = base, end = base + 3600, increment = 600, seed = c(10407L, 1:6)),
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
stopifnot(identical(basename(files1), "2024-07-15_IID_DiscreteStable_10min.rds"))
stopifnot(identical(before, .Random.seed))
files2 <- run(output2, 2)
one <- readRDS(files1[[1]])
two <- readRDS(files2[[1]])
stopifnot(identical(one, two), length(one) == 2L,
          length(one[[1]][[1]]$windows) == 2L)
first <- one[[1]][[1]]$windows[[1]]
stopifnot(first$begin_time == base,
          first$end_time == base + 3600,
          first$observed == tail(data$Pure[data$datetime >= first$end_time &
                                            data$datetime < first$end_time + 600], 1),
          length(first$rates) == 30L,
          identical(first$markov_probs, NULL))
stopifnot(inherits(try(run(output1, 1), silent = TRUE), "try-error"))
stored <- readRDS(run(output3, 1, TRUE)[[1]])
source("scripts/plots/Results.R")
source("scripts/plots/Plots.R")
# Exceptions straight from the saved rates, as a check on read_simulation_results().
exceptions_at <- function(model, alpha) {
  vapply(model$windows, function(window) {
    unname(window$observed <= stats::quantile(window$rates, alpha))
  }, logical(1))
}
stopifnot(is.null(one[[1]][[1]]$numberOfVaR), is.null(one[[1]][[1]]$windows[[1]]$VaR))
origin_path <- list(end_time = base, initial_price = 100, horizon_seconds = 10,
                    rates = 101, paths = list(list(times = 0, jump = 1)))
stopifnot(inherits(plot_sample_paths(origin_path, indices = 1), "ggplot"))
real_results <- read_simulation_results(files1, 0.05)
stopifnot(nrow(real_results) == 4L,
          all(is.na(real_results$time_nll[real_results$dist_time == "bootstrap"])),
          identical(real_results$exception[real_results$dist_time == "bootstrap"],
                    exceptions_at(one[[1]][[1]], 0.05)),
          inherits(plot_sample_paths(stored[[1]][[1]]$windows[[1]]), "ggplot"))
for (i in seq_along(one)) for (j in seq_along(one[[i]])) {
  for (k in seq_along(one[[i]][[j]]$windows)) {
    plain <- one[[i]][[j]]$windows[[k]]
    with_paths <- stored[[i]][[j]]$windows[[k]]
    stopifnot(length(with_paths$paths) == length(plain$rates),
              identical(with_paths$rates, with_paths$initial_price +
                          vapply(with_paths$paths, function(x) sum(x$jump), numeric(1))),
              with_paths$horizon_seconds == 600)
    with_paths[c("paths", "initial_price", "horizon_seconds")] <- NULL
    stopifnot(identical(plain, with_paths))
  }
}
