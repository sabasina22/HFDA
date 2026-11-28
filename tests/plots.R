source("scripts/plots/Results.R")
source("scripts/plots/Plots.R")
source("scripts/plots/MarketPlots.R")
source("scripts/plots/ModelDiagnostics.R")

start <- as.POSIXct("2024-07-15 12:00:00", tz = "UTC")
window <- list(
  beginTime = start - 3600, endTime = start, observed = 100,
  rates = c(99, 100, 101, 102),
  time_par = list(par = 1, value = 2),
  jump_par = list(positiveJumps = list(parameters = 3, value = 4),
                  negativeJumps = list(parameters = 5, value = 6)),
  initial_price = 100, horizon_seconds = 600,
  paths = list(paths = list(list(times = c(2, 3), jump = c(1, -2)),
                            list(times = numeric(), jump = numeric())))
)
second <- window
second$endTime <- start + 600
second$observed <- 102
second$time_par <- list(par = 0)
model <- list(Data = list(window, second), dist_time = "exp", dist_jump = "Poisson")
file <- tempfile(fileext = ".rds")
legacy_file <- tempfile(fileext = ".rds")
pdf_file <- tempfile(fileext = ".pdf")
on.exit(unlink(c(file, legacy_file, pdf_file)), add = TRUE)
saveRDS(list(list(model)), file)
results <- read_simulation_results(file, c(0.25, 0.5))
stopifnot(nrow(results) == 4L,
          identical(results$alpha, c(0.25, 0.5, 0.25, 0.5)),
          results$VaR[1] == 99.75, results$ES[1] == 99,
          !results$exception[1], is.na(results$time_nll[3]),
          identical(results$positive_parameters[[1]], 3))
legacy_model <- model
legacy_model$Data[[1]]$observed <- 99
saveRDS(list(list(list(legacy_model))), legacy_file)
variation_data <- read_simulation_results(c(file, legacy_file), 0.25)
variation <- summarize_exception_variation(variation_data)
stopifnot(nrow(variation$rates) == 2, variation$summary$runs == 2,
          variation$summary$mean == 0.25,
          isTRUE(all.equal(variation$summary$sd, stats::sd(c(0, 0.5)))))
stopifnot(inherits(try(summarize_exception_variation(rbind(variation_data, variation_data)),
                       silent = TRUE), "try-error"))
tie <- window
tie$rates <- rep(100, 4)
saveRDS(list(list(list(Data = list(tie), dist_time = "bootstrap",
                       dist_jump = "Poisson"))), file)
stopifnot(read_simulation_results(file, 0.05)$exception)
stopifnot(inherits(try(read_simulation_results(file, c(0.05, 0.05)), silent = TRUE),
                   "try-error"))

x <- c(0, 0, 1, 1, 0)
test <- backtest_var(x, 0.1)
expected_uc <- 2 * (3 * log(0.6) + 2 * log(0.4) -
                       3 * log(0.9) - 2 * log(0.1))
stopifnot(isTRUE(all.equal(test$lr_uc, expected_uc)), test$lr_ind == 0,
          test$transitions == 4, test$lr_cc == test$lr_uc,
          backtest_var(x, 0.1, c(1, 1, 1, 2, 2))$transitions == 3)
for (value in 0:1) {
  result <- backtest_var(rep(value, 10000), 0.05)
  stopifnot(is.finite(result$lr_uc), is.finite(result$lr_ind), result$lr_ind == 0,
            is.finite(result$lr_cc))
}
single <- backtest_var(TRUE, 0.05)
stopifnot(is.na(single$lr_ind), is.na(single$p_cc),
          inherits(try(backtest_var(c(0, NA), 0.05), silent = TRUE), "try-error"))
bh <- adjust_bh(data.frame(p = c(0.01, 0.04, 0.8)), "p")
stopifnot(identical(bh[["BH-adjusted p-value"]], p.adjust(c(0.01, 0.04, 0.8), "BH")),
          identical(bh[["BH reject"]], c(TRUE, FALSE, FALSE)))
bh_data <- data.frame(pair = c("A", "A", "B"), p = c(0.01, 0.04, 0.8))
summary <- summarize_bh(bh_data, "pair", "p")
stopifnot(identical(summary$Number_of_tests, c(2L, 1L)),
          identical(summary$BH_rejections, c(1L, 0L)))

signs <- c(-2, 0, 3, -1, 4)
sign_test <- test_sign_dependence(signs)
stopifnot(sum(sign_test$transition_counts) == 3,
          sign_test$transition_counts["-1", "1"] == 2,
          isTRUE(all.equal(sign_test$lr, backtest_var(c(0, 1, 0, 1), 0.5)$lr_ind)),
          inherits(try(test_sign_dependence(c(0, 1)), silent = TRUE), "try-error"))

parameters <- data.frame(alpha = rep(0.05, 3), dist_time = "exp",
                         dist_jump = "Poisson", horizon = c(10, 10, 20))
parameters$garch <- list(c(1, 0.1, 0.4), c(3, 0.3, 0.6), c(5, 0.5, 0.8))
probability <- matrix(c(0.6, 0.3, 0.4, 0.7), 2, 2,
                      dimnames = list(c("-1", "1"), c("-1", "1")))
parameters$markov_probabilities <- list(probability, probability[2:1, 2:1], probability)
parameter_summary <- summarize_model_parameters(parameters, group_columns = "horizon")
markov_summary <- summarize_model_parameters(parameters, "markov", "horizon")
omega <- parameter_summary[parameter_summary$horizon == 10 &
                             parameter_summary$parameter == "omega", ]
stopifnot(omega$n == 2, omega$mean == 2,
          isTRUE(all.equal(omega$sd, stats::sd(c(1, 3)))),
          isTRUE(all.equal(omega$upper, 2 + stats::qt(0.975, 1))),
          is.na(parameter_summary$lower[parameter_summary$horizon == 20][1]),
          markov_summary$mean[markov_summary$horizon == 10 &
                                markov_summary$parameter == "P(-1,1)"] == 0.4)
bad_parameters <- parameters
bad_parameters$alpha[1] <- 0.1
stopifnot(inherits(try(summarize_model_parameters(bad_parameters), silent = TRUE), "try-error"))

quotes <- data.frame(datetime = start + c(0, 20, 60, 180, 240),
                     BidTick = c(99, 99, 100, 100, 101),
                     AskTick = c(101, 101, 102, 102, 103),
                     Pure = c(99.5, 100.5, 99.5, 100.5, 101.5),
                     Return = c(0, 1, -1, 1, 1))
activity <- summarize_activity(quotes, start, start + 240, 60)
stopifnot(identical(activity$observations, c(2L, 1L, 0L, 1L)),
          identical(activity$changes, c(1L, 1L, 0L, 1L)),
          identical(activity$positive, c(1L, 0L, 0L, 1L)),
          is.na(activity$price_sd[3]),
          inherits(try(summarize_activity(quotes, start, start, 60), silent = TRUE), "try-error"),
          inherits(try(plot_interarrivals(c(1, 1), "distribution"), silent = TRUE), "try-error"))
acf_plot <- plot_acf_series(list(observed = c(-1, 1, -1, 1), simulated = c(1, 1, -1, -1)),
                            lag_max = 2)
stopifnot(nrow(acf_plot$data) == 6L,
          all(acf_plot$data$bound == qnorm(0.975) / 2),
          inherits(try(plot_acf_series(rep(1, 4)), silent = TRUE), "try-error"))
dist_plot <- plot_jump_distribution(c(1, 1, 2, 4),
                                    fitted = list(model = c(0.5, 0.25, 0.15)),
                                    max_jump = 3)
stopifnot(identical(dist_plot$data$probability[1:3], c(0.5, 0.25, 0)),
          inherits(try(plot_jump_distribution(c(1, 2), list(fit = 0.5), 2),
                       silent = TRUE), "try-error"))
fit_density <- data.frame(x = seq(0, 3, length.out = 10),
                          density = dexp(seq(0, 3, length.out = 10)), model = "exponential")
stopifnot(inherits(try(compare_garch(c(0, 1)), silent = TRUE), "try-error"))
if (requireNamespace("rugarch", quietly = TRUE)) {
  set.seed(42)
  comparison <- compare_garch(rexp(1000, rate = 0.25), c("sGARCH(1,1)", "eGARCH(1,1)"))
  converged <- !is.na(comparison$convergence) & comparison$convergence == 0
  stopifnot(nrow(comparison) == 2L, any(converged),
            all(is.finite(comparison$AIC[converged])),
            all(is.finite(comparison$BIC[converged])))
} else {
  message("Skipping optional rugarch comparison test: rugarch is not installed")
}

selected <- results[results$alpha == 0.25, ]
observed <- data.frame(datetime = start + c(0, 300, 599), price = c(100, 101, 100))
legacy <- window
legacy$initial_price <- legacy$horizon_seconds <- NULL
plots <- list(plot_var(selected), plot_likelihood(selected),
              plot_rate_distribution(window),
              plot_sample_paths(window, observed = observed),
              plot_sample_paths(legacy, initial_price = 100, horizon_seconds = 600),
              plot_parameter_summary(parameter_summary, "horizon"), plot_quotes(quotes),
              plot_activity(activity), plot_jumps(quotes),
              plot_interarrivals(c(1, 2, 3)),
              plot_interarrivals(c(1, 2, 3), "distribution"),
              acf_plot, dist_plot, plot_density_fits(c(0.1, 1, 2), fit_density),
              plot_normal_qq(c(-1, 0, 1)))
stopifnot(all(vapply(plots, inherits, logical(1), "ggplot")),
          inherits(try(plot_sample_paths(legacy), silent = TRUE), "try-error"),
          inherits(try(plot_sample_paths(window, indices = 3), silent = TRUE), "try-error"),
          inherits(try(plot_sample_paths(window, initial_price = 101), silent = TRUE),
                   "try-error"))
grDevices::pdf(pdf_file)
for (plot in plots) print(plot)
grDevices::dev.off()
stopifnot(file.info(pdf_file)$size > 0)
