source("scripts/plots/Results.R")
source("scripts/plots/Plots.R")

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

selected <- results[results$alpha == 0.25, ]
observed <- data.frame(datetime = start + c(0, 300, 599), price = c(100, 101, 100))
legacy <- window
legacy$initial_price <- legacy$horizon_seconds <- NULL
plots <- list(plot_var(selected), plot_likelihood(selected),
              plot_rate_distribution(window),
              plot_sample_paths(window, observed = observed),
              plot_sample_paths(legacy, initial_price = 100, horizon_seconds = 600))
stopifnot(all(vapply(plots, inherits, logical(1), "ggplot")),
          inherits(try(plot_sample_paths(legacy), silent = TRUE), "try-error"),
          inherits(try(plot_sample_paths(window, indices = 3), silent = TRUE), "try-error"),
          inherits(try(plot_sample_paths(window, initial_price = 101), silent = TRUE),
                   "try-error"))
grDevices::pdf(pdf_file)
for (plot in plots) print(plot)
grDevices::dev.off()
stopifnot(file.info(pdf_file)$size > 0)
