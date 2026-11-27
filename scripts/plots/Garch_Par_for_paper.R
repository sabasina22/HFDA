currency <- "GBPUSD"
confidence_level <- 0.95

base_path <- paste0(
  "/PATH/TO/CLOUD_DRIVE/",
  "My Drive/Research/DTS/Programming/High Frequency/Codes/Simulation/",
  "GarchMarkov/GBPUSD_July_2024_puremid_markov"
)

model_folders <- c(
  "poissonTweedie10",
  "poissonTweedie20",
  "poissonTweedie60"
)

horizons <- c(10, 20, 60)

# Assumes the GARCH vector is ordered as:
# omega, alpha1, beta1
parameter_names <- c("omega", "alpha1", "beta1")

all_estimates <- data.frame()

for (j in seq_along(model_folders)) {
  
  horizon <- horizons[j]
  horizon_path <- file.path(base_path, model_folders[j])
  
  files <- sort(list.files(
    path = horizon_path,
    full.names = TRUE
  ))
  print(files)
  for (file in files) {
    
    data_day <- readRDS(file)
    data_items <- data_day[[2]][[1]]$Data
    
    for (i in seq_along(data_items)) {
      
      garch_parameters <- data_items[[i]]$garch
      
      if (length(garch_parameters) != 3) {
        warning(
          "Skipping an entry that does not have exactly 3 GARCH parameters: ",
          basename(file),
          ", Data[[", i, "]]"
        )
        next
      }
      
      all_estimates <- rbind(
        all_estimates,
        data.frame(
          horizon = horizon,
          parameter = parameter_names,
          estimate = as.numeric(garch_parameters)
        )
      )
    }
  }
}

# Remove missing or non-finite estimates
all_estimates <- all_estimates[
  is.finite(all_estimates$estimate),
]

# Calculate the mean, standard deviation, and confidence intervals
grouped_estimates <- split(
  all_estimates,
  interaction(
    all_estimates$horizon,
    all_estimates$parameter,
    drop = TRUE
  )
)

summary_results <- do.call(
  rbind,
  lapply(grouped_estimates, function(x) {
    
    n <- nrow(x)
    estimate_mean <- mean(x$estimate)
    standard_deviation <- sd(x$estimate)
    
    if (n > 1) {
      standard_error <- standard_deviation / sqrt(n)
      critical_value <- qt(
        1 - (1 - confidence_level) / 2,
        df = n - 1
      )
      margin_error <- critical_value * standard_error
      
      lower_ci <- estimate_mean - margin_error
      upper_ci <- estimate_mean + margin_error
    } else {
      lower_ci <- NA_real_
      upper_ci <- NA_real_
    }
    
    data.frame(
      horizon = x$horizon[1],
      parameter = x$parameter[1],
      n = n,
      mean = estimate_mean,
      standard_deviation = standard_deviation,
      lower_ci = lower_ci,
      upper_ci = upper_ci
    )
  })
)

summary_results$horizon <- factor(
  summary_results$horizon,
  levels = horizons
)

print(summary_results)

# Plot the mean estimates and confidence intervals
library(ggplot2)

ggplot(
  summary_results,
  aes(x = horizon, y = mean, group = parameter)
) +
  geom_line() +
  geom_point(size = 2) +
  geom_errorbar(
    aes(ymin = lower_ci, ymax = upper_ci),
    width = 0.15
  ) +
  facet_wrap(~ parameter, scales = "free_y") +
  labs(
    x = "Horizon",
    y = "Mean GARCH parameter estimate",
    title = paste(currency, "GARCH(1,1) parameter estimates"),
    subtitle = paste0(
      confidence_level * 100,
      "% t-based confidence intervals"
    )
  ) +
  theme_minimal()

