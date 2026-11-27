currency <- "USDJPY"
horizons <- c(10, 20, 60)
confidence_level <- 0.95

base_path <- paste0("/PATH/TO/CLOUD_DRIVE/My Drive/", 
                    "Research/DTS/Programming/High Frequency/Codes/Simulation/MarkovParametersForPaper/USDJPY" )

calculate_ci <- function(x, confidence = 0.95) {
  
  x <- x[is.finite(x)]
  n <- length(x)
  
  mean_probability <- mean(x)
  standard_deviation <- sd(x)
  standard_error <- standard_deviation / sqrt(n)
  
  critical_value <- qt(
    1 - (1 - confidence) / 2,
    df = n - 1
  )
  
  margin_error <- critical_value * standard_error
  
  c(
    number_of_probabilities = n,
    mean_probability = mean_probability,
    standard_deviation = standard_deviation,
    lower_ci = mean_probability - margin_error,
    upper_ci = mean_probability + margin_error
  )
}




results <- list()



for (horizon in horizons) {
  
  horizon_path <- file.path(
    base_path,
    paste0(currency, horizon)
  )
  
  files <- sort(list.files(
    path = horizon_path
  ))
  
  # Global vectors for the current horizon
  all_prob_11 <- numeric(0)
  all_prob_22 <- numeric(0)
  
  # Collect probabilities from all 10 days
  for (day in seq_along(files)) {
    
    data_day <- readRDS(paste0(horizon_path, "/", files[day]))
    
    # Collect probabilities from every Data[[i]]
    for (i in seq_along(data_day[[1]][[1]]$Data)) {
      
      probability_matrix <-
        data_day[[1]][[1]]$Data[[i]]$
        Markov_probs$prob
      
      all_prob_11 <- c(
        all_prob_11,
        probability_matrix[1, 1]
      )
      
      all_prob_22 <- c(
        all_prob_22,
        probability_matrix[2, 2]
      )
    }
  }
  
  # These calculations happen only after probabilities from
  # all 10 days and all Data[[i]] have been collected.
  ci_prob_11 <- calculate_ci(
    all_prob_11,
    confidence = confidence_level
  )
  
  ci_prob_22 <- calculate_ci(
    all_prob_22,
    confidence = confidence_level
  )
  
  results[[paste0("horizon_", horizon)]] <- list(
    all_prob_11 = all_prob_11,
    all_prob_22 = all_prob_22,
    ci_prob_11 = ci_prob_11,
    ci_prob_22 = ci_prob_22
  )
}

# ------------------------------------------------------------
# Results
# ------------------------------------------------------------

# Horizon 10
results$horizon_10$ci_prob_11
results$horizon_10$ci_prob_22

# Horizon 20
results$horizon_20$ci_prob_11
results$horizon_20$ci_prob_22

# Horizon 60
results$horizon_60$ci_prob_11
results$horizon_60$ci_prob_22

