library(ggplot2)
library(tidyverse)
library(moments)
library(fGarch)
library(SubTS)
library(rugarch)
library(lubridate)

# ------------------------------------------------------------
# Load data
# ------------------------------------------------------------

setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/Clean_data")

Files <- list.files()
CleanedData <- read_csv(Files[3])

currency <- "EURUSD/"

pathToSavePlots <- paste0(
  "/PATH/TO/CLOUD_DRIVE/",
  "My Drive/Research/DTS/Programming/High Frequency/Plots/",
  "Data_Analysis/GARCH_Comparison/",
  currency
)

monthOfPlot <- "JULY"
yearOfPlot <- "2024"
PlotSpecifics <- paste0(monthOfPlot, "_", yearOfPlot, "_")

dir.create(
  pathToSavePlots,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  paste0(pathToSavePlots, PlotSpecifics, "Fitting"),
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# Create training and test samples
# ------------------------------------------------------------

time_start <- ymd_hms("2024-07-01 03:00:00 GMT")
time_end   <- ymd_hms("2024-07-01 12:00:00 GMT")

train <- CleanedData %>%
  filter(datetime > time_start, datetime < time_end) %>%
  arrange(datetime)

time_start <- ymd_hms("2024-07-01 12:00:00 GMT")
time_end   <- ymd_hms("2024-07-01 12:10:00 GMT")

test <- CleanedData %>%
  filter(datetime > time_start, datetime < time_end) %>%
  arrange(datetime)

# ------------------------------------------------------------
# Create returns and interarrival times
# ------------------------------------------------------------

setwd(
  "/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/Codes_Run_models"
)

source("HighFrequencyFunctions.R")

returns <- Returns_High_Frequency(train)
return_test <- Returns_High_Frequency(test)

arrival_train_raw <- Interarival_High_Frequency(train)$interarivalTimes
arrival_test_raw  <- Interarival_High_Frequency(test)$interarivalTimes

arrivalTimes <- round(
  arrival_train_raw[3:length(arrival_train_raw)],
  digits = 3
)

arrivalTimes_test <- round(
  arrival_test_raw[3:length(arrival_test_raw)],
  digits = 3
)

# Keep finite observations for model fitting
arrivalTimes <- as.numeric(arrivalTimes)
arrivalTimes <- arrivalTimes[is.finite(arrivalTimes)]

arrivalTimes_test <- as.numeric(arrivalTimes_test)
arrivalTimes_test <- arrivalTimes_test[is.finite(arrivalTimes_test)]

# ------------------------------------------------------------
# Compare GARCH specifications using AIC and BIC
# ------------------------------------------------------------

# Use the same mean specification and innovation distribution
# for every model so the variance specifications can be compared.
make_garch_spec <- function(model, order) {
  ugarchspec(
    variance.model = list(
      model = model,
      garchOrder = order
    ),
    mean.model = list(
      armaOrder = c(0, 0),
      include.mean = FALSE
    ),
    distribution.model = "norm"
  )
}

garch_specs <- list(
  "sGARCH(1,1)" =
    make_garch_spec("sGARCH", c(1, 1)),
  
  # Conventional GARCH(p=1, q=2):
  # 1 GARCH lag and 2 ARCH lags.
  "sGARCH conventional (p=1, q=2)" =
    make_garch_spec("sGARCH", c(2, 1)),
  
  # Alternative interpretation:
  # 1 ARCH lag and 2 GARCH lags.
  "sGARCH ARCH(1), GARCH(2)" =
    make_garch_spec("sGARCH", c(1, 2)),
  
  "eGARCH(1,1)" =
    make_garch_spec("eGARCH", c(1, 1)),
  
  "gjrGARCH(1,1)" =
    make_garch_spec("gjrGARCH", c(1, 1))
)

garch_fits <- lapply(
  garch_specs,
  function(spec) {
    ugarchfit(
      spec = spec,
      data = arrivalTimes,
      solver = "hybrid"
    )
  }
)

garch_comparison <- do.call(
  rbind,
  lapply(names(garch_fits), function(model_name) {
    fit <- garch_fits[[model_name]]
    ic <- infocriteria(fit)
    
    data.frame(
      Model = model_name,
      AIC = as.numeric(ic[1]),
      BIC = as.numeric(ic[2]),
      Convergence = convergence(fit)
    )
  })
)

garch_comparison <- garch_comparison[
  order(garch_comparison$BIC),
]

print(garch_comparison)






n <- length(arrivalTimes)

valid_models <- garch_comparison[
  garch_comparison$Convergence == 0,
]

if (nrow(valid_models) < 2) {
  stop("At least two GARCH models must converge for comparison.")
}

# AIC: lower is better
aic_order <- order(valid_models$AIC)
best_aic <- valid_models[aic_order[1], ]
second_aic <- valid_models[aic_order[2], ]

delta_AIC <- (second_aic$AIC - best_aic$AIC) * n

cat(
  "AIC favors", best_aic$Model,
  "over", second_aic$Model,
  "; total delta AIC =", delta_AIC, "\n"
)

# BIC: lower is better
bic_order <- order(valid_models$BIC)
best_bic <- valid_models[bic_order[1], ]
second_bic <- valid_models[bic_order[2], ]

delta_BIC <- (second_bic$BIC - best_bic$BIC) * n

cat(
  "BIC favors", best_bic$Model,
  "over", second_bic$Model,
  "; total delta BIC =", delta_BIC, "\n"
)











# Convergence = 0 indicates successful convergence.
# Compare AIC and BIC only among converged fits.
# Lower AIC/BIC values indicate a better fit after accounting
# for model complexity.

# ------------------------------------------------------------
# Likelihood-ratio test for dependence between jump signs
# ------------------------------------------------------------

# This uses the ordered nonzero returns from the training sample.
# Zero returns are excluded, so consecutive states represent
# consecutive nonzero jumps.
if (!"Return" %in% names(train)) {
  stop("The training data must contain a column named 'Return'.")
}

jump_returns <- train$Return[
  is.finite(train$Return) & train$Return != 0
]

jump_sign <- ifelse(
  jump_returns > 0,
  "plus",
  "minus"
)

if (length(jump_sign) < 2) {
  stop("At least two nonzero training returns are required.")
}

# Rows are the current sign; columns are the next sign.
states <- c("plus", "minus")

transition_counts <- table(
  factor(head(jump_sign, -1), levels = states),
  factor(tail(jump_sign, -1), levels = states)
)

dimnames(transition_counts) <- list(
  from = c("+", "-"),
  to = c("+", "-")
)

n_pp <- as.numeric(transition_counts["+", "+"])
n_pm <- as.numeric(transition_counts["+", "-"])
n_mp <- as.numeric(transition_counts["-", "+"])
n_mm <- as.numeric(transition_counts["-", "-"])

n_transitions <- sum(transition_counts)

# Conditional transition probabilities under the Markov alternative
denom_plus <- n_pp + n_pm
denom_minus <- n_mp + n_mm

p_pp <- if (denom_plus > 0) n_pp / denom_plus else NA_real_
p_pm <- if (denom_plus > 0) n_pm / denom_plus else NA_real_
p_mp <- if (denom_minus > 0) n_mp / denom_minus else NA_real_
p_mm <- if (denom_minus > 0) n_mm / denom_minus else NA_real_

# Marginal sign probabilities under the independence null
p_plus <- (n_pp + n_mp) / n_transitions
p_minus <- 1 - p_plus

# Calculate count * log(probability), defining 0 * log(p) as 0
count_log_prob <- function(count, probability) {
  if (count == 0) {
    return(0)
  }
  
  if (probability == 0) {
    return(-Inf)
  }
  
  count * log(probability)
}

# Log-likelihood under the first-order Markov alternative
A <- count_log_prob(n_pp, p_pp) +
  count_log_prob(n_pm, p_pm) +
  count_log_prob(n_mp, p_mp) +
  count_log_prob(n_mm, p_mm)

# Log-likelihood under the independence null
B <- count_log_prob(n_pp + n_mp, p_plus) +
  count_log_prob(n_pm + n_mm, p_minus)

LR_markov <- max(0, 2 * (A - B))

p_value_markov <- pchisq(
  LR_markov,
  df = 1,
  lower.tail = FALSE
)

markov_test_results <- list(
  transition_counts = transition_counts,
  LR_statistic = LR_markov,
  degrees_of_freedom = 1,
  p_value = p_value_markov
)

print(markov_test_results)
