


# Read the combined CSV file
results <- read.csv(
  file.choose(),
  check.names = FALSE,
  stringsAsFactors = FALSE
)


results
# Confirm the expected data
stopifnot(
  nrow(results) == 324,
  "P-value LR_cc" %in% names(results),
  !anyNA(results[["P-value LR_cc"]])
)

# Apply the global Benjamini-Hochberg correction
q <- 0.05

results[["BH-adjusted p-value"]] <- p.adjust(
  results[["P-value LR_cc"]],
  method = "BH"
)

# Determine which conditional-coverage hypotheses are rejected
results[["BH reject"]] <-
  results[["BH-adjusted p-value"]] <= q

# Number of raw and BH-significant tests
sum(results[["P-value LR_cc"]] <= 0.05)
# Expected: 74

sum(results[["BH reject"]])
# Expected: 53

write.csv(
  results,
  "results_final.csv",
  row.names = FALSE
)



library(dplyr)

bh_summary <- results |>
  group_by(`FX Pair`, Alpha) |>
  summarise(
    Number_of_tests = n(),
    Raw_rejections = sum(`P-value LR_cc` <= 0.05),
    BH_rejections = sum(`BH reject`),
    Minimum_raw_p = min(`P-value LR_cc`),
    Minimum_BH_p = min(`BH-adjusted p-value`),
    .groups = "drop"
  )

bh_summary






write.csv(
  results,
  "backtest_results_with_BH.csv",
  row.names = FALSE
)

write.csv(
  bh_summary,
  "BH_summary.csv",
  row.names = FALSE
)








rejected_models <- results |>
  filter(`BH reject`) |>
  arrange(`BH-adjusted p-value`)

rejected_models

write.csv(
  rejected_models,
  "rejected_models.csv",
  row.names = FALSE
)

