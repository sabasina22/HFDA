# HFDA

Research scripts for high-frequency data cleaning, model fitting, simulation,
and plotting. This project is separate from the DTS R package.

- `scripts/modeling/`: data preparation, model fitting, and simulation
- `scripts/plots/`: reusable result analysis and visualizations
- `scripts/plots/research/`: distinct one-off research analyses

These are research scripts, not a ready-to-run R package. Paths beginning with
`/PATH/TO/` are placeholders and must be configured before running. The
original data and generated results are not included. Some scripts also source
local helpers and require additional R packages; review them before execution.

Local working folders are ignored by Git:

- `data/raw/`: raw data
- `data/clean/`: cleaned data
- `simulations/`: simulation output
- `results/`: analysis results, including plots in `results/plots/`

Git does not retain empty ignored folders. After cloning, create them with
`mkdir -p data/raw data/clean simulations results/plots`.

## Cleaning raw quotes

From the repository root, source the unified cleaner and choose one instrument
folder at a time:

```r
source("scripts/modeling/Cleaning.R")
clean_high_frequency("data/raw/FX/EURUSD_July_2024", tick_multiplier = 100000)
clean_high_frequency("data/raw/FX/GBPUSD_July_2024", tick_multiplier = 100000)
clean_high_frequency("data/raw/FX/USDJPY_July_2024", tick_multiplier = 1000)
```

Each call merges the folder's CSV, TSV, and TXT files in filename order, sorts
quotes chronologically, and writes `data/clean/Clean_<folder>.csv`. It warns
about empty or header-only files, and fails if there are no quote rows. You may
instead pass one file, or a vector of files with an explicit `output_file`.
Different instruments must be cleaned separately. Output is never overwritten
unless `overwrite = TRUE`.

Supported input headers include `timestamp,askPrice,bidPrice` with Unix
milliseconds; `Gmt time,Ask,Bid` with `DD.MM.YYYY HH:MM:SS` UTC timestamps;
and tab-separated `DATE,TIME,BID,ASK` with `YYYY.MM.DD` dates. Fractional
seconds are retained. For other column names, supply a named `columns` list
using `ask`, `bid`, and either `timestamp`, `datetime`, or `date` and `time`.
Specify `delimiter` or `datetime_format` when auto-detection is insufficient.
Timestamps are interpreted as UTC. Unknown formats and malformed values cause
an error rather than being silently omitted.

The tick multiplier must be supplied for each instrument. `price` selects
`"pure"` (default), `"bid"`, `"ask"`, or `"mid"`; the output's `Return`
corresponds to that price selection. Rows with equal timestamps are kept in
stable input order by default; `duplicates = "first"` or `"last"` opts into
removing them. Equal timestamps can cause zero interarrival times in simulation.
Missing quotes are rejected unless `fill_missing = TRUE` is explicitly set for
partial quote updates, in which case values are carried forward after sorting.
The existing pure/mid cleaner rejects off-grid, locked, and crossed quotes.
The cleaner requires `readr`; run its checks with `Rscript tests/cleaning.R`.

## High-frequency helpers

Source `scripts/modeling/HighFrequencyFunctions.R` for quote conversion,
returns, and interarrival times. The cleaning functions require finite numeric
`Ask` and `Bid` columns and a positive finite tick multiplier `tik`. The pure
and mid-price cleaners require quotes on the whole-tick grid and `Ask > Bid`:
off-grid, locked, or crossed quotes are rejected. Tiny floating-point errors
are snapped to the tick grid. Pure prices begin on the half-tick grid so their
changes are whole ticks; this changes results from the earlier initialization.
The bid and ask variants retain their existing rounded-quote behavior.
Single-row and empty quote data are supported.

`Returns_High_Frequency` requires nonempty, finite, whole-tick `Return` values;
fractional returns are rejected rather than rounded into inconsistent sign
categories. `Interarival_High_Frequency` requires whole-tick returns and
ordered finite Unix-millisecond `timestamp` values. It retains an initial `NA`
for the first observed jump and returns the subsequent time differences in
seconds; no jumps produce an empty vector. Equal timestamps are allowed by the
helper, although the simulation runner rejects nonpositive fitted interarrivals.
Run its checks with `Rscript tests/high-frequency-functions.R`.

## DTS dependency

Install the DTS package from GitHub once before running the fitting or simulation
scripts:

```r
install.packages("remotes")  # if needed
remotes::install_github("sabasina22/DTS")
```

Installing from source requires an R-compatible C++ compiler. The scripts use
the installed package through `DTS::`; they do not install packages at runtime.
Sampling and fitting results can differ from the former local DTS implementation.

Run the integration checks from the repository root with
`Rscript tests/dts-integration.R`. They also require the `SubTS` and
`fGarch` R packages.

## Jump distribution fitting

Source `scripts/modeling/LikelihoodFunctions.R` and call
`Par_likelihood(positive_integer_jumps, distribution)`. Observations must be
finite positive integers; fit positive and negative jump magnitudes separately.
It supports the DTS families, zero-truncated Poisson and negative binomial,
empirical proportions, and four modified-Levy distributions. The latter use
formulas from the original modified-Levy research scripts and do not require
external source files. They are fitting models, not IID simulation models.

Parametric fits use three deterministic starting points with fixed parameter
bounds and return the converged fit with the lowest negative log-likelihood.
The DTS bounds follow its likelihood's alpha and tempering constraints.
Positive parameters (or the beta-minus-alpha gap where applicable) are bounded
between 0.0001 and 1000; modified-Levy alpha is bounded between 0.0001 and
0.9999, and negative-binomial probability between 0.0001 and 0.9999.
Warnings indicate estimates near a bound. `value` is the negative
log-likelihood, `convergence` is the optimizer status, `boundary` flags
parameters in the optimizer's coordinates, and `attempts` records each start's
result, failure message, and count of nonfinite objective evaluations. Such
evaluations are penalized during optimization; a penalty-only fit is rejected.
These numerical bounds and multistart optimization can change earlier fits.

`dist` contains probabilities for `1:50` by default, not a renormalized
distribution, so it may sum to less than one. Set `max_jump` to choose another
output range. Empirical `Proportions` instead defaults to the largest observed
jump and keeps its complete empirical vector in `parameters`; it has no
optimizer or likelihood value. Run fitting tests with
`Rscript tests/likelihood-functions.R`.

## Simulation

From the repository root, source the unified runner and supply a cleaned CSV:

```r
source("scripts/modeling/Simulation.R")
run_simulation(
  data_file = "path/to/cleaned.csv",
  output_dir = "results/iid",
  dates = c("2024-07-15"),
  horizons = c(10, 20, 60),  # minutes
  simulations = 5000,
  seed = 42,
  workers = 2,
  model = "iid",
  price_column = "Pure"
)
```

Use `model = "iid"` for independent interarrival times and jump signs, or
`model = "markov"` for GARCH interarrival times and Markov-dependent jump
signs. Set `price_column` to `Pure`, `BidTick`, or `AskTick`; `Return` must
already contain changes corresponding to that selected price. The legacy
`run_iid_simulation(...)` function is also available from the unified file.

The CSV must have ordered `datetime`, `timestamp`, `Return`, and the selected
price column. `datetime` must be a parseable UTC date-time and `timestamp` the
corresponding Unix time in milliseconds. Each training window must include
positive and negative returns and at least two price changes, with positive
interarrival times after rounding to milliseconds. The runner reports invalid
windows rather than silently skipping them. Markov fitting additionally
requires an observed transition from each sign and enough data for a GARCH fit.
GARCH fitting uses the full interarrival series and retries with alternative
optimizers if needed; it stops if none converges to valid parameters. Each
Markov result records the chosen algorithm and prior failed attempts. Worker
warnings are reported to the caller and recorded in each window's `warnings`.
The first simulated Markov sign is conditioned on the last observed sign.
The first measured interarrival is included in arrival-model fitting.

By default, forecasts begin from 12:00 to 20:50 UTC, using the preceding nine
hours of training data. For `Pure`, the training window is
`[begin, forecast_start)` and the test window is
`[forecast_start, forecast_start + horizon)`, with the last training price as
the simulated starting price. For `BidTick` and `AskTick`, the legacy
convention is retained: both window endpoints are excluded and the first test
price is the simulated starting price. In all modes, the last test price is the
observed value and simulated events at or beyond the horizon are excluded.
The Markov/GARCH sampler no longer duplicates the first innovation or forces
an event when none occurs before the horizon. Configure window times,
distributions, and other settings using `run_simulation()`.
Poisson and negative-binomial jumps use zero-truncated inverse-CDF sampling;
this preserves their distributions but changes random draws from the previous
rejection sampler.

The runner writes one `.rds` file per date, horizon, model, and price selection.
Its nested result format is consumed by the plotting helpers below. Existing
output files are not overwritten unless `overwrite = TRUE`. Each window gets a separate
random-number stream, reproducible for a fixed seed and configuration regardless
of worker count. Results differ from the earlier IID simulation because event
times and price boundaries have been corrected.

The runner requires the R packages `readr`, `MASS`, `SubTS`, and `fGarch`,
as well as DTS. Run its checks with `Rscript tests/iid-simulation.R` and
`Rscript tests/simulation.R`.

To retain simulated paths for visualization, set `store_paths = TRUE` in
`run_simulation()`. This is off by default because storing every path can make
result files very large. Stored windows include `paths$paths`, `initial_price`,
and `horizon_seconds`; the default output remains unchanged. Saving paths does
not change the random draws or forecast results.

## Result analysis and plots

The shared helpers work with IID and Markov result files without fixed paths,
numbers of days, or model counts. Plotting requires `ggplot2`.

```r
source("scripts/plots/Results.R")
source("scripts/plots/Plots.R")

files <- list.files("results/iid", pattern = "\\.rds$", full.names = TRUE)
results <- read_simulation_results(files)
# Select a single horizon, time model, jump model, and probability.
series <- subset(results, file == files[1] &
                   dist_time == "bootsrap" & dist_jump == "PoissonTweedie" &
                   alpha == 0.05)
series <- series[order(series$endTime), ]
plot_var(series)
backtest_var(series$exception, alpha = 0.05)

models <- readRDS(files[1])
window <- models[[1]][[1]]$Data[[1]]
plot_rate_distribution(window)
plot_sample_paths(window, indices = 1:2) # requires store_paths = TRUE
```

Each result-table row represents one window and one lower-tail probability.
`VaR` is the empirical quantile and `ES` is the mean of simulated prices at or
below it, including ties; this conditional mean is not a fractional-tail ES
estimate. Exceptions use `observed <= VaR`, matching the simulator. This differs
from the old plots' strict inequality, and ties in discrete prices can make the
exception probability exceed the nominal alpha. The likelihood columns contain
negative log-likelihoods; bootstrap's placeholder value is reported as missing.
Parameter vectors, GARCH coefficients, and Markov probabilities are list
columns. `plot_likelihood()` plots available log-likelihoods after selecting
one probability.

For repeated-run studies, `summarize_exception_variation(results)` returns
per-file exception rates and their means and standard deviations by UTC day,
time model, jump model, and probability. Each file is treated as one run.
Filter to one horizon and price selection first, or add explicit metadata
columns and include them in `group_columns`. Legacy files containing several
days in one file are also supported. Inspect the returned window and run
counts when comparing runs with different coverage.

`backtest_var()` computes unconditional coverage, independence, and conditional
coverage likelihood-ratio tests in log space. Its p-values use asymptotic
chi-square reference distributions; discrete ties and small samples affect
their interpretation. Pass a `group` vector to omit transitions across
independent sequences, such as trading days. If there are no transitions,
the independence and conditional-coverage results are `NA`. The function uses
the input order, so sort each series before testing. Avoid combining different
models or horizons in one test.

`adjust_bh(data, p_column, q)` applies a global Benjamini-Hochberg adjustment;
`summarize_bh()` groups that globally adjusted result. Both return data frames
that can be saved with `write.csv()`. By default they use the old
`P-value LR_cc`, `FX Pair`, and `Alpha` column names, but these can be supplied
explicitly. Neither requires interactive file selection or a fixed row count.

`plot_sample_paths()` accepts an optional observed data frame with `datetime`
(POSIXct) and `price` columns. For older files with saved paths but no metadata,
supply the actual `initial_price` and `horizon_seconds`; paths must match their
saved terminal rates and contain only events before the horizon. The remaining
one-off research scripts in `scripts/plots/research/` retain their original analyses and
still need their paths, dependencies, and research data configured.
Run `Rscript tests/plots.R` for synthetic result, backtest, and rendering checks.
