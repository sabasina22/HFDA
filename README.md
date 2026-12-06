# HFDA

Research scripts for high-frequency data cleaning, model fitting, simulation,
and plotting. This project is separate from the DTS R package.

- `scripts/modeling/`: data preparation, model fitting, and simulation
- `scripts/plots/`: reusable market and simulation analysis and visualizations

These are research scripts, not a ready-to-run R package. The original data and
generated results are not included. Some scripts also source local helpers and
require additional R packages; review them before execution.

Functions, arguments, and result fields use snake_case, and private helpers
start with `.hfda_`. Data columns keep the names used in the cleaned files
(`Ask`, `Bid`, `AskTick`, `BidTick`, `Pure`, `Return`, `datetime`,
`timestamp`), and model labels keep their distribution names, such as
`PoissonTweedie`.

Local working folders are ignored by Git:

- `data/raw/`: raw data, by market, such as `data/raw/FX/EURUSD_July_2024/`
- `data/clean/`: cleaned data in the same market folders, such as
  `data/clean/FX/Clean_EURUSD_July_2024.csv`
- `simulations/`: simulation output
- `results/`: analysis results, including plots in
  `results/plots/<market>/<instrument>/<category>/` (see Saving plots)

Git does not retain empty ignored folders. After cloning, create them with
`mkdir -p data/raw/FX data/clean/FX simulations results/plots/FX`.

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
quotes chronologically, and writes `data/clean/FX/Clean_<folder>.csv`. It warns
about empty or header-only files, and fails if there are no quote rows. You may
instead pass one file, or a vector of files with an explicit `output_file`.
By default, input under `data/raw/` is written to the same subfolder of
`data/clean/`, so `data/raw/<market>/<folder>` becomes
`data/clean/<market>/Clean_<folder>.csv` and a single file
`data/raw/<market>/<folder>/<file>.csv` becomes
`data/clean/<market>/<folder>/Clean_<file>.csv`. Input elsewhere is written to
`data/clean/`. Paths are relative to the working directory.
Different instruments must be cleaned separately. Output is never overwritten
unless `overwrite = TRUE`.

`read_raw_quotes(input)` reads the same input without cleaning it, for example
to plot the original quotes. It merges and sorts the files as the cleaner does
and returns `datetime`, `timestamp`, `Ask`, and `Bid` in the original prices.
Missing quotes are kept as `NA`. It accepts the same `columns`, `delimiter`,
and `datetime_format` arguments.

Supported input headers include `timestamp,askPrice,bidPrice` with Unix
milliseconds; `Gmt time,Ask,Bid` with `DD.MM.YYYY HH:MM:SS` UTC timestamps;
and tab-separated `DATE,TIME,BID,ASK` with `YYYY.MM.DD` dates. Fractional
seconds are retained. For other column names, supply a named `columns` list
using `ask`, `bid`, and either `timestamp`, `datetime`, or `date` and `time`.
An explicitly mapped time source takes precedence over auto-detected columns.
Specify only one time source.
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
returns, and interarrival times. The cleaning functions `clean_pure_price()`,
`clean_mid_price()`, `clean_bid_price()`, and `clean_ask_price()` require finite
numeric `Ask` and `Bid` columns and a positive finite `tick_multiplier`. The pure
and mid-price cleaners require quotes on the whole-tick grid and `Ask > Bid`:
off-grid, locked, or crossed quotes are rejected. Tiny floating-point errors
are snapped to the tick grid. Pure prices begin on the half-tick grid so their
changes are whole ticks; this changes results from the earlier initialization.
The bid and ask variants retain their existing rounded-quote behavior.
Single-row and empty quote data are supported.

`extract_returns` requires nonempty, finite, whole-tick `Return` values;
fractional returns are rejected rather than rounded into inconsistent sign
categories. `extract_interarrivals` requires whole-tick returns and
ordered finite Unix-millisecond `timestamp` values. It retains an initial `NA`
for the first observed jump and returns the subsequent time differences in
seconds; no jumps produce an empty vector. Equal timestamps are allowed by the
helper, although the simulation runner rejects nonpositive fitted interarrivals.
Run its checks with `Rscript tests/high-frequency-functions.R`.

## DTS dependency

Install the DTS package before running DTS fitting or simulations that use DTS jump
families. The Poisson–Tweedie sampler requires version 0.1.2 or later.
From the HFDA root, install the updated source from a sibling DTS checkout:

```sh
R CMD INSTALL ../DTS
```

Installing from source requires an R-compatible C++ compiler. The scripts use
the installed package through `DTS::`; they do not install packages at runtime.
Sampling and fitting results can differ from the former local DTS implementation.

Run the integration checks from the repository root with
`Rscript tests/dts-integration.R`. They also require the `SubTS` and
`fGarch` R packages.

## Jump distribution fitting

Source `scripts/modeling/LikelihoodFunctions.R` and call
`fit_jump_distribution(positive_integer_jumps, distribution)`. Observations must be
finite positive integers; fit positive and negative jump magnitudes separately.
It supports the DTS families, zero-truncated Poisson and negative binomial,
empirical proportions, and four modified-Levy distributions. The latter use
formulas from the original modified-Levy research scripts and do not require
external source files. They are fitting models, not IID simulation models.

Parametric fits use deterministic starting points with fixed parameter bounds.
DTS fits include starts that vary the scale and tempering based on the sample.
The fitter returns the converged candidate with the lowest negative
log-likelihood among those that produce valid probabilities.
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
signs. Set `price_column` to `Pure`, `BidTick`, or `AskTick`. The runner
checks that `Return` contains whole ticks and matches rounded changes in the
selected price from the second row onward. The legacy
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
Gamma and CTS fits scale observations by their mean and retry with wider
bounds when a parameter is near a bound. CTS alpha always stays within
[0.01, 0.99], so a fit with only alpha at its bound is not retried. Attempt and
boundary diagnostics are reported in `time_fit`.

By default, forecasts begin from 12:00 to 20:50 UTC, using the preceding nine
hours of training data. For all price columns, the training window is
`[begin, forecast_start)` and the test window is
`[forecast_start, forecast_start + horizon)`, with the last training price as
the simulated starting price. Set `legacy_price_windows = TRUE` for the earlier
`BidTick` and `AskTick` convention with open window endpoints and the first test
price as the starting price. Every mode compares against the last test price
and excludes simulated events at or beyond the horizon.
The first simulated wait is conditional on the time elapsed since the last
training jump. With bootstrap arrivals, a sampled duration equal to the elapsed
time places an event at the forecast origin. If the elapsed time exceeds the
fitted bootstrap support, the window errors. Choose a parametric arrival model
to forecast beyond the empirical support. CTS conditioning uses rejection
sampling and reports an error if it cannot draw enough tail samples.
The Markov/GARCH sampler no longer duplicates the first innovation or forces
an event when none occurs before the horizon.
Simulated waits are added to a floating-point clock (whole milliseconds for
bootstrap). A gamma fit with shape below one sometimes draws a wait shorter
than the clock's resolution, which is about 1e-13 seconds late in an hour-long
window. Such a wait is kept: its event shares the previous event's time, so
waits follow the fitted distribution exactly, and the saved durations are the
drawn values. Only a batch of 500 waits that cannot move the clock at all
stops with an error. Runs that finished before this change give the same
results. Configure window times,
distributions, and other settings using `run_simulation()`.
`time_distributions` accepts `bootstrap`, `CTS`, `exp`, and `gamma`, and all
four are used by default. By default, `jump_distributions` runs the five jump
models of the original study: `PoissonTweedie`, `Pareto`, `DiscreteStable`,
`Poisson`, and `NegativeBinomial`. Each is saved to its own file. Pass one or
more names to run fewer models; the DTS fits take most of the time.
`jump_distributions` accepts the DTS families `DiscreteStable`,
`DiscreteTruncatedStable`, `pRDTS`, `PoissonTweedie`, `Exponential`, and
`Pareto`, plus `Poisson` and `NegativeBinomial`. `BetaPrime` can be fitted
but not simulated, because DTS's beta-prime sampler overflows for large
tempering parameters. These names come from one list in
`LikelihoodFunctions.R`, which `SamplePath.R` sources when needed.
Poisson and negative-binomial jumps use zero-truncated inverse-CDF sampling;
this preserves their distributions but changes random draws from the previous
rejection sampler.

The runner publishes one complete `.rds` file per date, horizon, model, price
selection, and jump model, named `<date>_<label>_<jump model>_<horizon>min.rds`,
such as `2024-07-15_IID_PoissonTweedie_10min.rds`. The label is `IID` for the
`Pure` IID model and otherwise the price column and model, such as
`PURE_MARKOV` or `BIDTICK_IID`. Several jump models in one run are simulated
together, window by window, and then saved to separate files, so running them
together or separately gives the same file names. Each file is a list of time
models, each holding a list with one jump model and its `windows`, `dist_time`,
and `dist_jump`. Each window holds the simulated
terminal prices `rates`, `observed`, `begin_time`, `end_time`, `time_fit`, and
`jump_fit`; Markov windows add `markov_probs` and the GARCH fit. VaR and
exceptions are not stored: `read_simulation_results()` computes them from
`rates` for any probability. Existing
output files are not overwritten unless `overwrite = TRUE`. All output paths
and forecast times are checked before any simulation starts, so an existing
file stops the run before earlier outputs are computed. Each window gets a separate
random-number stream, and each time-model/jump-model pair a fixed substream of
it, numbered in `Simulation.R`. A pair's results therefore depend only on the
seed, dates, horizon, forecast times, and its own settings: they are the same
whichever other models run with it and however many workers are used, so a
model can be rerun on its own to reproduce or extend earlier results. New models
need their own stream number, and existing numbers must not change. Results
differ from the earlier IID simulation because event times and price boundaries
have been corrected, and from runs before per-model streams were introduced.

The runner requires the R packages `readr`, `SubTS`, and `fGarch`,
as well as DTS. Run its checks with `Rscript tests/iid-simulation.R` and
`Rscript tests/simulation.R`.

To retain simulated paths for visualization, set `store_paths = TRUE` in
`run_simulation()`. This is off by default because storing every path can make
result files very large. Stored windows include `paths`, `initial_price`,
and `horizon_seconds`; the default output remains unchanged. Saving paths does
not change the random draws or forecast results.

## Saving plots

Every plot function returns a `ggplot`. Source `scripts/plots/SavePlots.R` and
call `save_plot(plot, instrument, category, name)` to file it by market,
currency pair, and category:

```text
results/plots/
  FX/
    EURUSD/
      raw/          plots of the raw quotes before cleaning
        hourly/     one raw-quote plot per hour
      data/         plots of the cleaned data before modeling
        hourly/     one cleaned-quote plot per hour
      modeling/     model fits, diagnostics, and simulation results
      other/        any other plot of the pair
    GBPUSD/
    USDJPY/
```

Each file is written as
`results/plots/<market>/<instrument>/<category>/<instrument>_<category>_<name>.pdf`.
`market` defaults to `"FX"`, and `category` must be `raw`, `data`, `modeling`,
or `other`. Set `subfolder`, such as `"hourly"`, to keep a batch of plots in a
folder inside the category. Market, instrument, subfolder, and name use
letters, digits, `.`, `_`, or `-`.
Width and height are in millimetres (400 by 200 by default); set
`device = "png"` for PNG files. Existing files are not replaced unless
`overwrite = TRUE`. `plot_file()` returns the path without saving.

## Result analysis and plots

The shared helpers work with IID and Markov result files without fixed paths,
numbers of days, or model counts. Plotting requires `ggplot2`.

```r
source("scripts/plots/Results.R")
source("scripts/plots/Plots.R")
source("scripts/plots/SavePlots.R")

files <- list.files("results/iid", pattern = "\\.rds$", full.names = TRUE)
results <- read_simulation_results(files)
# Select a single horizon, time model, jump model, and probability.
series <- subset(results, file == files[1] &
                   dist_time == "bootstrap" & dist_jump == "PoissonTweedie" &
                   alpha == 0.05)
series <- series[order(series$end_time), ]
plot_var(series)
save_plot(plot_var(series), "EURUSD", "modeling",
          "var_bootstrap_PoissonTweedie_alpha0.05")
backtest_var(series$exception, alpha = 0.05)

models <- readRDS(files[1])
window <- models[[1]][[1]]$windows[[1]]
plot_rate_distribution(window)
plot_sample_paths(window, indices = 1:2) # requires store_paths = TRUE
```

Each result-table row represents one window and one lower-tail probability.
`VaR` is the empirical quantile and `ES` is the mean of simulated prices at or
below it, including ties; this conditional mean is not a fractional-tail ES
estimate. Exceptions use `observed <= VaR`. This differs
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

`adjust_bh(data, p_column, q)` applies a global Benjamini-Hochberg adjustment
and adds `bh_p_value` and `bh_reject` columns.
`summarize_bh(data, group_columns, p_column, q)` groups that globally adjusted
result and reports `n_tests`, `raw_rejections`, `bh_rejections`, `min_raw_p`,
and `min_bh_p` per group. Both return data frames that can be saved with
`write.csv()`. Name the p-value and grouping columns explicitly.

`plot_sample_paths()` accepts an optional observed data frame with `datetime`
(POSIXct) and `price` columns. For older files with saved paths but no metadata,
supply the actual `initial_price` and `horizon_seconds`; paths must match their
saved terminal rates and contain only events before the horizon.

## Data plots

`scripts/plots/DataPlots.R` holds every plot of the raw and cleaned data made
before any model is fitted. `save_data_plots()` makes all of them for one window and
saves them in the pair's `data` folder, from the repository root:

```r
source("scripts/plots/DataPlots.R")
source("scripts/plots/SavePlots.R")

quotes <- readr::read_csv("data/clean/FX/Clean_EURUSD_July_2024.csv",
                          show_col_types = FALSE)
begin <- as.POSIXct("2024-07-15 12:00:00", tz = "UTC")
save_data_plots(quotes, "EURUSD", begin, begin + 3600)
# Activity over a week, in hourly intervals:
save_data_plots(quotes, "EURUSD", as.POSIXct("2024-07-15", tz = "UTC"),
                as.POSIXct("2024-07-20", tz = "UTC"),
                plots = c("price_changes", "price_sd"))
```

Each file is written as
`results/plots/FX/<instrument>/data/<instrument>_data_<plot>_<begin>_<end>.pdf`,
with UTC times such as `20240715T120000`; set `market` for other markets. Each plot is titled with the
instrument and subtitled with the window. The plots are `quotes`, `jumps`,
`price_changes`, `price_sd`, `interarrival_series`,
`interarrival_distribution`, `acf_interarrivals`, `acf_jumps`, and
`acf_squared_jumps`; choose a subset with `plots`. Only rows in `[begin, end)`
are used. `price_column` sets the price drawn with the quotes and used for
`price_sd`, `interval_seconds` sets the activity interval (default one hour),
and `lag_max` the ACF lags (default 100). Jumps come from `Return`, so they
follow the price selected when cleaning. Every plot is made before anything is
written: if one cannot be made, such as the squared-jump ACF when all jumps
have the same size, the call stops and names it. Set `device = "png"` for PNG
files. Existing files are not replaced unless `overwrite = TRUE`.
`data_plots()` returns the same titled plots as a named list without saving
them.

To plot the raw quotes before cleaning, read them with `read_raw_quotes()`
from `Cleaning.R`. `save_raw_plots()` saves one plot of the original Ask and Bid
prices to the pair's `raw` folder, named
`<instrument>_raw_quotes_<begin>_<end>.pdf`:

```r
source("scripts/modeling/Cleaning.R")
raw <- read_raw_quotes("data/raw/FX/EURUSD_July_2024")
save_raw_plots(raw, "EURUSD", begin, begin + 3600)
```

`save_hourly_plots()` saves one quote plot for every hour of a period, such as
a full month. Cleaned quotes go to `data/hourly/` and raw quotes, with
`kind = "raw"`, to `raw/hourly/`:

```r
month <- as.POSIXct(c("2024-07-01", "2024-08-01"), tz = "UTC")
save_hourly_plots(quotes, "EURUSD", month[1], month[2])
save_hourly_plots(raw, "EURUSD", month[1], month[2], kind = "raw")
```

Each hour is `[start, start + 1 hour)`, and the last one ends at `end`. Hours
without quotes, such as weekends, are skipped, and their number is reported in a
message. Cleaned plots show `BidTick`, `AskTick`, and `Pure` in ticks; raw
plots show `Ask` and `Bid` in the original prices, omitting missing values.
The plots are titled with the pair and subtitled with the hour. Existing
files are not replaced unless `overwrite = TRUE`; this is checked for every
hour before any file is written.

The individual functions can also be used directly:

```r
source("scripts/modeling/HighFrequencyFunctions.R")
window <- quotes[quotes$datetime >= begin & quotes$datetime < begin + 3600, ]
plot_quotes(window)
plot_jumps(window)
activity <- summarize_activity(quotes, begin, begin + 3600, interval_seconds = 600)
plot_activity(activity)
arrivals <- extract_interarrivals(window)$interarrivals[-1]
plot_interarrivals(arrivals, type = "distribution")
plot_acf_series(list(interarrivals = arrivals))
```

`summarize_activity()` uses half-open intervals `[begin, end)` and retains
empty intervals. Its counts include positive and negative changes; `price_sd`
is missing when fewer than two observations are present. `plot_activity()`
can plot each count or the price standard deviation. `plot_acf_series()` also
accepts multiple named numeric series, such as observed and simulated jump
signs or model residuals, and computes each series' confidence bands from its
own sample size. The bands are the usual approximate white-noise bands.

## Model diagnostics

`scripts/plots/ModelDiagnostics.R` holds the plots and checks that compare
the data with fitted models. Source `DataPlots.R` as well to use
`plot_acf_series()` on residuals. Save these plots, and the simulation result
plots from `Plots.R`, in the `modeling` category, for example
`save_plot(plot, "EURUSD", "modeling", "jump_fit_positive")`.

`plot_jump_distribution()` compares empirical positive jump magnitudes with
named fitted probability vectors, such as `fit_jump_distribution(...)$dist`.
`plot_density_fits()` overlays supplied fitted densities on an empirical
density, and `plot_normal_qq()` draws a normal Q-Q plot. Fitting is kept in
the modeling scripts; these plots do not refit models or change parameters.

```r
grid <- seq(0, max(arrivals), length.out = 200)
fitted <- data.frame(x = grid, density = dexp(grid, rate = 1 / mean(arrivals)),
                     model = "Exponential")
plot_density_fits(arrivals, fitted)
```

Use `summarize_model_parameters()` from `Results.R` on a result table filtered
to one `alpha`, choosing `"garch"` or `"markov"`. It returns means, standard
deviations, and t-based confidence intervals; `plot_parameter_summary()` plots
them against a selected grouping column. Filter to a single horizon or add an
explicit horizon column to `group_columns` to avoid pooling horizons. Windows
can be dependent, so these ordinary t intervals are descriptive and should
not be interpreted as dependence-adjusted inference.
`test_sign_dependence()` reports the transition counts and likelihood-ratio
test for nonzero return signs. Its chi-square p-value is asymptotic and can be
unreliable with sparse transition counts.

`compare_garch()` requires `rugarch` and fits the five previously compared
specifications using the same zero-mean normal model. Its AIC and BIC are
`rugarch`'s per-observation criteria; multiply differences by the sample size
for total differences. Failed or nonconverged fits are reported explicitly and
must not be ranked against converged fits. The two numbers in a model name use
`rugarch` order: ARCH lags, then GARCH lags. Run `Rscript tests/plots.R` for
synthetic result, diagnostic, and rendering checks; the GARCH fit check runs
when `rugarch` is installed.
