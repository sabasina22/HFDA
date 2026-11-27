# HFDA

Research scripts for high-frequency data cleaning, model fitting, simulation,
and plotting. This project is separate from the DTS R package.

- `scripts/cleaning/`: data preparation
- `scripts/model-runs/`: model fitting and simulation
- `scripts/plots/`: analysis and result visualizations

These are research scripts, not a ready-to-run R package. Paths beginning with
`/PATH/TO/` are placeholders and must be configured before running. The
original data and generated results are not included. Some scripts also source
local helpers and require additional R packages; review them before execution.

## High-frequency helpers

Source `scripts/model-runs/HighFrequencyFunctions.R` for quote conversion,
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

Source `scripts/model-runs/LikelihoodFunctions.R` and call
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
source("scripts/model-runs/Simulation.R")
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
Its nested result format
remains compatible with the existing result-plot scripts. Existing output files
are not overwritten unless `overwrite = TRUE`. Each window gets a separate
random-number stream, reproducible for a fixed seed and configuration regardless
of worker count. Results differ from the earlier IID simulation because event
times and price boundaries have been corrected.

The runner requires the R packages `readr`, `MASS`, `SubTS`, and `fGarch`,
as well as DTS. Run its checks with `Rscript tests/iid-simulation.R` and
`Rscript tests/simulation.R`.
