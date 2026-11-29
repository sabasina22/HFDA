families <- c(
  DiscreteStable = "discrete-stable",
  DiscreteTruncatedStable = "discrete-truncated-stable",
  pRDTS = "discrete-pRDTS",
  PoissonTweedie = "poisson-tweedie",
  Exponential = "exp-tempering",
  BetaPrime = "beta-prime-tempering",
  Pareto = "Pareto-tempering"
)

sample <- c(1, 1, 2, 3, 4)
for (path in "scripts/modeling/LikelihoodFunctions.R") {
  env <- new.env(parent = globalenv())
  source(path, local = env)
  env$optim <- function(par, fn, ..., lower = -Inf, upper = Inf,
                        method = "Nelder-Mead") {
    list(par = par, value = fn(par, ...), convergence = 0)
  }

  for (distribution in names(families)) {
    capture.output(result <- env$fit_jump_distribution(sample, distribution))
    expected <- DTS::edts(result$parameters, sample, tf = families[[distribution]],
                          zt = TRUE)
    if (!is.null(result$value)) {
      stopifnot(isTRUE(all.equal(result$value, expected)))
    }
    if (!is.null(result$dist)) {
      parameters <- result$parameters
      tp <- if (length(parameters) > 2) parameters[-(1:2)] else numeric()
      expected_dist <- DTS::ddts(1:50, parameters[1], parameters[2], tp = tp,
                                 tf = families[[distribution]], zt = TRUE)
      stopifnot(isTRUE(all.equal(result$dist, expected_dist)))
    }
  }
  rm("optim", envir = env)
  real_sample <- c(rep(1, 25), rep(2, 12), rep(3, 5), 4, 5, 7, 9)
  for (distribution in names(families)) {
    result <- suppressWarnings(env$fit_jump_distribution(real_sample, distribution))
    expected <- DTS::edts(result$parameters, real_sample,
                          tf = families[[distribution]], zt = TRUE)
    stopifnot(all(is.finite(result$parameters)), is.finite(result$value),
              isTRUE(all.equal(result$value, expected)),
              all(result$dist >= 0), all(result$dist <= 1))
  }
}

env <- new.env(parent = globalenv())
source("scripts/modeling/SamplePath.R", local = env)
# The scripts' shared list must match the DTS tempering functions above.
stopifnot(identical(env$.hfda_dts_families, families),
          identical(env$.hfda_simulated_jumps,
                    c(setdiff(names(families), "BetaPrime"), "Poisson", "NegativeBinomial")))
# (alpha, eta, tempering...) for the positive and negative jumps of each family.
simulated <- list(
  DiscreteStable = list(c(0.5, 0.8), c(0.6, 1.1)),
  DiscreteTruncatedStable = list(c(0.5, 0.8, 5), c(0.6, 1.1, 8)),
  pRDTS = list(c(0.5, 0.8, 1, 0.5), c(0.6, 1.1, 1.5, 0.3)),
  PoissonTweedie = list(c(0.5, 0.8, 2), c(0.6, 1.1, 3)),
  Exponential = list(c(0.5, 0.8, 2), c(0.6, 1.1, 3)),
  Pareto = list(c(0.5, 0.8, 2), c(0.6, 1.1, 3))
)
stopifnot(setequal(names(simulated), intersect(env$.hfda_simulated_jumps, names(families))))
for (distribution in names(simulated)) {
  positive_par <- simulated[[distribution]][[1]]
  negative_par <- simulated[[distribution]][[2]]
  tf <- families[[distribution]]

  set.seed(42)
  actual <- env$simulate_jumps(8, 7, distribution, positive_par, negative_par)
  set.seed(42)
  positive <- DTS::rdts(8, positive_par[1], positive_par[2],
                        tp = positive_par[-(1:2)], tf = tf, zt = TRUE)
  negative <- -DTS::rdts(7, negative_par[1], negative_par[2],
                         tp = negative_par[-(1:2)], tf = tf, zt = TRUE)
  stopifnot(identical(actual$positive_sample, positive),
            identical(actual$negative_sample, negative),
            all(actual$positive_sample > 0), all(actual$negative_sample < 0))

  empty <- env$simulate_jumps(0, 0, distribution, positive_par, negative_par)
  stopifnot(length(empty$positive_sample) == 0,
            length(empty$negative_sample) == 0)
}
# Omitting tp for DiscreteStable matches the original sampler's draws.
set.seed(42)
generic <- env$simulate_jumps(8, 0, "DiscreteStable", c(0.5, 0.8), 1)$positive_sample
set.seed(42)
stopifnot(identical(generic, DTS::rdts(8, 0.5, 0.8, tf = "discrete-stable", zt = TRUE)))
stopifnot(grepl("Unsupported jump distribution",
                as.character(try(env$simulate_jumps(1, 1, "BetaPrime", c(0.5, 0.8, 2, 2),
                                                    c(0.5, 0.8, 2, 2)), silent = TRUE))))

set.seed(42)
par <- c(0.5, 0.8, 2)
draws <- env$simulate_jumps(12000, 0, "PoissonTweedie", par, par)$positive_sample
expected <- DTS::ddts(1L, par[1], par[2], tp = par[3], tf = "poisson-tweedie", zt = TRUE)
stopifnot(abs(mean(draws == 1L) - expected) < 0.02)

set.seed(27)
for (case in list(
  list(distribution = "Poisson", par = 0.7,
       pmf = dpois(1:3, 0.7) / (1 - dpois(0, 0.7))),
  list(distribution = "NegativeBinomial", par = c(0.6, 0.7),
       pmf = dnbinom(1:3, size = 0.6, prob = 0.7) /
         (1 - dnbinom(0, size = 0.6, prob = 0.7)))
)) {
  draw <- env$simulate_jumps(20000, 20000, case$distribution, case$par, case$par)
  stopifnot(all(draw$positive_sample > 0), all(draw$negative_sample < 0),
            all(abs(vapply(1:3, function(k) mean(draw$positive_sample == k),
                           numeric(1)) - case$pmf) < 0.015),
            all(abs(vapply(1:3, function(k) mean(draw$negative_sample == -k),
                           numeric(1)) - case$pmf) < 0.015))
  empty <- env$simulate_jumps(0, 0, case$distribution, case$par, case$par)
  stopifnot(length(empty$positive_sample) == 0, length(empty$negative_sample) == 0)
}
extreme <- env$simulate_jumps(1000, 1000, "NegativeBinomial",
                              c(0.0001, 0.9999), c(0.0001, 0.9999))
stopifnot(all(extreme$positive_sample > 0), all(extreme$negative_sample < 0))
