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
for (path in "scripts/model-runs/LikelihoodFunctions.R") {
  env <- new.env(parent = globalenv())
  source(path, local = env)
  env$optim <- function(par, fn, ..., lower = -Inf, upper = Inf,
                        method = "Nelder-Mead") {
    list(par = par, value = fn(par, ...), convergence = 0)
  }

  for (distribution in names(families)) {
    capture.output(result <- env$Par_likelihood(sample, distribution))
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
    result <- suppressWarnings(env$Par_likelihood(real_sample, distribution))
    expected <- DTS::edts(result$parameters, real_sample,
                          tf = families[[distribution]], zt = TRUE)
    stopifnot(all(is.finite(result$parameters)), is.finite(result$value),
              isTRUE(all.equal(result$value, expected)),
              all(result$dist >= 0), all(result$dist <= 1))
  }
}

env <- new.env(parent = globalenv())
source("scripts/model-runs/SamplePath.R", local = env)
for (distribution in c("DiscreteStable", "PoissonTweedie", "Pareto")) {
  positive_par <- c(0.5, 0.8, 2)
  negative_par <- c(0.6, 1.1, 3)
  tf <- families[[distribution]]

  set.seed(42)
  actual <- env$simulate_jumps(8, 7, distribution, positive_par, negative_par)
  set.seed(42)
  positive <- DTS::rdts(8, positive_par[1], positive_par[2],
                        tp = positive_par[3], tf = tf, zt = TRUE)
  negative <- -DTS::rdts(7, negative_par[1], negative_par[2],
                         tp = negative_par[3], tf = tf, zt = TRUE)
  stopifnot(identical(actual$positive_sample, positive),
            identical(actual$negative_sample, negative))

  empty <- env$simulate_jumps(0, 0, distribution, positive_par, negative_par)
  stopifnot(length(empty$positive_sample) == 0,
            length(empty$negative_sample) == 0)
}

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
