env <- new.env(parent = globalenv())
source("scripts/modeling/LikelihoodFunctions.R", local = env)
fit <- env$fit_jump_distribution
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

for (sample in list(numeric(), c(1, NA), c(1, Inf), c(0, 1), c(-1, 1),
                    c(1, 1.5), "1")) {
  stopifnot(fails(fit(sample, "Poisson")))
}
stopifnot(fails(fit(1, "unknown")), fails(fit(1, NA_character_)),
          fails(fit(1, "Poisson", max_jump = 0)),
          fails(fit(1, "Poisson", max_jump = 1.5)))

empirical <- fit(c(1, 1, 3), "Proportions")
stopifnot(identical(empirical$parameters, c(2 / 3, 0, 1 / 3)),
          identical(empirical$dist, empirical$parameters),
          identical(fit(c(1, 1, 3), "Proportions", 4)$dist,
                    c(2 / 3, 0, 1 / 3, 0)))

sample <- c(rep(1, 25), rep(2, 12), rep(3, 5), 4, 5, 7, 9)
poisson <- fit(sample, "Poisson", max_jump = 12)
expected <- -sum(dpois(sample, poisson$parameters, log = TRUE) -
                   log(-expm1(-poisson$parameters)))
stopifnot(isTRUE(all.equal(poisson$value, expected)),
          length(poisson$dist) == 12L, poisson$convergence == 0,
          length(poisson$attempts) == 3L,
          poisson$value <= min(vapply(poisson$attempts, function(x) {
            if (is.null(x$value)) Inf else x$value
          }, numeric(1))) + 1e-8)

nb <- fit(sample, "NegativeBinomial")
p <- nb$parameters
expected <- -sum(dnbinom(sample, size = p[1], prob = p[2], log = TRUE) -
                   log(-expm1(dnbinom(0, size = p[1], prob = p[2], log = TRUE))))
stopifnot(isTRUE(all.equal(nb$value, expected)), length(nb$dist) == 50L)

sparse <- fit(c(1, 1000), "Poisson")
stopifnot(is.finite(sparse$value), all(is.finite(sparse$dist)))
boundary_warning <- FALSE
boundary_fit <- withCallingHandlers(fit(rep(1, 20), "Poisson"), warning = function(w) {
  boundary_warning <<- TRUE
  invokeRestart("muffleWarning")
})
stopifnot(boundary_warning, any(boundary_fit$boundary))

# Compare with the original modified-Levy formulas on a range where gamma
# and factorial are representable, then fit observations above the old cutoff.
alpha <- 0.4
beta <- 2
rho <- 1.5
a <- 0.7
k <- 1:15
original <- list(
  M.L.DiscreteStable = gamma(k - alpha) / factorial(k) /
    (gamma(1 - alpha) / alpha),
  M.L.PoissonTweedie = (1 + a)^(-(k - alpha)) * gamma(k - alpha) /
    factorial(k) / (gamma(1 - alpha) / alpha *
                      ((1 + a)^alpha - a^alpha)),
  M.L.Pareto = beta * gamma(k - alpha) / (k + beta - alpha) /
    factorial(k) / (gamma(1 - alpha) * beta / alpha *
                      (1 / (beta - alpha) - base::beta(alpha + 1, beta - alpha))),
  M.L.BetaPrime = gamma(k - alpha) * base::beta(rho, beta + k - alpha) /
    base::beta(rho, beta) / factorial(k) /
    (gamma(1 - alpha) / (alpha * base::beta(rho, beta)) *
       (base::beta(rho, beta - alpha) -
          base::beta(alpha + rho, beta - alpha)))
)
parameters <- list(M.L.DiscreteStable = alpha, M.L.PoissonTweedie = c(alpha, a),
                   M.L.Pareto = c(alpha, beta), M.L.BetaPrime = c(alpha, beta, rho))
for (family in names(original)) {
  actual <- exp(env$.hfda_modified_levy_log_pmf(k, family, parameters[[family]]))
  stopifnot(isTRUE(all.equal(actual, original[[family]], tolerance = 1e-10)))
  result <- suppressWarnings(fit(c(rep(1, 20), 2, 3, 51, 60), family, 60))
  expected <- -sum(env$.hfda_modified_levy_log_pmf(
    c(rep(1, 20), 2, 3, 51, 60), family, result$parameters
  ))
  stopifnot(is.finite(result$value), isTRUE(all.equal(result$value, expected)),
            length(result$dist) == 60L, all(is.finite(result$dist)))
}

if (requireNamespace("DTS", quietly = TRUE)) {
  truncated_sample <- c(1, 2, 50)
  truncated_fit <- suppressWarnings(fit(truncated_sample, "DiscreteTruncatedStable"))
  reference <- DTS::edts(c(0.2, 0.001, 100), truncated_sample,
                         tf = "discrete-truncated-stable", zt = TRUE)
  stopifnot(truncated_fit$convergence == 0, truncated_fit$value <= reference + 1e-6,
            all(is.finite(truncated_fit$dist)))

  prdts_fit <- suppressWarnings(fit(c(1, 2, 75), "pRDTS"))
  stopifnot(prdts_fit$convergence == 0, is.finite(prdts_fit$value),
            all(is.finite(prdts_fit$dist)))
}

env$optim <- function(par, fn, ...) {
  if (par == 1) stop("first start failed")
  list(par = par, value = fn(par), convergence = 0)
}
selected <- env$.hfda_optimize(as.list(c(1, 2, 3)), 0, 4,
                               function(p) (p - 3)^2, "test")
stopifnot(selected$fit$par == 3, selected$fit$value == 0,
          identical(selected$attempts[[1]]$error, "first start failed"))
env$optim <- function(par, fn, ...) {
  stopifnot(is.finite(fn(0)))
  list(par = par, value = fn(par), convergence = 0)
}
selected <- env$.hfda_optimize(list(2), 0, 4,
                               function(p) if (p == 0) Inf else p, "test")
stopifnot(selected$attempts[[1]]$invalid_evaluations == 1L)
selected <- env$.hfda_optimize(list(2, 3), 0, 4, identity, "test",
                               probabilities = function(p) {
                                 if (p == 2) stop("Invalid fitted probabilities")
                                 c(0.25, 0.75)
                               })
stopifnot(selected$fit$par == 3, identical(selected$dist, c(0.25, 0.75)),
          identical(selected$attempts[[1]]$error, "Invalid fitted probabilities"))
env$optim <- function(...) stop("all starts failed")
stopifnot(fails(env$.hfda_optimize(list(1, 2), 0, 4, identity, "test")))
