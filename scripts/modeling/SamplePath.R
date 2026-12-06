library("SubTS")
library("fGarch")

# The jump fitter and the shared model lists live in LikelihoodFunctions.R.
if (!exists("fit_jump_distribution", mode = "function") || !exists(".hfda_dts_families")) {
  .hfda_likelihood_file <- local({
    paths <- lapply(sys.frames(), function(frame) frame$ofile)
    paths <- Filter(function(path) {
      is.character(path) && length(path) == 1L && basename(path) == "SamplePath.R"
    }, paths)
    directories <- c(dirname(as.character(unlist(paths))), ".", file.path("scripts", "modeling"))
    candidates <- file.path(directories, "LikelihoodFunctions.R")
    existing <- candidates[file.exists(candidates)]
    if (length(existing)) normalizePath(existing[1L]) else NULL
  })
  if (is.null(.hfda_likelihood_file)) {
    stop("SamplePath.R requires LikelihoodFunctions.R; source it first", call. = FALSE)
  }
  source(.hfda_likelihood_file, local = environment())
  rm(.hfda_likelihood_file)
}

.hfda_require_poisson_tweedie <- function() {
  if (!requireNamespace("DTS", quietly = TRUE) ||
      numeric_version(getNamespaceVersion("DTS")) < "0.1.2") {
    stop("PoissonTweedie simulation requires DTS 0.1.2 or later. ",
         "Install the updated DTS package before simulating.", call. = FALSE)
  }
}

fit_jumps <- function(returns, distribution) {
  if (!length(returns$positive) || !length(returns$negative) ||
      any(!is.finite(returns$positive)) || any(!is.finite(returns$negative))) {
    stop("Jump fitting requires finite positive and negative returns", call. = FALSE)
  }
  if (distribution == "PoissonTweedie") .hfda_require_poisson_tweedie()
  positive_jumps <- fit_jump_distribution(returns$positive, distribution)
  negative_jumps <- fit_jump_distribution(-1 * returns$negative, distribution)
  positive_proportion <- returns$positive_proportion
  negative_proportion <- returns$negative_proportion
  list("positive_jumps" = positive_jumps,
       "negative_jumps" = negative_jumps,
       "positive_probability" =
         positive_proportion / (positive_proportion + negative_proportion))
}

simulate_jumps <- function(n_pos, n_neg, distribution, positive_par, negative_par) {
  if (length(n_pos) != 1L || length(n_neg) != 1L ||
      any(!is.finite(c(n_pos, n_neg))) || n_pos < 0 || n_neg < 0 ||
      n_pos != floor(n_pos) || n_neg != floor(n_neg)) {
    stop("Jump counts must be nonnegative integers", call. = FALSE)
  }
  truncated_quantile <- function(n, log_zero, quantile) {
    if (!is.finite(log_zero) || log_zero >= 0) {
      stop("Invalid zero-truncated jump distribution", call. = FALSE)
    }
    if (!n) return(numeric())
    log_tail <- log(runif(n)) + log(-expm1(log_zero))
    sample <- quantile(log_tail)
    if (length(sample) != n || any(!is.finite(sample)) || any(sample <= 0)) {
      stop("Zero-truncated jump sampler returned invalid values", call. = FALSE)
    }
    sample
  }
  if (!distribution %in% .hfda_simulated_jumps) {
    stop("Unsupported jump distribution: ", distribution, call. = FALSE)
  }
  if (distribution %in% names(.hfda_dts_families)) {
    if (distribution == "PoissonTweedie") .hfda_require_poisson_tweedie()
    tf <- .hfda_dts_families[[distribution]]
    # Parameters are (alpha, eta, tempering...), as returned by fit_jump_distribution().
    sampler <- function(n, par) {
      DTS::rdts(n, par[1], par[2], tp = par[-(1:2)], tf = tf, c = 1, zt = TRUE)
    }
  } else if (distribution == "Poisson") {
    sampler <- function(n, par) {
      if (length(par) < 1L || !is.finite(par[1]) || par[1] <= 0) {
        stop("Poisson rate must be positive and finite", call. = FALSE)
      }
      truncated_quantile(n, -par[1], function(p) {
        qpois(p, lambda = par[1], lower.tail = FALSE, log.p = TRUE)
      })
    }
  } else {
    sampler <- function(n, par) {
      if (length(par) < 2L || any(!is.finite(par[1:2])) ||
          par[1] <= 0 || par[2] <= 0 || par[2] >= 1) {
        stop("Negative-binomial size and probability are invalid", call. = FALSE)
      }
      log_zero <- dnbinom(0, size = par[1], prob = par[2], log = TRUE)
      truncated_quantile(n, log_zero, function(p) {
        qnbinom(p, size = par[1], prob = par[2], lower.tail = FALSE, log.p = TRUE)
      })
    }
  }
  # Positive jumps are drawn first, as in the original per-family branches.
  positive_sample <- sampler(n_pos, positive_par)
  negative_sample <- -sampler(n_neg, negative_par)
  list("positive_sample" = positive_sample, "negative_sample" = negative_sample)
}

# Draws jump sizes for one path's signs (1 = up, 0 = down).
.hfda_sign_jumps <- function(signs, distribution, jump_fit) {
  jump <- numeric(length(signs))
  if (!length(signs)) return(jump)
  n_positive <- sum(signs == 1)
  n_negative <- length(signs) - n_positive
  sampled <- simulate_jumps(n_positive, n_negative, distribution,
                            jump_fit$positive_jumps$parameters,
                            jump_fit$negative_jumps$parameters)
  if (length(sampled$positive_sample) != n_positive ||
      length(sampled$negative_sample) != n_negative ||
      any(!is.finite(sampled$positive_sample)) ||
      any(!is.finite(sampled$negative_sample))) {
    stop("Jump sampler returned invalid values", call. = FALSE)
  }
  jump[signs == 1] <- sampled$positive_sample
  jump[signs == 0] <- sampled$negative_sample
  jump
}

# Argument checks shared by simulate_paths_markov() and simulate_paths_iid().
.hfda_check_path_inputs <- function(m, increment, keep_paths, interarrivals) {
  if (length(m) != 1L || !is.finite(m) || m < 1 || m != floor(m) ||
      length(increment) != 1L || !is.finite(increment) || increment <= 0) {
    stop("m must be a positive integer and increment must be positive", call. = FALSE)
  }
  if (!is.logical(keep_paths) || length(keep_paths) != 1L || is.na(keep_paths)) {
    stop("keep_paths must be TRUE or FALSE", call. = FALSE)
  }
  if (!length(interarrivals) || any(!is.finite(interarrivals)) ||
      any(interarrivals <= 0)) {
    stop("interarrivals must contain positive finite values", call. = FALSE)
  }
}

fit_interarrivals_garch <- function(interarrivals) {
  if (!length(interarrivals) || any(!is.finite(interarrivals)) ||
      any(interarrivals <= 0)) {
    stop("GARCH fitting requires positive finite interarrival times", call. = FALSE)
  }
  attempts <- list()
  for (algorithm in c("nlminb", "lbfgsb", "nlminb+nm", "lbfgsb+nm")) {
    result <- tryCatch({
      fitted_model <- garchFit(formula = ~garch(1, 1), interarrivals,
                               include.mean = FALSE, trace = FALSE,
                               cond.dist = "QMLE", algorithm = algorithm)
      convergence <- fitted_model@fit$convergence
      if (length(convergence) != 1L || !is.finite(convergence) ||
          convergence != 0) {
        stop("optimizer did not converge: ",
             paste(fitted_model@fit$message, collapse = " "), call. = FALSE)
      }
      par <- fitted_model@fit$par[c("omega", "alpha1", "beta1")]
      value <- fitted_model@fit$value
      sigmas <- fitted_model@sigma.t
      innovations <- residuals(fitted_model, standardize = TRUE)
      if (length(value) != 1L || !is.finite(value) ||
          length(par) != 3L || any(!is.finite(par)) ||
          par[1] <= 0 || any(par[2:3] < 0) ||
          length(sigmas) != length(interarrivals) ||
          any(!is.finite(sigmas)) || any(sigmas <= 0) ||
          length(innovations) != length(interarrivals) ||
          any(!is.finite(innovations)) || any(innovations <= 0)) {
        stop("optimizer returned invalid GARCH parameters or residuals", call. = FALSE)
      }
      list("alpha0" = unname(par[1]), "alpha1" = unname(par[2]),
           "beta1" = unname(par[3]),
           "last_duration" = tail(interarrivals, 1), "last_sigma" = tail(sigmas, 1),
           "innovations" = innovations, "convergence" = convergence,
           "message" = fitted_model@fit$message, "algorithm" = algorithm)
    }, error = function(e) list(error = conditionMessage(e)))
    if (is.null(result$error)) {
      result$attempts <- attempts
      return(result)
    }
    attempts[[algorithm]] <- result$error
  }
  stop("Unable to fit GARCH: ",
       paste(paste(names(attempts), unlist(attempts), sep = ": "),
             collapse = "; "), call. = FALSE)
}

fit_innovations <- function(innovations, distribution) {
  if (!length(innovations) || any(!is.finite(innovations)) || any(innovations <= 0)) {
    stop("Arrival times must be positive and finite", call. = FALSE)
  }
  if (distribution == "bootstrap") {
    return(list(par = 0, value = 0))
  }
  scale <- mean(innovations)
  if (distribution == "exp") {
    rate <- 1 / scale
    return(list(par = rate, value = -sum(dexp(innovations, rate, log = TRUE))))
  }
  if (!distribution %in% c("CTS", "gamma")) {
    stop("Unsupported arrival-time distribution: ", distribution, call. = FALSE)
  }

  # Estimate in units of the sample mean, then return parameters in the input units.
  x <- innovations / scale
  if (distribution == "CTS") {
    start <- c(0.1, 2, 1)
    objective <- function(par) {
      -sum(log(dSubCTS(x, alpha = par[1], c = par[2], ell = par[3])))
    }
    original_parameters <- function(par) c(par[1], par[2] * scale^par[1], par[3] * scale)
  } else {
    start <- c(1, 1)
    objective <- function(par) -sum(dgamma(x, shape = par[1], rate = par[2], log = TRUE))
    original_parameters <- function(par) c(par[1], par[2] / scale)
  }

  # Retries widen the bounds, which only helps parameters whose bounds widen.
  # CTS alpha stays within [0.01, 0.99], so a fit at that bound is not retried.
  widens <- rep(TRUE, length(start))
  if (distribution == "CTS") widens[1] <- FALSE
  attempts <- list()
  best <- NULL
  for (i in 1:3) {
    lower <- rep(10^-i, length(start))
    upper <- rep(10^(i + 2L), length(start))
    if (distribution == "CTS") {
      lower[1] <- 0.01
      upper[1] <- 0.99
    }
    result <- tryCatch({
      fit <- optim(start, function(par) {
        value <- objective(par)
        if (is.finite(value)) value else 1e50
      }, lower = lower, upper = upper, method = "L-BFGS-B")
      if (fit$convergence != 0L || !is.finite(fit$value) || fit$value >= 1e50 ||
          any(!is.finite(fit$par))) {
        stop("optimization did not converge to finite parameters", call. = FALSE)
      }
      tolerance <- 1e-4 * pmax(1, abs(fit$par))
      fit$boundary <- fit$par - lower <= tolerance | upper - fit$par <= tolerance
      fit
    }, error = function(e) list(error = conditionMessage(e)))
    if (!is.null(result$error)) {
      attempts[[i]] <- list(error = result$error)
      next
    }
    attempts[[i]] <- list(value = result$value + length(x) * log(scale),
                          convergence = result$convergence, boundary = result$boundary)
    if (is.null(best) || result$value <= best$value) best <- result
    if (!any(result$boundary & widens)) break
    start <- result$par
  }
  if (is.null(best)) {
    errors <- vapply(attempts, function(attempt) attempt$error, character(1))
    stop("Unable to fit the ", distribution, " arrival-time distribution: ",
         paste(unique(errors), collapse = "; "), call. = FALSE)
  }
  if (any(best$boundary)) {
    warning(distribution, " arrival-time fit is near an optimization boundary", call. = FALSE)
  }
  list(par = original_parameters(best$par),
       value = best$value + length(x) * log(scale), convergence = best$convergence,
       boundary = best$boundary, attempts = attempts)
}

simulate_innovations <- function(n, innovations, distribution, parameters) {
  if (distribution == "bootstrap") {
    return(innovations[sample.int(length(innovations), n, replace = TRUE)])
  }
  if (distribution == "CTS") {
    return(rSubCTS(as.double(n), alpha = parameters[1], c = parameters[2], ell = parameters[3]))
  }
  if (distribution == "exp") {
    return(rexp(n, rate = parameters[1]))
  }
  if (distribution == "gamma") {
    return(rgamma(n, shape = parameters[1], rate = parameters[2]))
  }
  stop("Unsupported arrival-time distribution: ", distribution, call. = FALSE)
}

.hfda_conditional_waits <- function(n, age, observations, distribution, parameters,
                                    scale = 1, memoryless = FALSE) {
  if (!is.numeric(age) || length(age) != 1L || !is.finite(age) || age < 0) {
    stop("elapsed_since_jump must be nonnegative and finite", call. = FALSE)
  }
  if (age == 0 || (memoryless && distribution == "exp")) return(NULL)
  if (!is.finite(scale) || scale <= 0) stop("Invalid first interarrival scale", call. = FALSE)

  if (distribution == "bootstrap") {
    durations <- scale * observations
    if (any(!is.finite(durations) | durations <= 0)) {
      stop("Bootstrap durations must be positive and finite", call. = FALSE)
    }
    eligible <- durations[durations >= age]
    if (!length(eligible)) {
      stop("The elapsed time since the last jump exceeds the fitted bootstrap support",
           call. = FALSE)
    }
    return(eligible[sample.int(length(eligible), n, replace = TRUE)] - age)
  }
  threshold <- age / scale
  if (distribution == "exp") {
    residuals <- rexp(n, rate = parameters[1])
  } else if (distribution == "gamma") {
    log_survival <- pgamma(threshold, shape = parameters[1], rate = parameters[2],
                           lower.tail = FALSE, log.p = TRUE)
    residuals <- qgamma(log_survival + log(runif(n)), shape = parameters[1],
                        rate = parameters[2], lower.tail = FALSE, log.p = TRUE) - threshold
  } else if (distribution == "CTS") {
    # SubTS exposes a sampler and density, so draw from the conditional tail by rejection.
    residuals <- numeric(n)
    filled <- 0
    drawn <- 0
    budget <- max(10000, 1000 * n)
    while (filled < n && drawn < budget) {
      batch_size <- min(max(256, n - filled), 10000, budget - drawn)
      batch <- simulate_innovations(batch_size, observations, distribution, parameters)
      if (length(batch) != batch_size || any(!is.finite(batch) | batch <= 0)) {
        stop("Simulated CTS innovations must be positive and finite", call. = FALSE)
      }
      accepted <- head(batch[batch >= threshold], n - filled)
      residuals[filled + seq_along(accepted)] <- accepted - threshold
      filled <- filled + length(accepted)
      drawn <- drawn + batch_size
    }
    if (filled < n) {
      stop("Unable to sample the conditional CTS tail at the elapsed time", call. = FALSE)
    }
  } else {
    stop("Unsupported arrival-time distribution: ", distribution, call. = FALSE)
  }
  waits <- scale * residuals
  if (length(waits) != n || any(!is.finite(waits) | waits < 0)) {
    stop("Invalid conditional waiting time", call. = FALSE)
  }
  waits
}

simulate_garch <- function(increment, alpha0, alpha1, beta1, last_duration, last_sigma,
                           innovations, distribution, parameters, first_wait = NULL,
                           elapsed_since_jump = 0) {
  if (length(increment) != 1L || !is.finite(increment) || increment <= 0 ||
      any(!is.finite(c(alpha0, alpha1, beta1, last_duration, last_sigma))) ||
      alpha0 <= 0 || alpha1 < 0 || beta1 < 0 || last_duration <= 0 || last_sigma <= 0) {
    stop("Invalid GARCH simulation parameters", call. = FALSE)
  }
  elapsed <- 0
  previous_duration <- last_duration
  previous_sigma <- last_sigma
  batches <- list()
  if (!is.null(first_wait)) {
    if (first_wait >= increment) return(list(durations = numeric()))
    elapsed <- first_wait
    previous_duration <- elapsed_since_jump + first_wait
    previous_sigma <- sqrt(alpha0 + alpha1 * last_duration^2 + beta1 * last_sigma^2)
    batches[[1L]] <- first_wait
  }
  # The clock is a compensated (Kahan) sum. A duration below its resolution leaves
  # the clock in place and its event shares the previous event's time, which keeps
  # the fitted distribution exact; the compensation carries the lost time forward.
  correction <- 0
  repeat {
    draws <- simulate_innovations(500, innovations, distribution, parameters)
    if (length(draws) != 500L || any(!is.finite(draws)) || any(draws <= 0)) {
      stop("Simulated GARCH innovations must be positive and finite", call. = FALSE)
    }
    batch_start <- elapsed
    durations <- numeric(500L)
    for (j in seq_along(draws)) {
      sigma <- sqrt(alpha0 + alpha1 * previous_duration^2 + beta1 * previous_sigma^2)
      duration <- sigma * draws[j]
      adjusted <- duration - correction
      next_elapsed <- elapsed + adjusted
      if (!is.finite(duration) || duration <= 0) {
        stop("Simulated GARCH interarrival times must be positive and finite", call. = FALSE)
      }
      if (next_elapsed >= increment) {
        batches[[length(batches) + 1L]] <- durations[seq_len(j - 1L)]
        return(list("durations" = unlist(batches, use.names = FALSE)))
      }
      durations[j] <- duration
      correction <- (next_elapsed - elapsed) - adjusted
      elapsed <- next_elapsed
      previous_duration <- duration
      previous_sigma <- sigma
    }
    if (elapsed <= batch_start) {
      stop("Simulated GARCH interarrival times are too small to advance the clock",
           call. = FALSE)
    }
    batches[[length(batches) + 1L]] <- durations
  }
}

calculate_transition_matrix <- function(sequence) {
  if (length(sequence) < 2L || any(!is.finite(sequence)) ||
      any(!sequence %in% c(-1, 1))) {
    stop("Markov fitting requires at least two nonzero return signs", call. = FALSE)
  }
  transitions <- matrix(0, nrow = 2, ncol = 2,
                        dimnames = list(c("-1", "1"), c("-1", "1")))
  for (i in seq_len(length(sequence) - 1L)) {
    current <- as.character(sequence[i])
    next_sign <- as.character(sequence[i + 1])
    transitions[current, next_sign] <- transitions[current, next_sign] + 1
  }
  if (any(rowSums(transitions) == 0)) {
    stop("Markov fitting requires an observed transition from each return sign", call. = FALSE)
  }
  list("prob" = transitions / rowSums(transitions), "count" = transitions)
}

simulate_paths_markov <- function(m, increment, returns, distribution_jumps, interarrivals,
                                  distribution_time, time_fit = NULL, jump_fit = NULL,
                                  garch = NULL, markov_probs = NULL, keep_paths = TRUE,
                                  elapsed_since_jump = 0) {
  .hfda_check_path_inputs(m, increment, keep_paths, interarrivals)
  if (is.null(garch)) garch <- fit_interarrivals_garch(interarrivals)
  if (is.null(time_fit)) time_fit <- fit_innovations(garch$innovations, distribution_time)
  if (is.null(jump_fit)) jump_fit <- fit_jumps(returns, distribution_jumps)
  if (is.null(markov_probs)) {
    markov_probs <- calculate_transition_matrix(sign(returns$all_returns))
  }
  last_sign <- tail(sign(returns$all_returns), 1)
  prob <- markov_probs$prob
  if (!is.matrix(prob) || !identical(dim(prob), c(2L, 2L)) ||
      any(!is.finite(prob)) || any(prob < 0 | prob > 1) ||
      any(abs(rowSums(prob) - 1) > 1e-8) ||
      is.null(time_fit$par) || length(jump_fit$positive_probability) != 1L ||
      !is.finite(jump_fit$positive_probability) || jump_fit$positive_probability < 0 ||
      jump_fit$positive_probability > 1 || length(last_sign) != 1L ||
      !is.finite(last_sign) || !last_sign %in% c(-1, 1)) {
    stop("Invalid fitted Markov, arrival-time, or jump parameters", call. = FALSE)
  }
  first_sigma <- sqrt(garch$alpha0 + garch$alpha1 * garch$last_duration^2 +
                        garch$beta1 * garch$last_sigma^2)
  first_waits <- .hfda_conditional_waits(m, elapsed_since_jump, garch$innovations,
                                         distribution_time, time_fit$par, first_sigma)
  sim_paths <- if (keep_paths) vector("list", m) else NULL
  terminal_jumps <- numeric(m)
  for (i in seq_len(m)) {
    times <- simulate_garch(increment, garch$alpha0, garch$alpha1, garch$beta1,
                            garch$last_duration, garch$last_sigma, garch$innovations,
                            distribution_time, time_fit$par, first_waits[i],
                            elapsed_since_jump)$durations
    signs <- integer(length(times))
    if (length(signs)) {
      signs[1] <- rbinom(1, 1, prob[if (last_sign == 1) 2L else 1L, 2L])
      if (length(signs) > 1L) {
        for (j in 2:length(signs)) {
          p_positive <- if (signs[j - 1L] == 1L) prob[2, 2] else prob[1, 2]
          signs[j] <- rbinom(1, 1, p_positive)
        }
      }
    }
    jump <- .hfda_sign_jumps(signs, distribution_jumps, jump_fit)
    terminal_jumps[i] <- sum(jump)
    if (keep_paths) sim_paths[[i]] <- list("times" = times, "jump" = jump)
  }
  out <- list("paths" = sim_paths, "jump_fit" = jump_fit,
              "time_fit" = time_fit, "garch" = garch,
              "markov_probs" = markov_probs)
  if (!keep_paths) out$terminal_jumps <- terminal_jumps
  out
}

simulate_paths_iid <- function(m, increment, returns, distribution_jumps, interarrivals,
                               distribution_time, time_fit = NULL, jump_fit = NULL,
                               keep_paths = TRUE, elapsed_since_jump = 0) {
  .hfda_check_path_inputs(m, increment, keep_paths, interarrivals)
  if (is.null(time_fit)) {
    time_fit <- fit_innovations(interarrivals, distribution_time)
  }
  if (is.null(jump_fit)) {
    jump_fit <- fit_jumps(returns, distribution_jumps)
  }
  if (is.null(time_fit$par) || is.null(jump_fit$positive_probability) ||
      length(jump_fit$positive_probability) != 1L ||
      !is.finite(jump_fit$positive_probability) ||
      jump_fit$positive_probability < 0 || jump_fit$positive_probability > 1) {
    stop("Invalid fitted arrival-time or jump parameters", call. = FALSE)
  }

  first_waits <- .hfda_conditional_waits(m, elapsed_since_jump, interarrivals,
                                         distribution_time, time_fit$par, memoryless = TRUE)
  # Add rounded bootstrap durations as integer milliseconds so boundary events
  # stay at the horizon even when the path spans several batches.
  millisecond_clock <- distribution_time == "bootstrap" &&
    max(increment, interarrivals) < 2^52 / 1000 &&
    all(interarrivals == round(interarrivals * 1000) / 1000)
  clock_limit <- if (millisecond_clock) increment * 1000 else increment
  if (millisecond_clock && increment == round(clock_limit) / 1000) {
    clock_limit <- round(clock_limit)
  }
  if (millisecond_clock && !is.null(first_waits)) {
    elapsed_ms <- elapsed_since_jump * 1000
    first_ticks <- first_waits * 1000
    if (elapsed_since_jump == round(elapsed_ms) / 1000) {
      first_ticks <- round(first_ticks)
      first_waits <- first_ticks / 1000
    }
  }
  sim_paths <- if (keep_paths) vector("list", m) else NULL
  terminal_jumps <- numeric(m)
  for (i in seq_len(m)) {
    elapsed <- 0
    batches <- list()
    if (!is.null(first_waits)) {
      elapsed <- if (millisecond_clock) first_ticks[i] else first_waits[i]
      if (elapsed >= clock_limit) {
        if (keep_paths) sim_paths[[i]] <- list(times = numeric(), jump = numeric())
        next
      }
      batches[[1L]] <- first_waits[i]
    }
    repeat {
      durations <- simulate_innovations(500, interarrivals, distribution_time,
                                        time_fit$par)
      if (length(durations) != 500L || any(!is.finite(durations)) ||
          any(durations <= 0)) {
        stop("Simulated interarrival times must be positive and finite", call. = FALSE)
      }
      steps <- if (millisecond_clock) round(durations * 1000) else durations
      event_times <- elapsed + cumsum(steps)
      # A draw below the clock's resolution puts its event at the same time as the
      # previous one, which keeps the fitted distribution exact. Only a batch that
      # cannot move the clock at all is an error.
      if (event_times[length(event_times)] <= elapsed) {
        stop("Simulated interarrival times are too small to advance the clock", call. = FALSE)
      }
      within <- event_times < clock_limit
      batches[[length(batches) + 1L]] <- durations[within]
      if (!all(within)) break
      elapsed <- event_times[length(event_times)]
    }

    seq_times <- unlist(batches, use.names = FALSE)
    signs <- rbinom(length(seq_times), 1, jump_fit$positive_probability)
    jump <- .hfda_sign_jumps(signs, distribution_jumps, jump_fit)
    terminal_jumps[i] <- sum(jump)
    if (keep_paths) {
      sim_paths[[i]] <- list("times" = seq_times, "jump" = jump)
    }
  }
  out <- list("paths" = sim_paths, "jump_fit" = jump_fit, "time_fit" = time_fit)
  if (!keep_paths) out$terminal_jumps <- terminal_jumps
  out
}
