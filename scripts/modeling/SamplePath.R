
library("SubTS")
library("fGarch")

# The jump fitter and the shared model lists live in LikelihoodFunctions.R.
if (!exists("Par_likelihood", mode = "function") || !exists(".hfda_dts_families")) {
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

fit_jumps <- function(returns, distribution){
  if (!length(returns$positive) || !length(returns$negative) ||
      any(!is.finite(returns$positive)) || any(!is.finite(returns$negative))) {
    stop("Jump fitting requires finite positive and negative returns")
  }
  if (distribution == "PoissonTweedie") .hfda_require_poisson_tweedie()
  pos <- Par_likelihood(returns$positive, distribution)
  neg <- Par_likelihood(-1 * returns$negative, distribution)
  positive_proportion <- returns$positive_proportion
  negative_proportion <- returns$negative_proportion
  p_s <- positive_proportion/(positive_proportion + negative_proportion)
  out <- list("positiveJumps" = pos, 
              "negativeJumps" = neg,
              "positiveProp" = p_s)
  return(out)
}
  


simulate_jumps <- function(n_pos, n_neg, distribution, positive_par, negative_par){
  if (length(n_pos) != 1L || length(n_neg) != 1L ||
      any(!is.finite(c(n_pos, n_neg))) || n_pos < 0 || n_neg < 0 ||
      n_pos != floor(n_pos) || n_neg != floor(n_neg)) {
    stop("Jump counts must be nonnegative integers")
  }
  truncated_quantile <- function(n, log_zero, quantile) {
    if (!is.finite(log_zero) || log_zero >= 0) {
      stop("Invalid zero-truncated jump distribution")
    }
    if (!n) return(numeric())
    log_tail <- log(runif(n)) + log(-expm1(log_zero))
    sample <- quantile(log_tail)
    if (length(sample) != n || any(!is.finite(sample)) || any(sample <= 0)) {
      stop("Zero-truncated jump sampler returned invalid values")
    }
    sample
  }
  if (!distribution %in% .hfda_simulated_jumps) {
    stop("Unsupported jump distribution: ", distribution)
  }
  if (distribution %in% names(.hfda_dts_families)) {
    if (distribution == "PoissonTweedie") .hfda_require_poisson_tweedie()
    tf <- .hfda_dts_families[[distribution]]
    # Parameters are (alpha, eta, tempering...), as returned by Par_likelihood().
    sampler <- function(n, par) {
      DTS::rdts(n, par[1], par[2], tp = par[-(1:2)], tf = tf, c = 1, zt = TRUE)
    }
  } else if (distribution == "Poisson") {
    sampler <- function(n, par) {
      if (length(par) < 1L || !is.finite(par[1]) || par[1] <= 0) {
        stop("Poisson rate must be positive and finite")
      }
      truncated_quantile(n, -par[1], function(p) {
        qpois(p, lambda = par[1], lower.tail = FALSE, log.p = TRUE)
      })
    }
  } else {
    sampler <- function(n, par) {
      if (length(par) < 2L || any(!is.finite(par[1:2])) ||
          par[1] <= 0 || par[2] <= 0 || par[2] >= 1) {
        stop("Negative-binomial size and probability are invalid")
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
.hfda_sign_jumps <- function(signs, distribution, jumps_par) {
  jump <- numeric(length(signs))
  if (!length(signs)) return(jump)
  n_positive <- sum(signs == 1)
  n_negative <- length(signs) - n_positive
  sampled <- simulate_jumps(n_positive, n_negative, distribution,
                            jumps_par$positiveJumps$parameters,
                            jumps_par$negativeJumps$parameters)
  if (length(sampled$positive_sample) != n_positive ||
      length(sampled$negative_sample) != n_negative ||
      any(!is.finite(sampled$positive_sample)) ||
      any(!is.finite(sampled$negative_sample))) {
    stop("Jump sampler returned invalid values")
  }
  jump[signs == 1] <- sampled$positive_sample
  jump[signs == 0] <- sampled$negative_sample
  jump
}

# Argument checks shared by samplePath_markov() and samplePath_iid().
.hfda_check_path_inputs <- function(m, increment, keep_paths, arrivalTimes) {
  if (length(m) != 1L || !is.finite(m) || m < 1 || m != floor(m) ||
      length(increment) != 1L || !is.finite(increment) || increment <= 0) {
    stop("m must be a positive integer and increment must be positive")
  }
  if (!is.logical(keep_paths) || length(keep_paths) != 1L || is.na(keep_paths)) {
    stop("keep_paths must be TRUE or FALSE")
  }
  if (!length(arrivalTimes) || any(!is.finite(arrivalTimes)) ||
      any(arrivalTimes <= 0)) {
    stop("arrivalTimes must contain positive finite values")
  }
}


fit_interarrivals_garch <- function(arrivalTimes){
  if (!length(arrivalTimes) || any(!is.finite(arrivalTimes)) ||
      any(arrivalTimes <= 0)) {
    stop("GARCH fitting requires positive finite interarrival times")
  }
  attempts <- list()
  for (algorithm in c("nlminb", "lbfgsb", "nlminb+nm", "lbfgsb+nm")) {
    result <- tryCatch({
      fitted.model <- garchFit(formula = ~garch(1,1), arrivalTimes,
                               include.mean = FALSE, trace = FALSE,
                               cond.dist = "QMLE", algorithm = algorithm)
      convergence <- fitted.model@fit$convergence
      if (length(convergence) != 1L || !is.finite(convergence) ||
          convergence != 0) {
        stop("optimizer did not converge: ",
             paste(fitted.model@fit$message, collapse = " "))
      }
      par <- fitted.model@fit$par[c("omega", "alpha1", "beta1")]
      value <- fitted.model@fit$value
      sigmas <- fitted.model@sigma.t
      res.stand <- residuals(fitted.model, standardize = TRUE)
      if (length(value) != 1L || !is.finite(value) ||
          length(par) != 3L || any(!is.finite(par)) ||
          par[1] <= 0 || any(par[2:3] < 0) ||
          length(sigmas) != length(arrivalTimes) ||
          any(!is.finite(sigmas)) || any(sigmas <= 0) ||
          length(res.stand) != length(arrivalTimes) ||
          any(!is.finite(res.stand)) || any(res.stand <= 0)) {
        stop("optimizer returned invalid GARCH parameters or residuals")
      }
      list("alpha0" = unname(par[1]), "alpha1" = unname(par[2]),
           "beta1" = unname(par[3]),
           "S_n" = tail(arrivalTimes, 1), "sigma_n" = tail(sigmas, 1),
           "res.stand" = res.stand, "convergence" = convergence,
           "message" = fitted.model@fit$message, "algorithm" = algorithm)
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

fit_innovations <- function(res.stand, distribution) {
  if (!length(res.stand) || any(!is.finite(res.stand)) || any(res.stand <= 0)) {
    stop("Arrival times must be positive and finite")
  }
  if (.hfda_is_bootstrap(distribution)) {
    return(list(par = 0, value = 0))
  }
  scale <- mean(res.stand)
  if (distribution == "exp") {
    rate <- 1 / scale
    return(list(par = rate, value = -sum(dexp(res.stand, rate, log = TRUE))))
  }
  if (!distribution %in% c("CTS", "gamma")) {
    stop("Unsupported arrival-time distribution: ", distribution)
  }

  # Estimate in units of the sample mean, then return parameters in the input units.
  x <- res.stand / scale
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
        stop("optimization did not converge to finite parameters")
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
    if (!any(result$boundary)) break
    start <- result$par
  }
  if (is.null(best)) {
    errors <- vapply(attempts, function(attempt) attempt$error, character(1))
    stop("Unable to fit the ", distribution, " arrival-time distribution: ",
         paste(unique(errors), collapse = "; "))
  }
  if (any(best$boundary)) {
    warning(distribution, " arrival-time fit is near an optimization boundary", call. = FALSE)
  }
  list(par = original_parameters(best$par),
       value = best$value + length(x) * log(scale), convergence = best$convergence,
       boundary = best$boundary, attempts = attempts)
}

simulate_innovations <- function(n, res.stand, distribution, parameters){
  if(.hfda_is_bootstrap(distribution)){
    return(res.stand[sample.int(length(res.stand), n, replace = TRUE)])
  }
  if(distribution == "CTS"){
    return(rSubCTS(as.double(n), alpha = parameters[1], c = parameters[2], ell = parameters[3]))
  }
  if(distribution == "exp"){
    return(rexp(n, rate = parameters[1]))
  }
  if(distribution == "gamma"){
    return(rgamma(n, shape = parameters[1], rate = parameters[2]))
  }
  stop("Unsupported arrival-time distribution: ", distribution)
}




.hfda_conditional_waits <- function(n, age, observations, distribution, parameters,
                                    scale = 1, memoryless = FALSE) {
  if (!is.numeric(age) || length(age) != 1L || !is.finite(age) || age < 0) {
    stop("elapsed_since_jump must be nonnegative and finite")
  }
  if (age == 0 || (memoryless && distribution == "exp")) return(NULL)
  if (!is.finite(scale) || scale <= 0) stop("Invalid first interarrival scale")

  if (.hfda_is_bootstrap(distribution)) {
    durations <- scale * observations
    if (any(!is.finite(durations) | durations <= 0)) {
      stop("Bootstrap durations must be positive and finite")
    }
    eligible <- durations[durations >= age]
    if (!length(eligible)) {
      stop("The elapsed time since the last jump exceeds the fitted bootstrap support")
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
        stop("Simulated CTS innovations must be positive and finite")
      }
      accepted <- head(batch[batch >= threshold], n - filled)
      residuals[filled + seq_along(accepted)] <- accepted - threshold
      filled <- filled + length(accepted)
      drawn <- drawn + batch_size
    }
    if (filled < n) stop("Unable to sample the conditional CTS tail at the elapsed time")
  } else {
    stop("Unsupported arrival-time distribution: ", distribution)
  }
  waits <- scale * residuals
  if (length(waits) != n || any(!is.finite(waits) | waits < 0)) {
    stop("Invalid conditional waiting time")
  }
  waits
}

simulate_garch <- function(increment, alpha0, alpha1, beta1, S_n, sigma_n, res.stand,
                           distribution, parameters, first_wait = NULL,
                           elapsed_since_jump = 0){
  if (length(increment) != 1L || !is.finite(increment) || increment <= 0 ||
      any(!is.finite(c(alpha0, alpha1, beta1, S_n, sigma_n))) ||
      alpha0 <= 0 || alpha1 < 0 || beta1 < 0 || S_n <= 0 || sigma_n <= 0) {
    stop("Invalid GARCH simulation parameters")
  }
  elapsed <- 0
  previous_duration <- S_n
  previous_sigma <- sigma_n
  batches <- list()
  if (!is.null(first_wait)) {
    if (first_wait >= increment) return(list(seq_Sn = numeric()))
    elapsed <- first_wait
    previous_duration <- elapsed_since_jump + first_wait
    previous_sigma <- sqrt(alpha0 + alpha1 * S_n^2 + beta1 * sigma_n^2)
    batches[[1L]] <- first_wait
  }
  correction <- 0
  repeat {
    innovations <- simulate_innovations(500, res.stand, distribution, parameters)
    if (length(innovations) != 500L || any(!is.finite(innovations)) ||
        any(innovations <= 0)) {
      stop("Simulated GARCH innovations must be positive and finite")
    }
    durations <- numeric(500L)
    for (j in seq_along(innovations)) {
      sigma <- sqrt(alpha0 + alpha1 * previous_duration^2 + beta1 * previous_sigma^2)
      duration <- sigma * innovations[j]
      adjusted <- duration - correction
      next_elapsed <- elapsed + adjusted
      if (!is.finite(duration) || duration <= 0 || next_elapsed <= elapsed) {
        stop("Simulated GARCH interarrival time cannot advance the clock")
      }
      if (next_elapsed >= increment) {
        batches[[length(batches) + 1L]] <- durations[seq_len(j - 1L)]
        return(list("seq_Sn" = unlist(batches, use.names = FALSE)))
      }
      durations[j] <- duration
      correction <- (next_elapsed - elapsed) - adjusted
      elapsed <- next_elapsed
      previous_duration <- duration
      previous_sigma <- sigma
    }
    batches[[length(batches) + 1L]] <- durations
  }
}  






samplePath <- function(m, increment, returns, distribution_jumps, arrivalTimes,
                       distribution_time, elapsed_since_jump = 0) {
  jumps_par <- fit_jumps(returns, distribution_jumps)
  # Identical transition rows reproduce IID signs with the GARCH arrival model.
  positive_prob <- jumps_par$positiveProp
  probs <- matrix(rep(c(1 - positive_prob, positive_prob), each = 2L), nrow = 2L)
  if (!length(returns$all_returns)) returns$all_returns <- returns$positive[1L]
  result <- samplePath_markov(
    m, increment, returns, distribution_jumps, arrivalTimes, distribution_time,
    jumps_par = jumps_par, markov_probs = list(prob = probs),
    elapsed_since_jump = elapsed_since_jump
  )
  result$Markov_probs <- NULL
  result
}

calculate_transition_matrix <- function(sequence) {
  if (length(sequence) < 2L || any(!is.finite(sequence)) ||
      any(!sequence %in% c(-1, 1))) {
    stop("Markov fitting requires at least two nonzero return signs")
  }
  transitions <- matrix(0, nrow = 2, ncol = 2,
                        dimnames = list(c("-1", "1"), c("-1", "1")))
  for (i in seq_len(length(sequence) - 1L)) {
    current <- as.character(sequence[i])
    next1 <- as.character(sequence[i + 1])
    transitions[current, next1] <- transitions[current, next1] + 1
  }
  if (any(rowSums(transitions) == 0)) {
    stop("Markov fitting requires an observed transition from each return sign")
  }
  transition_prob <- transitions / rowSums(transitions)
  return(list("prob" = transition_prob, 
              "count" = transitions))
}







samplePath_markov <- function(m, increment, returns, distribution_jumps, arrivalTimes,
                              distribution_time, times_par = NULL, jumps_par = NULL,
                              garch = NULL, markov_probs = NULL, keep_paths = TRUE,
                              elapsed_since_jump = 0){
  .hfda_check_path_inputs(m, increment, keep_paths, arrivalTimes)
  if (is.null(garch)) garch <- fit_interarrivals_garch(arrivalTimes)
  if (is.null(times_par)) times_par <- fit_innovations(garch$res.stand, distribution_time)
  if (is.null(jumps_par)) jumps_par <- fit_jumps(returns, distribution_jumps)
  if (is.null(markov_probs)) {
    markov_probs <- calculate_transition_matrix(sign(returns$all_returns))
  }
  last_sign <- tail(sign(returns$all_returns), 1)
  prob <- markov_probs$prob
  if (!is.matrix(prob) || !identical(dim(prob), c(2L, 2L)) ||
      any(!is.finite(prob)) || any(prob < 0 | prob > 1) ||
      any(abs(rowSums(prob) - 1) > 1e-8) ||
      is.null(times_par$par) || length(jumps_par$positiveProp) != 1L ||
      !is.finite(jumps_par$positiveProp) || jumps_par$positiveProp < 0 ||
      jumps_par$positiveProp > 1 || length(last_sign) != 1L ||
      !is.finite(last_sign) || !last_sign %in% c(-1, 1)) {
    stop("Invalid fitted Markov, arrival-time, or jump parameters")
  }
  first_sigma <- sqrt(garch$alpha0 + garch$alpha1 * garch$S_n^2 +
                        garch$beta1 * garch$sigma_n^2)
  first_waits <- .hfda_conditional_waits(m, elapsed_since_jump, garch$res.stand,
                                        distribution_time, times_par$par, first_sigma)
  sim_paths <- if (keep_paths) vector("list", m) else NULL
  terminal_jumps <- numeric(m)
  for (i in seq_len(m)) {
    times <- simulate_garch(increment, garch$alpha0, garch$alpha1, garch$beta1,
                            garch$S_n, garch$sigma_n, garch$res.stand,
                            distribution_time, times_par$par, first_waits[i],
                            elapsed_since_jump)$seq_Sn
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
    jump <- .hfda_sign_jumps(signs, distribution_jumps, jumps_par)
    terminal_jumps[i] <- sum(jump)
    if (keep_paths) sim_paths[[i]] <- list("times" = times, "jump" = jump)
  }
  outdata <- list("paths" = sim_paths, "jump_par" = jumps_par,
                  "innovations_fit" = times_par, "garch" = garch,
                  "Markov_probs" = markov_probs)
  if (!keep_paths) outdata$terminal_jumps <- terminal_jumps
  return(outdata)
}




















samplePath_iid <- function(m, increment, returns, distribution_jumps, arrivalTimes,
                           distribution_time, times_par = NULL, jumps_par = NULL,
                           keep_paths = TRUE, elapsed_since_jump = 0){
  .hfda_check_path_inputs(m, increment, keep_paths, arrivalTimes)
  if (is.null(times_par)) {
    times_par <- fit_innovations(arrivalTimes, distribution_time)
  }
  if (is.null(jumps_par)) {
    jumps_par <- fit_jumps(returns, distribution_jumps)
  }
  if (is.null(times_par$par) || is.null(jumps_par$positiveProp) ||
      length(jumps_par$positiveProp) != 1L ||
      !is.finite(jumps_par$positiveProp) ||
      jumps_par$positiveProp < 0 || jumps_par$positiveProp > 1) {
    stop("Invalid fitted arrival-time or jump parameters")
  }

  first_waits <- .hfda_conditional_waits(m, elapsed_since_jump, arrivalTimes,
                                        distribution_time, times_par$par, memoryless = TRUE)
  # Add rounded bootstrap durations as integer milliseconds so boundary events
  # stay at the horizon even when the path spans several batches.
  millisecond_clock <- .hfda_is_bootstrap(distribution_time) &&
    max(increment, arrivalTimes) < 2^52 / 1000 &&
    all(arrivalTimes == round(arrivalTimes * 1000) / 1000)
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
      durations <- simulate_innovations(500, arrivalTimes, distribution_time,
                                        times_par$par)
      if (length(durations) != 500L || any(!is.finite(durations)) ||
          any(durations <= 0)) {
        stop("Simulated interarrival times must be positive and finite")
      }
      steps <- if (millisecond_clock) round(durations * 1000) else durations
      event_times <- elapsed + cumsum(steps)
      if (event_times[1] <= elapsed || any(diff(event_times) <= 0)) {
        stop("Simulated interarrival times are too small to advance the clock")
      }
      within <- event_times < clock_limit
      batches[[length(batches) + 1L]] <- durations[within]
      if (!all(within)) break
      elapsed <- event_times[length(event_times)]
    }

    seq_times <- unlist(batches, use.names = FALSE)
    signs <- rbinom(length(seq_times), 1, jumps_par$positiveProp)
    jump <- .hfda_sign_jumps(signs, distribution_jumps, jumps_par)
    terminal_jumps[i] <- sum(jump)
    if (keep_paths) {
      sim_paths[[i]] <- list("times" = seq_times, "jump" = jump)
    }
  }
  outdata <- list("paths" = sim_paths, "jump_par" = jumps_par,
                  "innovations_fit" = times_par)
  if (!keep_paths) outdata$terminal_jumps <- terminal_jumps
  return(outdata)
}
  
  










