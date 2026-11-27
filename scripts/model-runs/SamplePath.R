
library("SubTS")
library("fGarch")


  
fit_jumps <- function(returns, distribution){
  if (!length(returns$positive) || !length(returns$negative) ||
      any(!is.finite(returns$positive)) || any(!is.finite(returns$negative))) {
    stop("Jump fitting requires finite positive and negative returns")
  }
  if (!exists("Par_likelihood", mode = "function", inherits = TRUE)) {
    source("LikelihoodFunctions.R", local = TRUE)
  }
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
  c_q <- 1
  if(distribution == "DiscreteStable"){
    positive_sample <- DTS::rdts(n_pos, positive_par[1], positive_par[2],
                                 tf = "discrete-stable", c = c_q, zt = TRUE)
    
    negative_sample <- DTS::rdts(n_neg, negative_par[1], negative_par[2],
                                 tf = "discrete-stable", c = c_q, zt = TRUE)
    negative_sample <- -1 * negative_sample
  }
  if(distribution == "PoissonTweedie"){
    positive_sample <- DTS::rdts(n_pos, positive_par[1], positive_par[2],
                                 tp = positive_par[3], tf = "poisson-tweedie",
                                 c = c_q, zt = TRUE)
    
    negative_sample <- DTS::rdts(n_neg, negative_par[1], negative_par[2],
                                 tp = negative_par[3], tf = "poisson-tweedie",
                                 c = c_q, zt = TRUE)
    negative_sample <- -1 * negative_sample
  }
  if(distribution == "Pareto"){
    positive_sample <- DTS::rdts(n_pos, positive_par[1], positive_par[2],
                                 tp = positive_par[3], tf = "Pareto-tempering",
                                 c = c_q, zt = TRUE)
    
    negative_sample <- DTS::rdts(n_neg, negative_par[1], negative_par[2],
                                 tp = negative_par[3], tf = "Pareto-tempering",
                                 c = c_q, zt = TRUE)
    negative_sample <- -1 * negative_sample
  }
  if(distribution == "Poisson"){
    poisson_sample <- function(n, par) {
      if (length(par) < 1L || !is.finite(par[1]) || par[1] <= 0) {
        stop("Poisson rate must be positive and finite")
      }
      truncated_quantile(n, -par[1], function(p) {
        qpois(p, lambda = par[1], lower.tail = FALSE, log.p = TRUE)
      })
    }
    positive_sample <- poisson_sample(n_pos, positive_par)
    negative_sample <- -poisson_sample(n_neg, negative_par)
  }
  
  
  if(distribution == "NegativeBinomial"){
    nbinom_sample <- function(n, par) {
      if (length(par) < 2L || any(!is.finite(par[1:2])) ||
          par[1] <= 0 || par[2] <= 0 || par[2] >= 1) {
        stop("Negative-binomial size and probability are invalid")
      }
      log_zero <- dnbinom(0, size = par[1], prob = par[2], log = TRUE)
      truncated_quantile(n, log_zero, function(p) {
        qnbinom(p, size = par[1], prob = par[2], lower.tail = FALSE, log.p = TRUE)
      })
    }
    positive_sample <- nbinom_sample(n_pos, positive_par)
    negative_sample <- -nbinom_sample(n_neg, negative_par)
  }
  
  
  if (!exists("positive_sample", inherits = FALSE) ||
      !exists("negative_sample", inherits = FALSE)) {
    stop("Unsupported jump distribution: ", distribution)
  }
  out <- list("positive_sample" = positive_sample, 
              "negative_sample" = negative_sample)
  return(out)
}


# bernouli <- function(n, positiveProp){
#   return(rbinom(n, 1, positiveProp))
# }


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

fit_innovations <- function(res.stand, distribution){
  if (!length(res.stand) || any(!is.finite(res.stand)) || any(res.stand <= 0)) {
    stop("Arrival times must be positive and finite")
  }
  lowBounds <-rev(c(2 ,1, 0.1, 0.01))
  upBounds <- rev(c(10, 100, 1000))
  if(distribution %in% c("bootsrap", "bootstrap")){
    out <- list("par" = 0, 
                "value" = 0)
    return(out)
  }
  if(distribution == "CTS"){
    loglikelihood_CTS <- function(c){
      return(-1 * (sum(log(dSubCTS(res.stand, alpha = c[1],  c = c[2], ell = c[3])))))
    }
    found_result <- FALSE
    errors <- character()
    for (low in lowBounds) {
      if (found_result) break  
      for (up in upBounds) {
        result <- tryCatch({
          CTS_res <- optim(c(0.1, 2, 1), loglikelihood_CTS, lower = c(low, low, low), upper = c(0.99, up, up), method = "L-BFGS-B")
          if (CTS_res$convergence != 0 || !is.finite(CTS_res$value)) {
            stop("CTS optimization did not converge")
          }
          CTS_res_value <- CTS_res$value
          CTS_res_par <- CTS_res$par
          
        }, error = function(e) {
          errors <<- c(errors, conditionMessage(e))
          NULL
        })
        if (!is.null(result)) {
          found_result <- TRUE
          break
        }
      }
    }
    if (!found_result) {
      stop("Unable to fit the CTS arrival-time distribution: ",
           paste(unique(errors), collapse = "; "))
    }
    out <- list("par" = CTS_res_par, 
                "value" = CTS_res_value)
    return(out)
  }
  if(distribution == "exp"){
    out <- list("par" = 1/mean(res.stand),
                "value" = (-1 * ( length(res.stand) * log(1/mean(res.stand)) - (1/mean(res.stand)) * sum(res.stand))))
    return(out)
  }
  
  if(distribution == "gamma"){
    loglikelihood_dgamma <- function(c){
      return(-sum(dgamma(res.stand, shape = c[1], rate = c[2], log = TRUE)))
    } 
    found_result <- FALSE
    errors <- character()
    for (low in lowBounds) {
      if (found_result) break  
      for (up in upBounds) {
        result <- tryCatch({
          gamma_res <- optim(c(1, 1), loglikelihood_dgamma, lower = c(low, low), upper = c(up, up), method = "L-BFGS-B")
          if (gamma_res$convergence != 0 || !is.finite(gamma_res$value)) {
            stop("Gamma optimization did not converge")
          }
          
          gamma_res_value <- gamma_res$value
          gamma_res_par <- gamma_res$par
          
        }, error = function(e) {
          errors <<- c(errors, conditionMessage(e))
          NULL
        })
        if (!is.null(result)) {
          found_result <- TRUE
          break
        }
      }
    }
    if (!found_result) {
      stop("Unable to fit the gamma arrival-time distribution: ",
           paste(unique(errors), collapse = "; "))
    }
    out <- list("par" = gamma_res_par, 
                "value" = gamma_res_value)
    return(out)
  }
  stop("Unsupported arrival-time distribution: ", distribution)
}



simulate_innovations <- function(n, res.stand, distribution, parameters){
  if(distribution %in% c("bootsrap", "bootstrap")){
    return(res.stand[sample.int(length(res.stand), n, replace = TRUE)])
  }
  if(distribution == "CTS"){
    return(rSubCTS(n, alpha = parameters[1], c = parameters[2], ell = parameters[3]))
  }
  if(distribution == "exp"){
    return(rexp(n, rate = parameters[1]))
  }
  if(distribution == "gamma"){
    return(rgamma(n, shape = parameters[1], rate = parameters[2]))
  }
  stop("Unsupported arrival-time distribution: ", distribution)
}




simulate_garch <- function(increment, alpha0, alpha1, beta1, S_n, sigma_n, res.stand, distribution, parameters){
  if (length(increment) != 1L || !is.finite(increment) || increment <= 0 ||
      any(!is.finite(c(alpha0, alpha1, beta1, S_n, sigma_n))) ||
      alpha0 <= 0 || alpha1 < 0 || beta1 < 0 || S_n <= 0 || sigma_n <= 0) {
    stop("Invalid GARCH simulation parameters")
  }
  elapsed <- 0
  previous_duration <- S_n
  previous_sigma <- sigma_n
  batches <- list()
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
      if (!is.finite(duration) || duration <= 0 || elapsed + duration <= elapsed) {
        stop("Simulated GARCH interarrival time cannot advance the clock")
      }
      if (elapsed + duration >= increment) {
        batches[[length(batches) + 1L]] <- durations[seq_len(j - 1L)]
        return(list("seq_Sn" = unlist(batches, use.names = FALSE)))
      }
      durations[j] <- duration
      elapsed <- elapsed + duration
      previous_duration <- duration
      previous_sigma <- sigma
    }
    batches[[length(batches) + 1L]] <- durations
  }
}  






samplePath <- function(m, increment, returns, distribution_jumps, arrivalTimes, distribution_time){
  sim_paths <- list()
  garch <- fit_interarrivals_garch(arrivalTimes)
  innovations_fit <- fit_innovations(garch$res.stand, distribution_time)
  jumps_par <- fit_jumps(returns, distribution_jumps)
  for(i in 1:m){
    repeat{
      times <- simulate_garch(increment, garch$alpha0, garch$alpha1, garch$beta1, garch$S_n, garch$sigma_n, garch$res.stand, distribution_time, innovations_fit$par)
                        #simulate_innovations(1500, garch$res.stand, distribution_time, innovations_fit$par))
      bernouli <- rbinom(length(times$seq_Sn), 1, jumps_par$positiveProp) 
      jump <- rep(NA, length(times$seq_Sn))
      n_positive <- sum(bernouli == 1)
      n_negative <- sum(bernouli == 0)
      if(n_positive > 0 || n_negative > 0){
        break
      }
    }
    if(n_positive == 0){
      sample_jumps <- simulate_jumps(10, n_negative, distribution_jumps, jumps_par$positiveJumps$parameters, jumps_par$negativeJumps$parameters)
      #jump[bernouli == 1] <- sample_jumps$positive_sample
      jump[bernouli == 0] <- sample_jumps$negative_sample
    }
    else if(n_negative == 0){
      sample_jumps <- simulate_jumps(n_positive, 10, distribution_jumps, jumps_par$positiveJumps$parameters, jumps_par$negativeJumps$parameters)
      jump[bernouli == 1] <- sample_jumps$positive_sample
      #jump[bernouli == 0] <- sample_jumps$negative_sample
    }
    else{
      sample_jumps <- simulate_jumps(n_positive, n_negative, distribution_jumps, jumps_par$positiveJumps$parameters, jumps_par$negativeJumps$parameters)
      jump[bernouli == 1] <- sample_jumps$positive_sample
      jump[bernouli == 0] <- sample_jumps$negative_sample
    }
    sim_paths[[i]] <- list("times" = times$seq_Sn, 
                       "jump" = jump)
    }
  outdata <- list("paths" = sim_paths,
                  "jump_par" = jumps_par,
                  "innovations_fit" = innovations_fit, 
                  "garch" = garch) 
  return(outdata)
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
                              garch = NULL, markov_probs = NULL, keep_paths = TRUE){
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
  sim_paths <- if (keep_paths) vector("list", m) else NULL
  terminal_jumps <- numeric(m)
  for (i in seq_len(m)) {
    times <- simulate_garch(increment, garch$alpha0, garch$alpha1, garch$beta1,
                            garch$S_n, garch$sigma_n, garch$res.stand,
                            distribution_time, times_par$par)$seq_Sn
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
    n_positive <- sum(signs == 1L)
    n_negative <- length(signs) - n_positive
    jump <- numeric(length(signs))
    if (length(signs)) {
      sampled <- simulate_jumps(n_positive, n_negative, distribution_jumps,
                                jumps_par$positiveJumps$parameters,
                                jumps_par$negativeJumps$parameters)
      if (length(sampled$positive_sample) != n_positive ||
          length(sampled$negative_sample) != n_negative ||
          any(!is.finite(sampled$positive_sample)) ||
          any(!is.finite(sampled$negative_sample))) {
        stop("Jump sampler returned invalid values")
      }
      jump[signs == 1L] <- sampled$positive_sample
      jump[signs == 0L] <- sampled$negative_sample
    }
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
                           keep_paths = TRUE){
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

  sim_paths <- if (keep_paths) vector("list", m) else NULL
  terminal_jumps <- numeric(m)
  for (i in seq_len(m)) {
    elapsed <- 0
    batches <- list()
    repeat {
      durations <- simulate_innovations(500, arrivalTimes, distribution_time,
                                        times_par$par)
      if (length(durations) != 500L || any(!is.finite(durations)) ||
          any(durations <= 0)) {
        stop("Simulated interarrival times must be positive and finite")
      }
      event_times <- elapsed + cumsum(durations)
      if (event_times[1] <= elapsed || any(diff(event_times) <= 0)) {
        stop("Simulated interarrival times are too small to advance the clock")
      }
      within <- event_times < increment
      batches[[length(batches) + 1L]] <- durations[within]
      if (!all(within)) break
      elapsed <- event_times[length(event_times)]
    }

    seq_times <- unlist(batches, use.names = FALSE)
    signs <- rbinom(length(seq_times), 1, jumps_par$positiveProp)
    n_positive <- sum(signs == 1)
    n_negative <- length(signs) - n_positive
    jump <- numeric(length(signs))
    if (length(signs)) {
      sampled <- simulate_jumps(n_positive, n_negative, distribution_jumps,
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
    }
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
  
  










