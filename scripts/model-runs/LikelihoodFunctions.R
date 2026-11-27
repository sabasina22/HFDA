.hfda_log_difference <- function(log_x, log_y) {
  log_x + log(-expm1(log_y - log_x))
}

# Log PMFs derived from the original modified-Levy research scripts.
.hfda_modified_levy_log_pmf <- function(x, distribution, par) {
  alpha <- par[1]
  common <- lgamma(x - alpha) - lgamma(x + 1)
  if (distribution == "M.L.DiscreteStable") {
    log_normalizer <- lgamma(1 - alpha) - log(alpha)
    return(common - log_normalizer)
  }
  if (distribution == "M.L.PoissonTweedie") {
    a <- par[2]
    log_difference <- alpha * log(a) +
      log(expm1(alpha * log1p(1 / a)))
    log_normalizer <- lgamma(1 - alpha) - log(alpha) + log_difference
    return(common - (x - alpha) * log1p(a) - log_normalizer)
  }
  beta <- par[2]
  if (distribution == "M.L.Pareto") {
    log_difference <- .hfda_log_difference(
      -log(beta - alpha), lbeta(alpha + 1, beta - alpha)
    )
    log_normalizer <- lgamma(1 - alpha) + log(beta) - log(alpha) +
      log_difference
    return(common + log(beta) - log(x + beta - alpha) - log_normalizer)
  }
  rho <- par[3]
  log_difference <- .hfda_log_difference(
    lbeta(rho, beta - alpha), lbeta(alpha + rho, beta - alpha)
  )
  log_normalizer <- lgamma(1 - alpha) - log(alpha) -
    lbeta(rho, beta) + log_difference
  common + lbeta(rho, beta + x - alpha) - lbeta(rho, beta) -
    log_normalizer
}

.hfda_optimize <- function(starts, lower, upper, objective, distribution) {
  attempts <- lapply(starts, function(start) {
    invalid_evaluations <- 0L
    finite_objective <- function(p) {
      value <- objective(p)
      if (length(value) != 1L || !is.finite(value)) {
        invalid_evaluations <<- invalid_evaluations + 1L
        return(1e50)
      }
      value
    }
    tryCatch({
      fit <- optim(start, finite_objective, method = "L-BFGS-B",
                   lower = lower, upper = upper)
      if (fit$convergence != 0 || !is.finite(fit$value) || fit$value >= 1e50 ||
          any(!is.finite(fit$par))) {
        stop("optimizer did not converge to a finite result")
      }
      list(fit = fit, error = NULL, invalid_evaluations = invalid_evaluations)
    }, error = function(e) {
      list(fit = NULL, error = conditionMessage(e),
           invalid_evaluations = invalid_evaluations)
    })
  })
  valid <- which(vapply(attempts, function(x) !is.null(x$fit), logical(1)))
  if (!length(valid)) {
    errors <- unique(vapply(attempts, function(x) x$error, character(1)))
    stop("Unable to fit ", distribution, ": ", paste(errors, collapse = "; "),
         call. = FALSE)
  }
  best <- valid[which.min(vapply(attempts[valid], function(x) x$fit$value,
                               numeric(1)))]
  fit <- attempts[[best]]$fit
  tolerance <- 1e-4 * pmax(1, upper - lower)
  boundary <- fit$par - lower <= tolerance | upper - fit$par <= tolerance
  if (any(boundary)) {
    warning(distribution, " fit is near an optimization boundary",
            call. = FALSE)
  }
  list(fit = fit, boundary = boundary,
       attempts = lapply(attempts, function(x) {
         if (is.null(x$fit)) {
           list(error = x$error, invalid_evaluations = x$invalid_evaluations)
         } else {
           list(value = x$fit$value, convergence = x$fit$convergence,
                invalid_evaluations = x$invalid_evaluations)
         }
       }))
}

Par_likelihood <- function(returndata, distribution, max_jump = NULL) {
  if (!is.numeric(returndata) || !length(returndata) ||
      any(!is.finite(returndata)) || any(returndata <= 0) ||
      any(returndata != floor(returndata)) ||
      any(returndata > .Machine$integer.max)) {
    stop("returndata must contain finite positive integers", call. = FALSE)
  }
  families <- c(DiscreteStable = "discrete-stable",
                DiscreteTruncatedStable = "discrete-truncated-stable",
                pRDTS = "discrete-pRDTS", PoissonTweedie = "poisson-tweedie",
                Exponential = "exp-tempering", BetaPrime = "beta-prime-tempering",
                Pareto = "Pareto-tempering")
  modified <- c("M.L.DiscreteStable", "M.L.PoissonTweedie",
                "M.L.BetaPrime", "M.L.Pareto")
  supported <- c("Proportions", names(families), modified,
                 "Poisson", "NegativeBinomial")
  if (!is.character(distribution) || length(distribution) != 1L ||
      is.na(distribution) || !distribution %in% supported) {
    stop("Unsupported jump distribution: ", paste(distribution, collapse = ", "),
         call. = FALSE)
  }
  if (!is.null(max_jump) &&
      (!is.numeric(max_jump) || length(max_jump) != 1L ||
       !is.finite(max_jump) || max_jump < 1 || max_jump != floor(max_jump) ||
       max_jump > .Machine$integer.max)) {
    stop("max_jump must be a positive integer", call. = FALSE)
  }
  if (distribution == "Proportions") {
    k <- max(returndata)
    proportions <- tabulate(returndata, nbins = k) / length(returndata)
    if (is.null(max_jump)) max_jump <- k
    dist <- numeric(max_jump)
    n <- min(k, max_jump)
    dist[seq_len(n)] <- proportions[seq_len(n)]
    return(list(dist = dist, parameters = proportions, value = NULL,
                convergence = NULL, boundary = NULL, attempts = NULL))
  }
  if (is.null(max_jump)) max_jump <- 50L
  x <- seq_len(max_jump)
  observed <- sort(unique(returndata))
  counts <- tabulate(match(returndata, observed), nbins = length(observed))

  if (distribution %in% names(families)) {
    tf <- unname(families[[distribution]])
    npar <- switch(distribution, DiscreteStable = 2L,
                   DiscreteTruncatedStable = 3L, pRDTS = 4L,
                   PoissonTweedie = 3L, Exponential = 3L,
                   BetaPrime = 4L, Pareto = 3L)
    alpha_lower <- if (distribution == "PoissonTweedie") 0.001 else 0.1
    alpha_upper <- if (distribution == "PoissonTweedie") 0.989999 else 0.949999
    constrained_beta <- distribution %in% c("BetaPrime", "Pareto")
    unpack <- function(p) {
      par <- c(p[1], exp(p[-1]))
      if (constrained_beta) par[3] <- par[1] + par[3]
      par
    }
    objective <- function(p) DTS::edts(unpack(p), smpl = returndata, tf = tf,
                                       zt = TRUE)
    lower <- c(alpha_lower, rep(log(0.0001), npar - 1L))
    upper <- c(alpha_upper, rep(log(1000), npar - 1L))
    starts <- lapply(c(0.25, 0.5, 0.75), function(alpha) {
      c(alpha, rep(0, npar - 1L))
    })
    probability <- function(par) {
      DTS::ddts(x, par[1], par[2], tp = par[-(1:2)], tf = tf, zt = TRUE)
    }
  } else if (distribution %in% modified) {
    npar <- switch(distribution, M.L.DiscreteStable = 1L,
                   M.L.PoissonTweedie = 2L, M.L.Pareto = 2L,
                   M.L.BetaPrime = 3L)
    constrained_beta <- distribution %in% c("M.L.BetaPrime", "M.L.Pareto")
    unpack <- function(p) {
      par <- c(p[1], exp(p[-1]))
      if (constrained_beta) par[2] <- par[1] + par[2]
      par
    }
    objective <- function(p) {
      -sum(counts * .hfda_modified_levy_log_pmf(observed, distribution, unpack(p)))
    }
    lower <- c(0.0001, rep(log(0.0001), npar - 1L))
    upper <- c(0.9999, rep(log(1000), npar - 1L))
    starts <- lapply(c(0.25, 0.5, 0.75), function(alpha) {
      c(alpha, rep(0, npar - 1L))
    })
    probability <- function(par) {
      exp(.hfda_modified_levy_log_pmf(x, distribution, par))
    }
  } else if (distribution == "Poisson") {
    unpack <- function(p) exp(p)
    objective <- function(p) {
      rate <- unpack(p)
      -sum(counts * (dpois(observed, rate, log = TRUE) -
                       log(-expm1(-rate))))
    }
    lower <- log(0.0001)
    upper <- log(1000)
    starts <- as.list(log(c(0.1, 1, min(999, max(0.01, mean(returndata))))))
    probability <- function(par) {
      exp(dpois(x, par, log = TRUE) - log(-expm1(-par)))
    }
  } else {
    unpack <- function(p) c(exp(p[1]), p[2])
    objective <- function(p) {
      par <- unpack(p)
      log_zero <- dnbinom(0, size = par[1], prob = par[2], log = TRUE)
      -sum(counts * (dnbinom(observed, size = par[1], prob = par[2], log = TRUE) -
                       log(-expm1(log_zero))))
    }
    lower <- c(log(0.0001), 0.0001)
    upper <- c(log(1000), 0.9999)
    starts <- lapply(c(0.2, 0.5, 0.8), function(prob) c(0, prob))
    probability <- function(par) {
      log_zero <- dnbinom(0, size = par[1], prob = par[2], log = TRUE)
      exp(dnbinom(x, size = par[1], prob = par[2], log = TRUE) -
            log(-expm1(log_zero)))
    }
  }

  result <- .hfda_optimize(starts, lower, upper, objective, distribution)
  par <- unpack(result$fit$par)
  dist <- probability(par)
  if (length(dist) != length(x) || any(!is.finite(dist)) ||
      any(dist < -1e-12) || any(dist > 1 + 1e-12)) {
    stop(distribution, " produced invalid fitted probabilities", call. = FALSE)
  }
  dist <- pmin(1, pmax(0, dist))
  list(dist = dist, parameters = par, value = result$fit$value,
       convergence = result$fit$convergence, boundary = result$boundary,
       attempts = result$attempts)
}
