compare_garch <- function(interarrivals,
                          models = c("sGARCH(1,1)", "sGARCH(2,1)",
                                     "sGARCH(1,2)", "eGARCH(1,1)", "gjrGARCH(1,1)")) {
  specifications <- list(
    "sGARCH(1,1)" = list(model = "sGARCH", order = c(1L, 1L)),
    "sGARCH(2,1)" = list(model = "sGARCH", order = c(2L, 1L)),
    "sGARCH(1,2)" = list(model = "sGARCH", order = c(1L, 2L)),
    "eGARCH(1,1)" = list(model = "eGARCH", order = c(1L, 1L)),
    "gjrGARCH(1,1)" = list(model = "gjrGARCH", order = c(1L, 1L))
  )
  if (!is.numeric(interarrivals) || length(interarrivals) < 2L ||
      any(!is.finite(interarrivals)) || any(interarrivals <= 0) ||
      !is.character(models) || !length(models) || anyNA(models) ||
      anyDuplicated(models) || any(!models %in% names(specifications))) {
    stop("Provide positive finite interarrivals and supported unique GARCH models", call. = FALSE)
  }
  if (!requireNamespace("rugarch", quietly = TRUE)) {
    stop("compare_garch requires rugarch", call. = FALSE)
  }
  rows <- lapply(models, function(name) {
    config <- specifications[[name]]
    specification <- rugarch::ugarchspec(
      variance.model = list(model = config$model, garchOrder = config$order),
      mean.model = list(armaOrder = c(0, 0), include.mean = FALSE),
      distribution.model = "norm"
    )
    fit <- tryCatch(
      rugarch::ugarchfit(spec = specification, data = interarrivals, solver = "hybrid"),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      message <- conditionMessage(fit)
      warning("GARCH fit failed for ", name, ": ", message, call. = FALSE)
      return(data.frame(model = name, AIC = NA_real_, BIC = NA_real_,
                        convergence = NA_integer_, error = message))
    }
    convergence <- rugarch::convergence(fit)
    if (!is.numeric(convergence) || length(convergence) != 1L || !is.finite(convergence)) {
      stop("Invalid convergence status for ", name, call. = FALSE)
    }
    if (convergence != 0) {
      warning("GARCH fit did not converge for ", name, " (code ", convergence, ")",
              call. = FALSE)
      return(data.frame(model = name, AIC = NA_real_, BIC = NA_real_,
                        convergence = convergence, error = NA_character_))
    }
    criteria <- rugarch::infocriteria(fit)
    if (length(criteria) < 2L || any(!is.finite(criteria[1:2]))) {
      stop("Nonfinite information criteria for ", name, call. = FALSE)
    }
    data.frame(model = name, AIC = as.numeric(criteria[1]), BIC = as.numeric(criteria[2]),
               convergence = convergence, error = NA_character_)
  })
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  if (!any(!is.na(result$convergence) & result$convergence == 0)) {
    stop("No GARCH specification converged", call. = FALSE)
  }
  result
}

plot_jump_distribution <- function(jumps, fitted = list(), max_jump = max(jumps)) {
  if (!is.numeric(jumps) || !length(jumps) || any(!is.finite(jumps)) ||
      any(jumps <= 0 | jumps != floor(jumps)) ||
      !is.numeric(max_jump) || length(max_jump) != 1L || !is.finite(max_jump) ||
      max_jump < 1 || max_jump != floor(max_jump) || max_jump > .Machine$integer.max) {
    stop("jumps and max_jump must be positive integers", call. = FALSE)
  }
  if (!is.list(fitted) || (length(fitted) && (is.null(names(fitted)) ||
      anyNA(names(fitted)) || any(!nzchar(names(fitted))) || anyDuplicated(names(fitted)) ||
      "Empirical" %in% names(fitted)))) stop("fitted must be a uniquely named list", call. = FALSE)
  values <- tabulate(jumps[jumps <= max_jump], nbins = max_jump) / length(jumps)
  rows <- list(data.frame(jump = seq_len(max_jump), probability = values, model = "Empirical"))
  for (name in names(fitted)) {
    x <- fitted[[name]]
    if (!is.numeric(x) || length(x) < max_jump || any(!is.finite(x)) ||
        any(x < 0 | x > 1)) stop("Invalid fitted probabilities for ", name, call. = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(jump = seq_len(max_jump),
                                             probability = x[seq_len(max_jump)], model = name)
  }
  ggplot2::ggplot(do.call(rbind, rows),
                  ggplot2::aes(x = jump, y = probability, colour = model, shape = model)) +
    ggplot2::geom_point() + ggplot2::labs(x = "Jump magnitude", y = "Probability",
                                         colour = NULL, shape = NULL) +
    ggplot2::theme_bw()
}

plot_density_fits <- function(observations, fitted) {
  if (!is.numeric(observations) || length(observations) < 2L ||
      any(!is.finite(observations)) || !is.finite(stats::sd(observations)) ||
      stats::sd(observations) == 0 ||
      !is.data.frame(fitted) || !nrow(fitted) ||
      !all(c("x", "density", "model") %in% names(fitted)) ||
      !is.numeric(fitted$x) || !is.numeric(fitted$density) ||
      any(!is.finite(fitted$x)) || any(!is.finite(fitted$density)) ||
      any(fitted$density < 0) ||
      !(is.character(fitted$model) || is.factor(fitted$model)) ||
      anyNA(fitted$model) || any(!nzchar(as.character(fitted$model)))) {
    stop("Provide finite, nonconstant observations and fitted x, density, and model columns",
         call. = FALSE)
  }
  ggplot2::ggplot() +
    ggplot2::geom_density(data = data.frame(value = observations),
                          ggplot2::aes(x = value), colour = "black") +
    ggplot2::geom_line(data = fitted,
                       ggplot2::aes(x = x, y = density, colour = model)) +
    ggplot2::labs(x = "Value", y = "Density", colour = NULL) +
    ggplot2::theme_bw()
}

plot_normal_qq <- function(observations) {
  if (!is.numeric(observations) || length(observations) < 2L ||
      any(!is.finite(observations))) stop("Provide at least two finite observations", call. = FALSE)
  ggplot2::ggplot(data.frame(value = observations), ggplot2::aes(sample = value)) +
    ggplot2::stat_qq() + ggplot2::stat_qq_line() +
    ggplot2::labs(x = "Normal quantiles", y = "Observed quantiles") +
    ggplot2::theme_bw()
}
