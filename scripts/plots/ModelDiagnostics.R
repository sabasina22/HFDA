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
