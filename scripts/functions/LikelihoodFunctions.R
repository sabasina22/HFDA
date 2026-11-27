source('DTS.R')
library("MASS")

Par_likelihood <- function(returndata, distribution){
  
  lowBounds <- rev(c(0.2, 0.1, 0.001, 0.00001, 0.00000001))
  upBounds <- rev(c(1, 10, 100, 1000, 10000,10000000,10000000000)) #c(Inf, 10000, 1000, 100, 10, 1)
  
  k=max(returndata)
  
  initial.alpha <- 0.8
  
  
  if(distribution == "Proportions"){
    
    e_pro <- rep(NA, k)
    for(i in 1:k) { 
      e_pro[i] <- length(which(returndata == i)) / length(returndata)
    }
    out <- list("dist" = e_pro,
                "parameters" = e_pro)
    return(out)
  }
  #----------------------------------------------------------------------------- 
  #Discrete Stable
  else if(distribution == "DiscreteStable"){
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par_fit <- optim(c(initial.alpha, 1), logLik_Tzt_DiscreteStable, sample = returndata,  
                       lower = c(0.1, 0.005), upper = c(0.95, up), 
                       method = "L-BFGS-B")
          
          par_fit_value <- par_fit$value
          par_fit_par <- par_fit$par
          
        }, error = function(e) {
          cat("DiscreteStable:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        })
        
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("DiscreteStable:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
    #zt_theo <- dztDTS_DiscreteStable(1:50, par_fit_par[1], par_fit_par[2])
    out <- list(#"dist" = zt_theo,
                "parameters" = par_fit_par,
                "value" = par_fit_value)
    return(out)
  }
  #----------------------------------------------------------------------------- 
  #Discrete Truncated Stable
  else if(distribution == "DiscreteTruncatedStable"){
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par <- optim(c(initial.alpha,1, 1), logLik_zt_DiscreteTruncatedStable, sample = returndata,  
                       lower = c(low, low, low), upper = c(0.97, Inf, Inf), 
                       method = "L-BFGS-B")$par
        }, error = function(e) {
          cat("DiscreteTruncatedStable:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        })
        
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("DiscreteTruncatedStable:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
    zt_theo <- dztDTS_DiscreteTruncatedStable(1:50, par[1], par[2], par[3])
    out <- list("dist" = zt_theo,
                "parameters" = par)
    return(out)
  }
  
  #-----------------------------------------------------------------------------
  #pRDTS
  else if(distribution == "pRDTS"){
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par <- optim(c(initial.alpha,1,3, 1), logLik_zt_pRDTS, sample = returndata,  
                       lower = c(low, low, low, low), upper = c(0.97, Inf, Inf, Inf), 
                       method = "L-BFGS-B")$par
        }, error = function(e) {
          cat("pRDTS:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        })
        
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("pRDTS:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
    zt_theo <- dztDTS_pRDTS(1:50, par[1], par[2], par[3], par[4])
    out <- list("dist" = zt_theo,
                "parameters" = par)
    return(out)
  }
  
  #-----------------------------------------------------------------------------
  #Poisson-Tweedie
  else if(distribution == "PoissonTweedie"){
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par_fit <- optim(c(initial.alpha, 1, 2), logLik_zt_PoissonTweedie, sample = returndata,
                                      lower = c(low, 0.0001, low),    upper = c(0.97, up, up), 
                                      method = "L-BFGS-B")
          par_fit_value <- par_fit$value
          par_fit_par <- par_fit$par
          
          
        }, error = function(e) {
          cat("Poisson Tweedie:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
        })
        if (!is.null(result)) {
          found_result <- TRUE
          cat("Poisson Tweedie:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break
        }
      }
    }
    #zt_theo <- dztDTS_PoissonTweedie(1:50, par_fit_par[1], par_fit_par[2], par_fit_par[3])
    out <- list(#"dist" = zt_theo,
                "parameters" = par_fit_par,
                "value" = par_fit_value)
    return(out)
  }
  
  #-----------------------------------------------------------------------------
  #Exponential Tempering 
  else if(distribution == "Exponential"){
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par <- optim(c(initial.alpha,1, 1), logLik_zt_Exponential, sample = returndata,  
                       lower = c(low, low, low), upper = c(0.999999, Inf, up), 
                       method = "L-BFGS-B")$par
        }, error = function(e) {
          cat("Exponential:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        })
        
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("Exponential:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
    zt_theo <- dztDTS_Exponential(1:50, par[1], par[2], par[3])
    out <- list("dist" = zt_theo,
                "parameters" = par)
    return(out)
  }
  
  #-----------------------------------------------------------------------------  
  #beta_Prime Tempering
  else if(distribution == "BetaPrime"){
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par <- optim(c(initial.alpha, 1, 1, 1), logLik_zt_BetaPrime, sample = returndata,  
                                 lower = c(low, low, low, low), upper = c(0.99999, Inf, Inf, Inf), 
                                 method = "L-BFGS-B")$par
        }, error = function(e) {
          cat("BetaPrime:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
        })
        if (!is.null(result)) {
          found_result <- TRUE
          cat("BetaPrime:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  
        }
      }
    }
    
    zt_theo <- dztDTS_BetaPrime(1:50, par[1], par[2], par[3], par[4])
    out <- list("dist" = zt_theo,
                "parameters" = par)
    return(out)
  }
  
  #-----------------------------------------------------------------------------
  #Pareto
  else if(distribution == "Pareto"){
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par_fit <- optim(c(initial.alpha, 1, 2), logLik_Tzt_Pareto, sample = returndata, 
                              lower = c(0.1, low, low), upper = c(0.95, up, up), 
                              method = "L-BFGS-B")
          par_fit_value <- par_fit$value
          par_fit_par <- par_fit$par
          
        }, error = function(e) {
          cat("Pareto:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        })
        
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("Pareto:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
    
    #par_pareto <- optim(c(0.1,0.5,1), logLikelihood_Pareto, lower = c(0.00001, 0.00001, 0.00001), upper = c(0.99999, Inf, Inf), method = "L-BFGS-B")$par
    
    #zt_theo <- dztDTS_Pareto(1:50, par_fit_par[1], par_fit_par[2], par_fit_par[3])
    
    out <- list(#"dist" = zt_theo,
                "parameters" = par_fit_par,
                "value" = par_fit_value)
    return(out)
  }
  
  

  #-----------------------------------------------------------------------------
  #----------------------------------------------------------------------------- 
  # modified Levy of Poisson Tweedie
  
  else if(distribution == "M.L.PoissonTweedie"){
    
    logLikelihood_ML_poissonTweedie = function(c){ 
      
      if (c[1] >= 0.9999 || c[1] < 0.00001)
      {
        return(100000000000)
      }
      else
      {
        theo_ML_poissonTweedie = ML_PoissonTweedie(c[1], c[2], k)
        
        numbers = rep(0, k)
        for (i in 1:k){
          numbers[i] = length(which(returndata == i))
        }
        
        return(-(sum(numbers[1:50] * log(theo_ML_poissonTweedie[1:k]))))
      }
    }
    
    source('Modified Levy Measure of DTS/Levy of Poisson Tweedie/LevyOfPoissonTweedie.r')
    
    
    
    
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par_M_poissonTweedie <- optim(c(0.00001,1), logLikelihood_ML_poissonTweedie, 
                                        lower = c(low, low), upper = c(0.9999, Inf), 
                                        method = "L-BFGS-B")$par
        }, error = function(e) {
          cat("ML_poissonTweedie", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        })
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("ML_poissonTweedie", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
    
    theo_pro_ML_PoissonTweedie <- ML_PoissonTweedie(par_M_poissonTweedie[1], par_M_poissonTweedie[2], 50)
    
    out <- list("dist" = theo_pro_ML_PoissonTweedie,
                "parameters" = par_M_poissonTweedie)
    return(out)
  }
  
  #----------------------------------------------------------------------------- 
  # modified Levy of Beta Prime
  
  else if(distribution == "M.L.BetaPrime"){
    
    logLikelihood_ML_betaPrime = function(c){ # alpha0, beta0, rho0){
      
      if (c[1] >= 0.9999 || c[1] < 0.0001) 
      {
        return(100000000000)
      }
      else if (c[2] <= c[1]){
        return(100000000000)
      }
      else
      {
        theo_ML_BetaPrime = ML_BetaPrime(c[1], c[2], c[3],50)
        
        numbers = rep(0, k)
        for (i in 1:k){
          numbers[i] = length(which(returndata == i))
        }
        
        return(-(sum(numbers[1:k] * log(theo_ML_BetaPrime[1:k]))))
      }
    }
    
    source('Modified Levy Measure of DTS/Levy of Beta Prime/LevyOfBetaPrime.r')
    
    
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par_M_betaPrime <- optim(c(0.001,.1, 1), logLikelihood_ML_betaPrime, 
                                   lower = c(low, low, low),    upper = c(0.9999, Inf, Inf), 
                                   method = "L-BFGS-B")$par
        }, error = function(e) {
          cat("M.L.BetaPrime", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        }
        )
        
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("M.L.BetaPrime", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
    
    #par_M_betaPrime <- optim(c(0.1,.5, 1), logLikelihood_ML_betaPrime, lower = c(0.0001, 0.0001, 0.0001),    upper = c(0.9999, Inf, Inf), method = "L-BFGS-B")$par
    
    theo_pro_ML_BetaPrime <- ML_BetaPrime(par_M_betaPrime[1], par_M_betaPrime[2], par_M_betaPrime[3], 100)
    
    out <- list("dist" = theo_pro_ML_BetaPrime,
                "parameters" = par_M_betaPrime)
    return(out)
  }
  
  
  #----------------------------------------------------------------------------- 
  # modified Levy of Pareto
  else if(distribution == "M.L.Pareto"){
    
    logLikelihood_ML_pareto = function(c){ 
      
      if (c[1] >= 0.99999 || c[1] < 0.00001){
        return(100000000000)
      }
      else if (c[2] <= c[1]){
        return(100000000000)
      }
      else
      {
        theo_ML_pareto = ML_Pareto(c[1], c[2], k)
        
        numbers = rep(0, k)
        for (i in 1:k){
          numbers[i] = length(which(returndata == i))
        }
        
        return(-(sum(numbers[1:k] * log(theo_ML_pareto[1:k]))))
      }
    }
    
  
    source('Modified Levy Measure of DTS/Levy of Pareto/LevyOfPareto.r')
  
  
  
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par_M_pareto <- optim(c(0.1,1), logLikelihood_ML_pareto, 
                                lower = c(0.00001, 0.00001),    upper = c(0.99999, Inf), 
                                method = "L-BFGS-B")$par
        }, error = function(e) {
          cat("ML.Pareto:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        })
        
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("ML.Pareto:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
  
  
  theo_pro_ML_Pareto <- ML_Pareto(par_M_pareto[1], par_M_pareto[2], 50)
  
  out <- list("dist" = theo_pro_ML_Pareto,
              "parameters" = par_M_pareto)
  return(out)
  }
  
  
  #-------------------------------------------------------------------------------
  # modified Levy of Discrete Stable
  else if(distribution == "M.L.DiscreteStable"){
    
    logLikelihood_ML_DiscreteStable = function(c){
      
      if (c >= 0.99999 || c < 0.00001)
      {
        return(100000000000)
      }
      else
      {
        theo_ML_discreteStable = ML_discreteStable(c, k)
        
        numbers = rep(0, k)
        for (i in 1:k){
          numbers[i] = length(which(returndata == i))
        }
        
        return(-(sum(numbers[1:k] * log(theo_ML_discreteStable[1:k]))))
      }
    }
    source('Modified Levy Measure of DTS/Levy of Discrete Stable/LevyOfDiscreteStable.r')
    
    
    
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par_M_stable <- optim(c(0.1), logLikelihood_ML_DiscreteStable,
                                lower = c(low),    upper = c(up), 
                                method = "L-BFGS-B")$par
        }, error = function(e) {
          cat("M.L.DiscreteStable", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        })
        
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("M.L.DiscreteStable", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
    
    
    theo_pro_ML_discrete <- ML_discreteStable(par_M_stable, 50)
    
    out <- list("dist" = theo_pro_ML_discrete,
                "parameters" = par_M_stable)
    return(out)
  }
  
  #-------------------------------------------------------------------------------
  # Poisson
  else if(distribution == "Poisson"){
    
    
    poisson_log_likelihood = function(sample, c){ 
      
      k <- max(sample)

      {
        theo = dpois(0:k, c)
        
        counts = rep(0, k+1)
        for (i in 1:(k+1)){
          counts[i] = sum(sample == i-1)
        }
        return(-(sum(counts[2:(k+1)] * log(theo[2:(k+1)])) - length(sample) * log(1 - theo[1])))
      } 
    } 
    
    
    
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par_fit <- optim(c(runif(1, 1, 10)), poisson_log_likelihood, sample = returndata,  
                       lower = c(low), upper = c(up), 
                       method = "L-BFGS-B")
          par_fit_value <- par_fit$value
          par_fit_par <- par_fit$par
        }, error = function(e) {
          cat("Poisson:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        })
        
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("Poisson:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
    
    
    #poisson_theo <- dpois(1:50, par_fit_par)/(1-dpois(0, par_fit_par))
    
    out <- list(#"dist" = poisson_theo,
                "parameters" = par_fit_par,
                "value" = par_fit_value)
    return(out)
  }
  
  
  #-------------------------------------------------------------------------------
  # Negative Binomial

  
  
  
  else if(distribution == "NegativeBinomial"){
    
    
    nbinom_neg_log_likelihood = function(sample, c){ 
      
      k <- max(sample)
      if (c[2] >= 0.95 || c[2] < 0.05) 
      {
        return(100000000000)
      } 
      else 
      {
        theo = dnbinom(0:k, size = c[1], prob = c[2])
        
        counts = rep(0, k+1)
        for (i in 1:(k+1)){
          counts[i] = sum(sample == i-1)
        }
        return(-(sum(counts[2:(k+1)] * log(theo[2:(k+1)])) - length(sample) * log(1 - theo[1])))
      } 
    } 
    
    
    
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  # Break out of the outer loop if result found
      for (up in upBounds) {
        result <- tryCatch({
          par_fit <- optim(c(1,0.5), nbinom_neg_log_likelihood, sample = returndata,  
                       lower = c(0.05, 0.05), upper = c(up, 0.95), 
                       method = "L-BFGS-B")
          par_fit_value <- par_fit$value
          par_fit_par <- par_fit$par
        }, error = function(e) {
          cat("Negative Binomial:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
          #NULL
        })
        
        if (!is.null(result)) {
          found_result <- TRUE
          # Do something with the result
          cat("Negative Binomial:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break  # Break out of the inner loop
        }
      }
    }
    
    
    #nb_theo <- dnbinom(1:50, par_fit_par[1], par_fit_par[2])/(1-dnbinom(0, par_fit_par[1], par_fit_par[2]))
    out <- list(#"dist" = nb_theo,
                "parameters" = par_fit_par,
                "value" = par_fit_value)
    return(out)
  }
  
  
  
  
}







