
library("SubTS")
library("fGarch")


  
fit_jumps <- function(returns, distribution){
  source("LikelihoodFunctions.R")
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
  c_q <- 1
  source('DTS.R')
  if(distribution == "DiscreteStable"){
    positive_sample <- rztDTS_DiscreteStable(n_pos,  positive_par[1],  positive_par[2], c_q)
    
    negative_sample <- rztDTS_DiscreteStable(n_neg, negative_par[1], negative_par[2], c_q) 
    negative_sample <- -1 * negative_sample
  }
  if(distribution == "PoissonTweedie"){
    positive_sample <- rztDTS_PoissonTweedie(n_pos,  positive_par[1],  positive_par[2],  positive_par[3], c_q)
    
    negative_sample <- rztDTS_PoissonTweedie(n_neg, negative_par[1], negative_par[2], negative_par[3], c_q) 
    negative_sample <- -1 * negative_sample
  }
  if(distribution == "Pareto"){
    positive_sample <- rztDTS_Pareto(n_pos,  positive_par[1],  positive_par[2],  positive_par[3], c_q)
    
    negative_sample <- rztDTS_Pareto(n_neg, negative_par[1], negative_par[2], negative_par[3], c_q) 
    negative_sample <- -1 * negative_sample
  }
  if(distribution == "Poisson"){
    # positive_sample <- rztpois_er(n_pos,  positive_par[1])
    # 
    # negative_sample <- rztpois_er(n_neg, negative_par[1]) 
    # negative_sample <- -1 * negative_sample
    
    positive_sample <- rpois(n_pos,  positive_par[1])
    positive_sample <- positive_sample[positive_sample>0]
    while(length(positive_sample) < n_pos){
      new_sample <- rpois(n_pos, positive_par[1])
      positive_sample <- append(positive_sample,  new_sample[new_sample > 0])
    }
    positive_sample <- positive_sample[1:n_pos]
    
    
    
    negative_sample <- rpois(n_neg,  negative_par[1])
    negative_sample <- negative_sample[negative_sample>0]
    while(length(negative_sample) < n_neg){
      new_sample <- rpois(n_neg, negative_par[1])
      negative_sample <- append(negative_sample,  new_sample[new_sample > 0])
    }
    negative_sample <- negative_sample[1:n_neg]
    negative_sample <- -1 * negative_sample
  }
  
  
  if(distribution == "NegativeBinomial"){
    positive_sample <- rnbinom(n_pos*(1.1/(1-dnbinom(0, size = positive_par[1],  prob = positive_par[2]))),  size = positive_par[1],  prob = positive_par[2])
    positive_sample <- positive_sample[positive_sample>0]
    while(length(positive_sample) < n_pos){
      new_sample <- rnbinom(n_pos, size =  positive_par[1],  prob = positive_par[2])
      positive_sample <- append(positive_sample,  new_sample[new_sample > 0])
    }
    positive_sample <- positive_sample[1:n_pos]
  
    
    
    negative_sample <- rnbinom(n_neg*(1.1/(1-dnbinom(0, size = negative_par[1],  prob = negative_par[2]))),  size = negative_par[1],  prob = negative_par[2])
    negative_sample <- negative_sample[negative_sample>0]
    while(length(negative_sample) < n_neg){
      new_sample <- rnbinom(n_neg,  size = negative_par[1], prob =  negative_par[2])
      negative_sample <- append(negative_sample,  new_sample[new_sample > 0])
    }
    negative_sample <- negative_sample[1:n_neg]
    negative_sample <- -1 * negative_sample
  }
  
  
  out <- list("positive_sample" = positive_sample, 
              "negative_sample" = negative_sample)
  return(out)
}


# bernouli <- function(n, positiveProp){
#   return(rbinom(n, 1, positiveProp))
# }


fit_interarrivals_garch <- function(arrivalTimes){
  fitted.model <- garchFit(formula = ~garch(1,1), arrivalTimes[arrivalTimes<80], include.mean = F, trace = F, cond.dist = "QMLE")
  res.stand <- residuals(fitted.model, standardize = T)
  alpha0 <- fitted.model@fit$par[[1]]
  alpha1 <- fitted.model@fit$par[[2]]
  beta1 <- fitted.model@fit$par[[3]]
  S_n <- arrivalTimes[length(arrivalTimes)]
  sigma_n <- fitted.model@sigma.t[length(fitted.model@sigma.t)]
  out_fit_garch <- list("alpha0" = alpha0,
                        "alpha1" = alpha1,
                        "beta1" = beta1, 
                        "S_n" = S_n,
                        "sigma_n" = sigma_n,
                        "res.stand" = res.stand)
  return(out_fit_garch) 
}

fit_innovations <- function(res.stand, distribution){
  lowBounds <-rev(c(2 ,1, 0.1, 0.01))
  upBounds <- rev(c(10, 100, 1000))
  if(distribution == "bootsrap"){
    out <- list("par" = 0, 
                "value" = 0)
    return(out)
  }
  if(distribution == "CTS"){
    loglikelihood_CTS <- function(c){
      return(-1 * (sum(log(dSubCTS(res.stand, alpha = c[1],  c = c[2], ell = c[3])))))
    }
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  
      for (up in upBounds) {
        result <- tryCatch({
          CTS_res <- optim(c(0.1, 2, 1), loglikelihood_CTS, lower = c(low, low, low), upper = c(0.99, up, up), method = "L-BFGS-B")
          CTS_res_value <- CTS_res$value
          CTS_res_par <- CTS_res$par
          
        }, error = function(e) {
          cat("Tweedie:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
        })
        if (!is.null(result)) {
          found_result <- TRUE
          cat("Tweedie:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break
        }
      }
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
      return(-1 * (sum(log(dgamma(res.stand, shape = c[1],  rate = c[2])) )))
    } 
    found_result <- FALSE
    for (low in lowBounds) {
      if (found_result) break  
      for (up in upBounds) {
        result <- tryCatch({
          gamma_res <- optim(c(1, 1), loglikelihood_dgamma, lower = c(low, low), upper = c(up, up), method = "L-BFGS-B")
          
          gamma_res_value <- gamma_res$value
          gamma_res_par <- gamma_res$par
          
        }, error = function(e) {
          cat("gamma:", "Error occurred with bounds (low =", low, ", up =", up, "): ", conditionMessage(e), "\n")
        })
        if (!is.null(result)) {
          found_result <- TRUE
          cat("gamma:", "Result found with bounds (low =", low, ", up =", up, "):", result, "\n")
          break
        }
      }
    }
    out <- list("par" = gamma_res_par, 
                "value" = gamma_res_value)
    return(out)
  }

}



simulate_innovations <- function(n, res.stand, distribution, parameters){
  if(distribution == "bootsrap"){
    if(n <= length(res.stand)){
      return(sample(res.stand, n, replace = T))
    }
    if(n > length(res.stand)){
      out_boot <- sample(res.stand, length(res.stand), replace = T)
      while(n > length(out_boot)){
        out_boot <- append(out_boot, sample(res.stand, length(res.stand), replace = T))
      }  
      return(out_boot[1:n])
    }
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
}




simulate_garch <- function(increment, alpha0, alpha1, beta1, S_n, sigma_n, res.stand, distribution, parameters){
  
  innovations <- simulate_innovations(500, res.stand, distribution, parameters)
  
  seq_sigma <- c(sqrt(alpha0 + alpha1 * S_n^2 + beta1 * sigma_n^2))
  seq_Sn <- c(innovations[1] * seq_sigma[1])
  j <- 1
  
  while( (sum(seq_Sn)) <= (increment)){
    seq_sigma <- append(seq_sigma, sqrt(alpha0 + alpha1 * seq_Sn[length(seq_Sn)]^2 + beta1 * seq_sigma[length(seq_sigma)]^2))
    seq_Sn <- append(seq_Sn, (seq_sigma[length(seq_sigma)] * innovations[j])) 
    j <- j + 1
    if( j > 499){
      innovations <- simulate_innovations(500, res.stand, distribution, parameters)
      j <- 1
    }
  }
  out_sim_garch <- list("seq_Sn" = seq_Sn)
  return(out_sim_garch)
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
  transitions <- matrix(0, nrow = 2, ncol = 2,
                        dimnames = list(c("-1", "1"), c("-1", "1")))
  for (i in 1:(length(sequence) - 1)) {
    current <- as.character(sequence[i])
    next1 <- as.character(sequence[i + 1])
    transitions[current, next1] <- transitions[current, next1] + 1
  }
  transition_prob <- transitions / rowSums(transitions)
  transition_prob[is.nan(transition_prob)] <- 0
  return(list("prob" = transition_prob, 
              "count" = transitions))
}







samplePath_markov <- function(m, increment, returns, distribution_jumps, arrivalTimes, distribution_time){
  sim_paths <- list()
  garch <- fit_interarrivals_garch(arrivalTimes)
  innovations_fit <- fit_innovations(garch$res.stand, distribution_time)
  jumps_par <- fit_jumps(returns, distribution_jumps)
  
  returns_sign <- returns$all_returns/abs(returns$all_returns)
  
  probs <- calculate_transition_matrix(returns_sign)
  
  n.n <- probs$prob[1,1]
  p.p <- probs$prob[2,2]
  
  
  for(i in 1:m){
    repeat{
      times <- simulate_garch(increment, garch$alpha0, garch$alpha1, garch$beta1, garch$S_n, garch$sigma_n, garch$res.stand, distribution_time, innovations_fit$par)
      #simulate_innovations(1500, garch$res.stand, distribution_time, innovations_fit$par))
      if(length(times$seq_Sn) > 0){
        break
      }
    }
    
    jump <- rep(NA, length(times$seq_Sn))
    bernouli <- rep(NA, length(times$seq_Sn))
    
    
    bernouli[1] <- rbinom(1, 1, jumps_par$positiveProp)
    
    if(length(times$seq_Sn) > 1){
      
      for(b in 2:length(times$seq_Sn)){
        if(bernouli[b-1] == 1){
          bernouli[b] <- rbinom(1, 1, p.p) 
        }
        if(bernouli[b-1] == 0){
          bernouli[b] <- rbinom(1, 1, 1-n.n) 
        }
      }
    }
    
    n_positive <- sum(bernouli == 1)
    n_negative <- sum(bernouli == 0)
    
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
                  "garch" = garch, 
                  "Markov_probs" = probs) 
  return(outdata)
}




















samplePath_iid <- function(m, increment, returns, distribution_jumps, arrivalTimes, distribution_time){
  sim_paths <- list()
  #garch <- fit_interarrivals_garch(arrivalTimes)
  #innovations_fit <- fit_innovations(garch$res.stand, distribution_time)
  times_par <- fit_innovations(arrivalTimes, distribution_time)
  jumps_par <- fit_jumps(returns, distribution_jumps)
  for(i in 1:m){
    repeat{
      times <- simulate_innovations(500, arrivalTimes, distribution_time, times_par$par)
      seq_times <- c(times[1])
      j <- 1
      while( (sum(seq_times)) <= (increment)){
        seq_times <- append(seq_times, times[j])
        j <- j + 1
        if( j > 499){
          times <- simulate_innovations(500, arrivalTimes, distribution_time, times_par$par)
          j <- 1
        }
      }
      bernouli <- rbinom(length(seq_times), 1, jumps_par$positiveProp) 
      jump <- rep(NA, length(seq_times))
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
    sim_paths[[i]] <- list("times" = seq_times, 
                           "jump" = jump)
  }
  outdata <- list("paths" = sim_paths,
                  "jump_par" = jumps_par,
                  "innovations_fit" = times_par) 
  return(outdata)
}  
  
  










