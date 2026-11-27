library("expint")
library("actuar")

#-------------------------------------------------------------------------------
# simulation from zero truncated poisson 
rztpois_sampler <- function(n, lambda){
  N <- n * 5 * as.integer((lambda)/(1-exp(-lambda))) + 100
  u <- runif(N, 0, 1)
  k <- rpois(N, lambda) + 1
  out <- k[u < 1/k]
  if (length(out) < n) {
    additional_samples <- rztpois_sampler(n*2, lambda)
    out <- c(out, additional_samples)
  }
  return(out[1:n])
}

rztpois_er <- function(n, lambda){
  if(length(n)>1){ 
    n <- length(n)
  }
  out <- rep(NA, n)
  index <- 1:n
  len_lam <- length(lambda)
  index <- rep(1:len_lam, length.out = n)
  for(i in 1:len_lam){
    out[index == i] <- rztpois_sampler(n = sum(index == i), lambda = lambda[i])
  }
  return(out)
}


#-------------------------------------------------------------------------------
#common functions for DTS

pmf.out <- function(x,p){
  out <- rep(0, length(x))
  for(i in 1:length(x)){
    if(as.integer(x[i]) != x[i]) {
      warning(paste("non-integer x = ", x[i]))
      out[i] <- 0
    }
    else if(x[i] < 0){
      out[i] <- 0
    }
    else if (x[i] >= 0){
      out[i] <- p[x[i]+1]      
    }  
  }
  return(out)
}

rF1 <- function(n, alpha, eta, l_plus, q.x, c){
  prob_F1 <- (l_plus * alpha * (1-alpha)) /(c) 
  N <- round(n * (1.05/ prob_F1))
  u.1 <- runif(N, 0, 1)
  u.2 <- runif(N, 0, 1)
  X <- (u.1^( 1/(1-alpha)) * u.2^(-1/alpha))
  m = X
  m[m>1] = 1
  phi <- (q.x(X) * (1-exp(-X)) )/ (c * m) 
  u <- runif(length(phi),0,1)
  lam <- X[u <= phi] 
  if(length(lam)<n){
    additionalSamples <- rF1(n-length(lam) , alpha, eta, l_plus, q.x, c)
    lam <- c(lam , additionalSamples)
  }
  if(any(is.na(lam))){
    print("found1")
  }
  return(lam[1:n])
}

rF2 <- function(n, alpha, eta, l_plus, q.x, c, p, xi){
  prob_F2 <- (xi * ((1+1/xi)^alpha - 1) ) / (alpha)
  N <- round(n * (1.05/ prob_F2)) + 10
  X <- rgamma(n, (1-alpha)/p, xi)
  X <- X^(1/p)
  phi <- (q.x(X) * (1-exp(-X)) )/( X * exp(-xi * X^p))
  u <- runif(length(phi),0,1)
  lam <- X[u <= phi] 
  if(length(lam)<n){
    additionalSamples <- rF2(n-length(lam) , alpha, eta, l_plus, q.x, c, p, xi) 
    lam <- c(lam , additionalSamples)
  }

  return(lam[1:n])
}

zeroTrunPois <- function(lam){
  Y <- rep(NA, length(lam))

  low_bound <- lam<0.001
  mid_bound <- lam >= 0.001 & lam <= 1000000000
  high_bound <- lam>1000000000
  
  if(any(low_bound)){
    Y[low_bound] <- rztpois_er(length(lam[low_bound]),mean(lam[low_bound]))
  }
  if(any(mid_bound)){
    Y[mid_bound] <- rztpois(length(lam[mid_bound]),lam[mid_bound])
  }
  
  if(any(high_bound)){
    sim_pois <- rep(NA, length(lam[high_bound]))
      
    for(i in 1:length(lam[high_bound])){
      sample <- rpois(10, lam[high_bound][i])
      sim_pois[i] <- sample[sample > 0][1]
      }
      Y[high_bound] <- sim_pois
  }
  return(Y)
}

# sumfun <- function(n, Y, N) { 
#   DTS <- rep(0, n)
#   nonzero_indices <- which(N != 0)
#   nonZeroN <- N[N != 0] 
#   cumsum_Y <- cumsum(Y)
#   cumsum_N <- cumsum(nonZeroN)
#   sumsum_N_shifted <- c(0, head(cumsum_N, -1))
#   out2 <- cumsum_Y[cumsum_N]
#   out1 <- cumsum_Y[sumsum_N_shifted]
#   out1 <- c(0, out1)
#   DTS[nonzero_indices] <- out2 - out1
#   return(DTS)
# }




sumfun <- function(n, Y, N) { 
  DTS <- rep(0, n)
  nonzero_indices <- which(N != 0)
  nonZeroN <- N[N != 0] 
  cumsum_N <- c(0, cumsum(nonZeroN))
  out <- rep(NA, length(nonZeroN))
  for(i in 1:length(nonZeroN)){
    out[i] <- sum(Y[(cumsum_N[i]+1):(cumsum_N[i+1])])
  }  
  
  DTS[nonzero_indices] <- out
  return(DTS[1:n])
}



#-------------------------------------------------------------------------------
#Discrete Stable 

dDTS_DiscreteStable <- function(x, alpha, eta){ 
  l_plus <- gamma(1-alpha)/alpha 
  k <- max(as.integer(x))
  p <- rep(NA, k+1)
  p[1] <- exp(-eta * l_plus) 
  # this for loop will calculate the coefficients to be multiplied by probabilities.  
  if(k >= 1){
    coeffi = rep(NA, k)
    for(j in 1:k){
      coeffi[j] = beta(j - alpha, alpha)/ gamma(alpha)
    }
    
    for(i in 1:k){
      p[i+1] = (eta/i)*(sum(rev(coeffi[1:i])*p[1:i]))
    }
  }
  return(pmf.out(x,p))
}

pDTS_DiscreteStable <- function(x, alpha, eta){ 
  k <- max(as.integer(x))
  prob <- dDTS_DiscreteStable(-1:k, alpha, eta)
  c_prob <- cumsum(prob)
  cdf <- stepfun(0:(k), c_prob)
  return(cdf(x))
}

rL_DiscreteStable <- function(n, alpha, eta, c){
  l_plus <- gamma(1-alpha)/alpha
  q.x <- function(x){
     return(rep(1, length(x)))
     }
  lam <- rF1(n, alpha, eta, l_plus, q.x, c)
  return(zeroTrunPois(lam))
}

rDTS_DiscreteStable <- function(n, alpha, eta, c){ 
  l_plus <- gamma(1-alpha)/alpha
  N <- rpois(n, eta * l_plus)
  Y <- rL_DiscreteStable(sum(N), alpha, eta, c)
  return(sumfun(n, Y, N))
}

dztDTS_DiscreteStable <- function(x, alpha, eta){ 
  k <- max(as.integer(x))
  prob <- dDTS_DiscreteStable(0:k, alpha, eta)
  p <- rep(NA, length(prob))
  p[2:(k+1)] <- prob[2:(k+1)]/(1-prob[1])
  p[1] <- 0
  return(pmf.out(x,p))
}

pztDTS_DiscreteStable <- function(x, alpha, eta){ 
  k <- max(as.integer(x))
  prob <- dztDTS_DiscreteStable(0:k, alpha, eta)
  c_prob <- cumsum(prob)
  cdf <- stepfun(1:(k), c_prob)
  return(cdf(x))
}

rztDTS_DiscreteStable <- function(n, alpha, eta, c){ 
  l_plus <- gamma(1-alpha)/alpha
  N <- rztpois(n, eta * l_plus)
  Y <- rL_DiscreteStable(sum(N), alpha, eta, c)
  return(sumfun(n, Y, N))
}

logLik_zt_DiscreteStable = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
  {
    return(10000000)
  } 
  else 
  {
    theo = dztDTS_DiscreteStable(1:k, c[1], c[2])
    counts = rep(0, k)
    for (i in 1:(k)){
      counts[i] = sum(sample == i)
    }
    return(-(sum(counts[1:k] * log(theo[1:k])))) 
  } 
}

logLik_DiscreteStable = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
  {
    return(10000000)
  } 
  else 
  {
    theo = dDTS_DiscreteStable(0:k, c[1], c[2])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] <- sum(sample == i-1)
    }
    return(-(sum(counts[1:(k+1)] * log(theo[1:(k+1)])))) 
  } 
}

logLik_Tzt_DiscreteStable = function(c, sample){ 
  
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
  {
    return(100000000000)
  } 
  else 
  {
    theo= dDTS_DiscreteStable(0:k, c[1], c[2])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[2:(k+1)] * log(theo[2:(k+1)])) - length(sample) * log(1 - theo[1])))
  } 
}

pgf_DiscreteStable <- function(c, sample) {
  if (c[1] >= 0.95 || c[1] < 0.1) {
    return(1e10)
  } else {
    q.x <- function(x){
      q <- rep(1, length(x))
      return(q)
    }
    s <- seq(0.01, 1, 0.01)
    p_emperical <- sapply(s, function(y) sum(y ^ sample)/length(sample))
    
    integ <- sapply(s, function(si) {
      integrate(function(y) q.x(y) * (1 - exp(-(1 - si) * y)) * y^(-1 - c[1]), 0, Inf)[1]$value
    })
    p_theoretical <- exp(-c[2] * integ)
    return(sum(abs(p_emperical - p_theoretical))) 
  }
}

#-------------------------------------------------------------------------------
# Discrete truncated stable

dDTS_DiscreteTruncatedStable = function(x, alpha, eta, a){ 
  l_plus <- ((gamma(1-alpha) - gammainc(1-alpha, a)) - ( (1-exp(-a)) * a^(-alpha)))/alpha
  k <- max(as.integer(x))
  p <- rep(NA, k+1)
  p[1] <- exp(-eta * l_plus) 
  # this for loop will calculate the coefficients to be multiplied by probabilities.  
  if(k >= 1){
    coeffi <- rep(NA, k)
    for(j in 1:k){
      coeffi[j] <- (gamma(j-alpha) - gammainc(j-alpha, a)) / gamma(j)
    }
    for(i in 1:k){
      p[i+1] <- (eta/i)*(sum(rev(coeffi[1:i])*p[1:i]))
    }
  }
  return(pmf.out(x,p))
}


pDTS_DiscreteTruncatedStable <- function(x, alpha, eta, a){ 
  k <- max(as.integer(x))
  prob <- dDTS_DiscreteTruncatedStable(-1:k, alpha, eta, a)
  c_prob <- cumsum(prob)
  cdf <- stepfun(0:(k), c_prob)
  return(cdf(x))
}

rL_DiscreteTruncatedStable <- function(n, alpha, eta, a, c){
  l_plus <- ((gamma(1-alpha) - gammainc(1-alpha, a)) - ( (1-exp(-a)) * a^(-alpha)))/alpha 
  q.x <- function(x){
    temp <- rep(NA, length(x))
    for(i in 1:length(x)){
      temp[i] <- ifelse((x[i]>= 0 && x[i] < a),1,0)
    }
    return(temp)
  }
  lam <- rF1(n, alpha, eta, l_plus, q.x, c)
  return(zeroTrunPois(lam))
}

rDTS_DiscreteTruncatedStable <- function(n, alpha, eta, a, c){ 
  l_plus <- ((gamma(1-alpha) - gammainc(1-alpha, a)) - ( (1-exp(-a)) * a^(-alpha)))/alpha
  N <- rpois(n, eta * l_plus)
  Y <- rL_DiscreteTruncatedStable(sum(N), alpha, eta, a, c)
  return(sumfun(n, Y, N))
}

dztDTS_DiscreteTruncatedStable <- function(x, alpha, eta, a){ 
  k <- max(as.integer(x))
  prob <- dDTS_DiscreteTruncatedStable(0:k, alpha, eta, a)
  p <- rep(NA, length(prob))
  p[2:(k+1)] <- prob[2:(k+1)]/(1-prob[1])
  p[1] <- 0
  return(pmf.out(x,p))
}

pztDTS_DiscreteTruncatedStable <- function(x, alpha, eta, a){ 
  k <- max(as.integer(x))
  prob <- dztDTS_DiscreteTruncatedStable(0:k, alpha, eta, a)
  c_prob <- cumsum(prob)
  cdf <- stepfun(1:(k), c_prob)
  return(cdf(x))
}

rztDTS_DiscreteTruncatedStable <- function(n, alpha, eta, a, c){ 
  l_plus <- ((gamma(1-alpha) - gammainc(1-alpha, a)) - ( (1-exp(-a)) * a^(-alpha)))/alpha 
  N <- rztpois(n, eta * l_plus)
  Y <- rL_DiscreteTruncatedStable(sum(N), alpha, eta, a, c)
  return(sumfun(n, Y, N))
}

logLik_zt_DiscreteTruncatedStable = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
  {
    return(100000000000)
  } 
  else 
  {
    theo = dztDTS_DiscreteTruncatedStable(1:k, c[1], c[2], c[3])
    counts = rep(0, k)
    for (i in 1:(k)){
      counts[i] = sum(sample == i)
    }
    return(-(sum(counts[1:(k)] * log(theo[1:(k)])))) 
  } 
}

logLik_DiscreteTruncatedStable   = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
  {
    return(100000000000)
  } 
  else 
  {
    theo = dDTS_DiscreteTruncatedStable (0:k, c[1], c[2], c[3])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[1:(k+1)] * log(theo[1:(k+1)])))) 
  } 
}

logLik_Tzt_DiscreteTruncatedStable = function(c, sample){ 
  
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
  {
    return(100000000000)
  } 
  else 
  {
    theo= dDTS_DiscreteTruncatedStable (0:k, c[1], c[2], c[3])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[2:(k+1)] * log(theo[2:(k+1)])) - length(sample) * log(1 - theo[1])))
  } 
}

pgf_DiscreteTruncatedStable  <- function(c, sample) {
  if (c[1] >= 0.95 || c[1] < 0.1) {
    return(1e10)
  } else {
    q.x <- function(x){
      temp <- rep(NA, length(x))
      for(i in 1:length(x)){
        temp[i] <- ifelse((x[i]>= 0 && x[i] < c[3]),1,0)
      }
      return(temp)
    }
    s <- seq(0.01, 0.99, 0.01)
    p_emperical <- sapply(s, function(y) sum(y ^ sample)/length(sample))
    
    integ <- sapply(s, function(si) {
      integrate(function(y) q.x(y) * (1 - exp(-(1 - si) * y)) * y^(-1 - c[1]), 0, Inf)[1]$value
    })
    p_theoretical <- exp(-c[2] * integ)
    return(sum(abs(p_emperical - p_theoretical))) 
  }
}

#-------------------------------------------------------------------------------

dDTS_pRDTS <- function(x, alpha, eta, q, a){ 
  l_plus <-  integrate(function(y) (1-exp(-y)) * exp(-a * y^q) * y^(-alpha-1), 0, Inf)[1]$value
  k <- max(as.integer(x))
  p <- rep(NA, k+1)
  p[1] <- exp(-eta * l_plus) 
  # this for loop will calculate the coefficients to be multiplied by probabilities.  
  
  
  if(k >= 1){
    l <- rep(NA, k)
    coeffi <- rep(NA, k)
    for(j in 1:k){
      l[j] <- integrate(function(y) ((exp(-y-(a * y^q) )) * (y^(j-alpha-1))), 0, Inf)[1]$value  
      coeffi[j] <- l[j]/gamma(j)
    }
    for(i in 1:k){
      p[i+1] <- (eta/i)*(sum(rev(coeffi[1:i])*p[1:i]))
    }
  }
  return(pmf.out(x,p))
}


pDTS_pRDTS <- function(x, alpha, eta, q, a){ 
  k <- max(as.integer(x))
  prob <- dDTS_pRDTS(-1:k, alpha, eta, q, a)
  c_prob <- cumsum(prob)
  cdf <- stepfun(0:(k), c_prob)
  return(cdf(x))
}



rL_pRDTS <- function(n, alpha, eta, q, a, c){
  l_plus <-  integrate(function(y) (1-exp(-y)) * exp(-a * y^q) * y^(-alpha-1), 0, Inf)[1]$value
  q.x <- function(x){
    return(exp(-a * x^q))
  }
  lam <- rF1(n, alpha, eta, l_plus, q.x, c)
  return(zeroTrunPois(lam))
}

rDTS_pRDTS <- function(n, alpha, eta, q, a, c){ 
  l_plus <-  integrate(function(y) (1-exp(-y)) * exp(-a * y^q) * y^(-alpha-1), 0, Inf)[1]$value
  N <- rpois(n, eta * l_plus)
  Y <- rL_pRDTS(sum(N), alpha, eta, q, a, c)
  return(sumfun(n, Y, N))
}


#-------------------------------------------------------------------------------
# pRDTS

dztDTS_pRDTS <- function(x, alpha, eta, q, a){ 
  k <- max(as.integer(x))
  prob <- dDTS_pRDTS(0:k, alpha, eta, q, a)
  p <- rep(NA, length(prob))
  p[2:(k+1)] <- prob[2:(k+1)]/(1-prob[1])
  p[1] <- 0
  return(pmf.out(x,p))
}

pztDTS_pRDTS <- function(x, alpha, eta, q, a){ 
  k <- max(as.integer(x))
  prob <- dztDTS_pRDTS(0:k, alpha, eta, q, a)
  c_prob <- cumsum(prob)
  cdf <- stepfun(1:(k), c_prob)
  return(cdf(x))
}

rztDTS_pRDTS<- function(n, alpha, eta, q, a, c){ 
  l_plus <-  integrate(function(y) (1-exp(-y)) * exp(-a * y^q) * y^(-alpha-1), 0, Inf)[1]$value
  N <- rztpois(n, eta * l_plus)
  Y <- rL_pRDTS(sum(N), alpha, eta, q, a, c)
  return(sumfun(n, Y, N))
}

logLik_zt_pRDTS = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
  {
    return(100000000000)
  } 
  else 
  {
    theo = dztDTS_pRDTS(1:k, c[1], c[2], c[3], c[4])
    counts = rep(0, k)
    for (i in 1:(k)){
      counts[i] = sum(sample == i)
    }
    return(-(sum(counts[1:(k)] * log(theo[1:(k)])))) 
  } 
}

logLik_pRDTS = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95|| c[1] < 0.1) 
  {
    return(1000000000)
  } 
  else 
  {
    theo = dDTS_pRDTS(0:k, c[1], c[2], c[3], c[4])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[1:(k+1)] * log(theo[1:(k+1)])))) 
  } 
}

logLik_Tzt_pRDTS = function(c, sample){ 
  
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
  {
    return(100000000000)
  } 
  else 
  {
    theo= dDTS_pRDTS(0:k, c[1], c[2], c[3], c[4])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[2:(k+1)] * log(theo[2:(k+1)])) - length(sample) * log(1 - theo[1])))
  } 
}

pgf_pRDTS<- function(c, sample) {
  if (c[1] >= 0.95 || c[1] < 0.1) {
    return(1e10)
  } else {
    q.x <- function(x){
      return(exp(-c[4] * x^c[3]))
    }
    s <- seq(0.01, 1, 0.01)
    p_emperical <- sapply(s, function(y) sum(y ^ sample)/length(sample))
    
    integ <- sapply(s, function(si) {
      integrate(function(y) q.x(y) * (1 - exp(-(1 - si) * y)) * y^(-1 - c[1]), 0, Inf)[1]$value
    })
    p_theoretical <- exp(-c[2] * integ)
    return(sum(abs(p_emperical - p_theoretical))) 
  }
}

#-------------------------------------------------------------------------------
#Poisson Tweedie
dDTS_PoissonTweedie <- function(x, alpha, eta, a){ 
  
  l_plus <-  (gamma(1-alpha)/alpha)*((a+1)^alpha-a^alpha)
  k <- max(as.integer(x))
  p <- rep(NA, k+1)
  p[1] <- exp(-eta * l_plus) 
  # this for loop will calculate the coefficients to be multiplied by probabilities.  
  if(k >= 1){
    coeffi <- rep(NA, k)
    for(j in 1:k){
      coeffi[j] <- ((1+a)^(-(j-alpha)))*(beta(j-alpha, alpha)/gamma(alpha))
    }
    for(i in 1:k){
      p[i+1] <- (eta/i)*(sum(rev(coeffi[1:i])*p[1:i]))
    }
  }
  return(pmf.out(x,p))
}

pDTS_PoissonTweedie <- function(x, alpha, eta, a){ 
  k <- max(as.integer(x))
  prob <- dDTS_PoissonTweedie(-1:k, alpha, eta, a)
  c_prob <- cumsum(prob)
  cdf <- stepfun(0:(k), c_prob)
  return(cdf(x))
}

rL_PoissonTweedie <- function(n, alpha, eta, a, c){
  l_plus <- (gamma(1-alpha)/alpha)*((a+1)^alpha-a^alpha)
  q.x <- function(x){
    return(exp(-a*x))
  }
  prob_F1 <- (l_plus * alpha * (1-alpha)) /(c) 
  prob_F2 <- (a * ((1+1/a)^alpha - 1) ) / (alpha)
  if(prob_F1 >= prob_F2){
    lam <- rF1(n, alpha, eta, l_plus, q.x, c)
    
    return(zeroTrunPois(lam))
  }
  else{
    lam <- rF2(n, alpha, eta, l_plus, q.x, c, 1, a)
    return(zeroTrunPois(lam))
  }
}

rDTS_PoissonTweedie <- function(n, alpha, eta, a, c){ 
  l_plus <- (gamma(1-alpha)/alpha)*((a+1)^alpha-a^alpha)
  N <- rpois(n, eta * l_plus)
  Y <- rL_PoissonTweedie (sum(N), alpha, eta, a, c)
  return(sumfun(n, Y, N))
}


dztDTS_PoissonTweedie <- function(x, alpha, eta, a){ 
  k <- max(as.integer(x))
  prob <- dDTS_PoissonTweedie(0:k, alpha, eta, a)
  p <- rep(NA, length(prob))
  p[2:(k+1)] <- prob[2:(k+1)]/(1-prob[1])
  p[1] <- 0
  return(pmf.out(x,p))
}

pztDTS_PoissonTweedie <- function(x, alpha, eta, a){ 
  k <- max(as.integer(x))
  prob <- dztDTS_PoissonTweedie(0:k, alpha, eta, a)
  c_prob <- cumsum(prob)
  cdf <- stepfun(1:(k), c_prob)
  return(cdf(x))
}

rztDTS_PoissonTweedie <- function(n, alpha, eta, a, c){ 
  l_plus <- (gamma(1-alpha)/alpha)*((a+1)^alpha-a^alpha)
  N <- rztpois(n, eta * l_plus)
  Y <- rL_PoissonTweedie(sum(N), alpha, eta, a, c)
  return(sumfun(n, Y, N))
}


rPTS_Tweedie <- function(n, alpha, eta, a, c, s){
  return(s * rDTS_PoissonTweedie(n, alpha, eta, a*s, c))
}

logLik_zt_PoissonTweedie = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.99 || c[1] < 0.001) 
  {
    return(100000000000)
  } 
  else 
  {
    theo_poissonTweedie = dztDTS_PoissonTweedie(1:k, c[1], c[2], c[3])
    counts = rep(0, k)
    for (i in 1:(k)){
      counts[i] = sum(sample == i)
    }
    return(-(sum(counts[1:(k)] * log(theo_poissonTweedie[1:(k)])))) 
  } 
}

logLik_PoissonTweedie = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.99 || c[1] < 0.001) 
  {
    return(100000000000)
  } 
  else 
  {
    theo_poissonTweedie = dDTS_PoissonTweedie(0:k, c[1], c[2], c[3])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[1:(k+1)] * log(theo_poissonTweedie[1:(k+1)])))) 
  } 
}

logLik_Tzt_PoissonTweedie = function(c, sample){ 
  
  k <- max(sample)
  if (c[1] >= 0.99 || c[1] < 0.001) 
  {
    return(100000000000)
  } 
  else 
  {
    theo_poissonTweedie = dDTS_PoissonTweedie(0:k, c[1], c[2], c[3])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[2:(k+1)] * log(theo_poissonTweedie[2:(k+1)])) - length(sample) * log(1 - theo_poissonTweedie[1])))
  } 
}


pgf1_PoissonTweedie = function(c, sample){ 
  s = seq(0.1,1,0.005)
  p_emperical <- sapply(s, function(y) sum(y ^ sample) / length(sample))
  p_theoretical <- sapply(s, function(y) exp(-c[2] * gamma(-c[1]) * (c[3]^(c[1]) - (1-y+c[3])^(c[1]))))
  return(sum(abs(p_emperical - p_theoretical))) 
}



pgf2_PoissonTweedie = function(c, sample){ 
  s = seq(0.1,1,0.005)
  p_emperical <- sapply(s, function(y) sum(y ^ sample) / length(sample))
  p_theoretical <- sapply(s, function(y) exp(-c[2] * gamma(-c[1]) * (c[3]^(c[1]) - (1-y+c[3])^(c[1]))))
  return(sum((p_emperical - p_theoretical)^2)) 
}


#-------------------------------------------------------------------------------
#Exponential Tempering

dDTS_Exponential = function(x, alpha, eta, lambda){ 
  l_plus <- gamma(1-alpha) * lambda^(-alpha) * (exp(lambda) * gammainc(alpha+1, lambda) - gamma(alpha + 1))/alpha  
  k <- max(as.integer(x))
  p <- rep(NA, k+1)
  p[1] <- exp(-eta * l_plus) 
  # this for loop will calculate the coefficients to be multiplied by probabilities.  
  if(k >= 1){
    coeffi <- rep(NA, k)
    for(j in 1:k){
      temp <- integrate(function(t) exp(-t) * (t/lambda)^(alpha-j), lower =  lambda, upper = Inf)[1]$value
      coeffi[j] <-  (exp(lambda)* temp * beta(j - alpha, alpha))/gamma(alpha)
    }
    for(i in 1:k){
      p[i+1] <- (eta/i)*(sum(rev(coeffi[1:i])*p[1:i]))
    }
  }
  return(pmf.out(x,p))
}

pDTS_Exponential <- function(x, alpha, eta, lambda){ 
  k <- max(as.integer(x))
  prob <- dDTS_Exponential(-1:k, alpha, eta, lambda)
  c_prob <- cumsum(prob)
  cdf <- stepfun(0:(k), c_prob)
  return(cdf(x))
}

rL_Exponential <- function(n, alpha, eta, lambda, c){
  l_plus <- gamma(1-alpha) * lambda^(-alpha) * (exp(lambda) * gammainc(alpha+1, lambda) - gamma(alpha + 1))/alpha  
  q.x <- function(x){
    return(lambda/(x+lambda))
  }
  lam <- rF1(n, alpha, eta, l_plus, q.x, c)
  return(zeroTrunPois(lam))
}

rDTS_Exponential <- function(n, alpha, eta, lambda, c){ 
  l_plus <- gamma(1-alpha) * lambda^(-alpha) * (exp(lambda) * gammainc(alpha+1, lambda) - gamma(alpha + 1))/alpha  
  N <- rpois(n, eta * l_plus)
  Y <- rL_Exponential(sum(N), alpha, eta, lambda, c)
  return(sumfun(n, Y, N))
}


dztDTS_Exponential <- function(x, alpha, eta, lambda){ 
  k <- max(as.integer(x))
  prob <- dDTS_Exponential(0:k, alpha, eta, lambda)
  p <- rep(NA, length(prob))
  p[2:(k+1)] <- prob[2:(k+1)]/(1-prob[1])
  p[1] <- 0
  return(pmf.out(x,p))
}

pztDTS_Exponential <- function(x, alpha, eta, lambda){ 
  k <- max(as.integer(x))
  prob <- dztDTS_Exponential(0:k, alpha, eta, lambda)
  c_prob <- cumsum(prob)
  cdf <- stepfun(1:(k), c_prob)
  return(cdf(x))
}

rztDTS_Exponential <- function(n, alpha, eta, lambda, c){ 
  l_plus <- (gamma(1-alpha)/alpha)*((a+1)^alpha-a^alpha)
  N <- rztpois(n, eta * l_plus)
  Y <- rL_Exponential(sum(N), alpha, eta, a, c)
  return(sumfun(n, Y, N))
}

logLik_zt_Exponential = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95|| c[1] < 0.1) 
  {
    return(100000000000)
  } 
  else 
  {
    theo_Exponential = dztDTS_Exponential(1:k, c[1], c[2], c[3])
    counts = rep(0, k)
    for (i in 1:(k)){
      counts[i] = sum(sample == i)
    }
    return(-(sum(counts[1:(k)] * log(theo_Exponential[1:(k)])))) 
  } 
}

logLik_Exponential  = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
  {
    return(100000000000)
  } 
  else 
  {
    theo_Exponential = dDTS_Exponential(0:k, c[1], c[2], c[3])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[1:(k+1)] * log(theo_Exponential[1:(k+1)])))) 
  } 
}

logLik_Tzt_Exponential  = function(c, sample){ 
  
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
  {
    return(100000000000)
  } 
  else 
  {
    theo_Exponential= dDTS_Exponential(0:k, c[1], c[2], c[3])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[2:(k+1)] * log(theo_Exponential[2:(k+1)])) - length(sample) * log(1 - theo_Exponential[1])))
  } 
}

pgf_Exponential <- function(c, sample) {
  if (c[1] >= 0.95 || c[1] < 0.1) {
    return(1e10)
  } else {
    q.x <- function(x){
      return(c[3]/(x+c[3]))
    }
    s <- seq(0.01, 0.99, 0.01)
    p_emperical <- sapply(s, function(y) sum(y ^ sample)/length(sample))
    
    integ <- sapply(s, function(si) {
      integrate(function(y) q.x(y) * (1 - exp(-(1 - si) * y)) * y^(-1 - c[1]), 0, Inf)[1]$value
    })
    p_theoretical <- exp(-c[2] * integ)
    return(sum(abs(p_emperical - p_theoretical))) 
  }
}

#-------------------------------------------------------------------------------
#Beta Prime Tempering
dDTS_BetaPrime = function(x, alpha, eta, beta, rho){ 
  l_plus <- ((gamma(1-alpha)/(alpha * beta(rho , beta))) * (beta(rho, beta - alpha) - beta(alpha + rho, beta - alpha)))
  k <- max(as.integer(x))
  p <- rep(NA, k+1)
  p[1] <- exp(-eta * l_plus) 
  # this for loop will calculate the coefficients to be multiplied by probabilities.  
  if(k >= 1){
    coeffi <- rep(NA, k)
    for(j in 1:k){
      coeffi[j] <- (beta(j-alpha, alpha) * beta(rho, beta + j - alpha)) / (gamma(alpha) * beta(rho, beta))
    }
    for(i in 1:k){
      p[i+1] <- (eta/i)*(sum(rev(coeffi[1:i])*p[1:i]))
    }
  }
  return(pmf.out(x,p))
}

pDTS_BetaPrime <- function(x, alpha, eta, beta, rho){ 
  k <- max(as.integer(x))
  prob <- dDTS_BetaPrime(-1:k, alpha, eta, beta, rho)
  c_prob <- cumsum(prob)
  cdf <- stepfun(0:(k), c_prob)
  return(cdf(x))
}

rL_BetaPrime <- function(n, alpha, eta, beta, rho, c){
  l_plus <- ((gamma(1-alpha)/(alpha * beta(rho , beta))) * (beta(rho, beta - alpha) - beta(alpha + rho, beta - alpha)))
  q.x <- function(x){
    temp <- rep(NA, length(x))
    for(i in 1:length(x)){
      temp[i] <- integrate(function(s) exp(-x[i]*s) * s^(rho-1) * (1+s)^(-beta - rho), 0, Inf)[1]$value
    }
    q <- temp/beta(rho, beta)
    return(q)
  }
  lam <- rF1(n, alpha, eta, l_plus, q.x, c)
  return(zeroTrunPois(lam))
}

rDTS_BetaPrime <- function(n, alpha, eta, beta, rho, c){ 
  l_plus <- ((gamma(1-alpha)/(alpha * beta(rho , beta))) * (beta(rho, beta - alpha) - beta(alpha + rho, beta - alpha)))
  N <- rpois(n, eta * l_plus)
  Y <- rL_BetaPrime(sum(N), alpha, eta, beta, rho, c)
  return(sumfun(n, Y, N))
}

dztDTS_BetaPrime <- function(x, alpha, eta, beta, rho){ 
  k <- max(as.integer(x))
  prob <- dDTS_BetaPrime(0:k, alpha, eta, beta, rho)
  p <- rep(NA, length(prob))
  p[2:(k+1)] <- prob[2:(k+1)]/(1-prob[1])
  p[1] <- 0
  return(pmf.out(x,p))
}

pztDTS__BetaPrime <- function(x, alpha, eta, beta, rho){ 
  k <- max(as.integer(x))
  prob <- dztDTS_BetaPrime(0:k,alpha, eta, beta, rho)
  c_prob <- cumsum(prob)
  cdf <- stepfun(1:(k), c_prob)
  return(cdf(x))
}

rztDTS_BetaPrime <- function(n, alpha, eta, beta, rho, c){ 
  l_plus <- ((gamma(1-alpha)/(alpha * beta(rho , beta))) * (beta(rho, beta - alpha) - beta(alpha + rho, beta - alpha)))
  N <- rztpois(n, eta * l_plus)
  Y <- rL_BetaPrime(sum(N), alpha, eta, a, c)
  return(sumfun(n, Y, N))
}


rPTS_PowerTempering <- function(n, alpha, eta, beta, rho, c, s = 1e-4){ 
  q.x <- function(x){
    x = s * x
    temp <- rep(NA, length(x))
    for(i in 1:length(x)){
      temp[i] <- integrate(function(y) exp(-x[i]*y) * y^(rho-1) * (1+y)^(-beta - rho), 0, Inf)[1]$value
    }
    q <- temp/beta(rho, beta)
    return(q)
  }
  l_plus <-  integrate(function(y) (1 - exp(-1*y)) * q.x(y) * y^(-1-alpha),0,Inf)[1]$value
  N <- rpois(n, eta * l_plus)
  lam <- rF1(sum(N), alpha, eta, l_plus, q.x, c)
  Y <- zeroTrunPois(lam)
  DTS <- sumfun(n, Y, N)
  return(s*DTS)
}

logLik_zt_BetaPrime = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
    return(100000000000)
  else if(c[3]<= c[1])
    return(100000000000)
  else 
  {
    theo_BetaPrime = dztDTS_BetaPrime(1:k, c[1], c[2], c[3], c[4])
    counts = rep(0, k)
    for (i in 1:(k)){
      counts[i] = sum(sample == i)
    }
    return(-(sum(counts[1:(k)] * log(theo_BetaPrime[1:(k)])))) 
  } 
}

logLik_BetaPrime = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1)
    return(100000000000) 
  else if(c[3]<= c[1])
    return(100000000000)
  else 
  {
    theo_BetaPrime = dDTS_BetaPrime(0:k, c[1], c[2], c[3], c[4])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[1:(k+1)] * log(theo_BetaPrime[1:(k+1)])))) 
  } 
}

logLik_BetaPrime = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95|| c[1] < 0.1) 
    return(100000000000)
  else if(c[3]<= c[1])
    return(100000000000)
  else 
  {
    theo_BetaPrime = dDTS_BetaPrime(0:k, c[1], c[2], c[3], c[4])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[2:(k+1)] * log(theo_BetaPrime[2:(k+1)])) - length(sample) * log(1 - theo_BetaPrime[1])))
  } 
}

pgf_BetaPrime <- function(c, sample1) {
  if (c[1] >= 0.95|| c[1] < 0.1) {
    return(1e10)
  } else if (c[3] <= c[1]) {
    return(1e10)
  } else {
    q.x <- function(x){
      temp <- sapply(x, function(y){
        integrate(function(s) exp(-y*s) * s^(c[4]-1) * (1+s)^(-c[3] - c[4]), 0, Inf)[1]$value
      })
      return(temp/beta(c[4], c[3]))
    }
    s <- seq(0.01, 0.99, 0.01)
    p_emperical <- sapply(s, function(si) sum(si ^ sample1) / length(sample1))
    integ <- sapply(s, function(si) {
      integrate(function(y) q.x(y) * (1 - exp(-(1 - si) * y)) * y^(-1 - c[1]), 0, 100)[1]$value
    })
    p_theoretical <- exp(-c[2] * integ)
    return(sum(abs(p_emperical - p_theoretical))) 
  }
}

#-------------------------------------------------------------------------------
#Pareto 
dDTS_Pareto <- function(x, alpha, eta, beta){ 
  l_plus <- ((gamma(1-alpha) * beta ) / alpha ) * ((1/(beta - alpha)) - beta(alpha+1, beta - alpha))
  k <- max(as.integer(x))
  p <- rep(NA, k+1)
  p[1] <- exp(-eta * l_plus) 
  # this for loop will calculate the coefficients to be multiplied by probabilities.  
  if(k >= 1){
    coeffi = rep(NA, k)
    for(j in 1:k){
      coeffi[j] <- ( beta /(j + beta - alpha) ) * (beta(j-alpha, alpha)/gamma(alpha))
    }
    
    for(i in 1:k){
      p[i+1] <- (eta/i)*(sum(rev(coeffi[1:i])*p[1:i]))
    }
  }
  return(pmf.out(x,p))
}

pDTS_Pareto <- function(x, alpha, eta, beta){ 
  k <- max(as.integer(x))
  prob <- dDTS_Pareto(-1:k, alpha, eta, beta)
  c_prob <- cumsum(prob)
  cdf <- stepfun(0:(k), c_prob)
  return(cdf(x))
}

rL_Pareto <- function(n, alpha, eta, beta, c){
  l_plus <- ((gamma(1-alpha) * beta ) / alpha ) * ((1/(beta - alpha)) - beta(alpha+1, beta - alpha))
  q.x <- function(x){
    q <- rep(0, length(x))
    for(i in 1:length(x)){
      q[i] <- integrate(function(v) beta * exp(-x[i] * v) * (v + 1)^(-beta-1), 0.0001, Inf, rel.tol = 0.00001)[1]$value
    }
    #q <- sapply(x, function(y) { integrate(function(v) beta * exp(-y * v) * (v + 1)^(-beta-1), 0, Inf)[1]$value})
    return(q)
  }
  lam <- rF1(n, alpha, eta, l_plus, q.x, c)
  return(zeroTrunPois(lam))
}

rDTS_Pareto <- function(n, alpha, eta, beta, c){ 
  l_plus <- ((gamma(1-alpha) * beta ) / alpha ) * ((1/(beta - alpha)) - beta(alpha+1, beta - alpha))
  N <- rpois(n, eta * l_plus)
  Y <- rL_Pareto(sum(N), alpha, eta, beta, c)
  return(sumfun(n, Y, N))
}

dztDTS_Pareto <- function(x, alpha, eta, beta){ 
  k <- max(as.integer(x))
  prob <- dDTS_Pareto(0:k, alpha, eta, beta)
  p <- rep(NA, length(prob))
  p[2:(k+1)] <- prob[2:(k+1)]/(1-prob[1])
  p[1] <- 0
  return(pmf.out(x,p))
}

pztDTS_Pareto <- function(x, alpha, eta, beta){ 
  k <- max(as.integer(x))
  prob <- dztDTS_Pareto(0:k, alpha, eta, beta)
  c_prob <- cumsum(prob)
  cdf <- stepfun(1:(k), c_prob)
  return(cdf(x))
}

rztDTS_Pareto <- function(n, alpha, eta, beta, c){ 
  l_plus <- ((gamma(1-alpha) * beta ) / alpha ) * ((1/(beta - alpha)) - beta(alpha+1, beta - alpha))
  N <- rztpois(n, eta * l_plus)
  Y <- rL_Pareto(sum(N), alpha, eta, beta, c)
  return(sumfun(n, Y, N))
}

logLik_zt_Pareto = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
    return(100000000000)
  else if(c[3]<= c[1])
    return(100000000000)
  else 
  {
    theo = dztDTS_Pareto(1:k, c[1], c[2], c[3])
    counts = rep(0, k)
    for (i in 1:(k)){
      counts[i] = sum(sample == i)
    }
    return(-(sum(counts[1:(k)] * log(theo[1:(k)])))) 
  } 
}

logLik_Pareto   = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
    return(100000000000)
  else if(c[3]<= c[1])
    return(100000000000)
  else 
  {
    theo = dDTS_Pareto (0:k, c[1], c[2], c[3])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[1:(k+1)] * log(theo[1:(k+1)])))) 
  } 
}

logLik_Tzt_Pareto = function(c, sample){ 
  k <- max(sample)
  if (c[1] >= 0.95 || c[1] < 0.1) 
    return(100000000000)
  else if(c[3]<= c[1])
    return(100000000000)
  else 
  {
    theo= dDTS_Pareto(0:k, c[1], c[2], c[3])
    counts = rep(0, k+1)
    for (i in 1:(k+1)){
      counts[i] = sum(sample == i-1)
    }
    return(-(sum(counts[2:(k+1)] * log(theo[2:(k+1)])) - length(sample) * log(1 - theo[1])))
  } 
}

pgf_Pareto <- function(c, sample) {
  if(c[1] >= 0.95|| c[1] < 0.01)
    return(1e10)
  else if(c[3]<= c[1])
    return(100000000000)
  else {
    q.x <- function(x){
      q <- rep(0, length(x))
      q <- sapply(x, function(y) { integrate(function(v) beta * exp(-y * v) * (v + 1)^(-beta-1), 0, Inf)[1]$value})
      return(q)
    }
    s <- seq(0.01, 0.99, 0.01)
    p_emperical <- sapply(s, function(y) sum(y ^ sample)/length(sample))
    
    integ <- sapply(s, function(si) {
      integrate(function(y) q.x(y) * (1 - exp(-(1 - si) * y)) * y^(-1 - c[1]), 0, Inf)[1]$value
    })
    p_theoretical <- exp(-c[2] * integ)
    return(sum(abs(p_emperical - p_theoretical))) 
  }
}

