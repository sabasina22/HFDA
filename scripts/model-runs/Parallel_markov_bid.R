#devtools::install_github("sina-22/HFDA")
#library("HFDA")

library("tidyverse")
library("dplyr")
library("fGarch")
library("SubTS")
library("ggplot2")
library("cowplot")
library("doParallel")
library("lubridate")


setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/Clean_data")
Files <-list.files()
Files[2]
CleanedData <- read_csv(Files[2])

head(CleanedData)

distribution_time_list <- c("bootsrap",
                            "CTS",
                            "exp",
                            "gamma"
                            )

distribution_jumps_list <- c(#"PoissonTweedie"#,
                             #"Pareto",
                             #"DiscreteStable",
                             #"Poisson"#,
                             "NegativeBinomial"
)

days_seq <- c(#"2024-07-01"#,
              # "2024-07-02",
              # "2024-07-03",
              # "2024-07-04",
              # "2024-07-05",
              # "2024-07-08",
              # "2024-07-09",
              # "2024-07-10",
              # "2024-07-11",
              # "2024-07-12",
              "2024-07-15",
              "2024-07-16",
              "2024-07-17",
              "2024-07-18",
              "2024-07-19",
              "2024-07-22",
              "2024-07-23",
              "2024-07-24",
              "2024-07-25",
              "2024-07-26"
)



setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/Codes_Run_models")


for(inc_min in c(10, 20, 60)){
  

  for(ti in days_seq){
    
    # #9 hours
    char_beginTime_first <- paste(ti, " 03:00:00 UTC", sep = "")
    char_beginTime_last <- paste(ti, " 11:50:00 UTC", sep = "")

    char_endTime_first <- paste(ti, " 12:00:00 UTC", sep = "")
    char_endTime_last <- paste(ti, " 20:50:00 UTC", sep = "")
    
    
    beginTime_first <- ymd_hms(char_beginTime_first)
    beginTime_last <- ymd_hms(char_beginTime_last)
    
    endTime_first <- ymd_hms(char_endTime_first)
    endTime_last <- ymd_hms(char_endTime_last)
    

    increment <- inc_min * 60
    
    seq_time_begin <- seq(beginTime_first, beginTime_last, increment)
    seq_time_end <- seq(endTime_first, endTime_last, increment)
    
    len_seq <- length(seq_time_begin)
    #len_seq <- length(seq_time_end)
    
    allModels <- list()
    
     num_cores <- detectCores() - 1
     cl <- makeCluster(num_cores)
     registerDoParallel(cl)

    allModels <- foreach(distribution_time = distribution_time_list, #.combine = 'c',
                         .packages = c('lubridate', 'fGarch', 'SubTS')) %:%
      foreach(distribution_jumps = distribution_jumps_list, #.combine = 'c',
              .packages = c('lubridate', 'fGarch', 'SubTS')) %dopar% {
                
                allData <- list()
                allDataIndex <- 1
                numberOfVaR <- c()
                
                for(j in 1:len_seq){
                  
                  train <- CleanedData[(CleanedData$datetime > seq_time_begin[j]) & (CleanedData$datetime < seq_time_end[j]), ]
                  test <- CleanedData[(CleanedData$datetime > seq_time_end[j]) & (CleanedData$datetime < seq_time_end[j] + increment), ]
                  
                  source("HighFrequencyFunctions.R")
                  returns <- Returns_High_Frequency(train)
                  
                  arrivalTimes <- round(
                    Interarival_High_Frequency(train)$interarivalTimes[3:length(Interarival_High_Frequency(train)$interarivalTimes)], 
                    digits = 3
                  )
                  
                  source("SamplePath.R")
                  m <- 5000
                  paths <- samplePath_markov(m, increment, returns, distribution_jumps, arrivalTimes, distribution_time)
                  
                  p_0 <- test$BidTick[1]
                  
                  rates <- rep(NA, m)
                  for (i in 1:m) {
                    rates[i] <- tail(cumsum(c(p_0, paths$paths[[i]]$jump[1:(length(paths$paths[[i]]$jump) - 1)])), n = 1)
                  }
                  
                  VaR <- quantile(rates, 0.05)[[1]]
                  observed <- tail(test$BidTick, n = 1)
                  
                  numberOfVaR <- append(numberOfVaR, ifelse(VaR >= observed, 1, 0))
                  
                  garch_par <- rep(NA, 3)
                  
                  garch_par[1] <- paths$garch$alpha0
                  garch_par[2] <- paths$garch$alpha1
                  garch_par[3] <- paths$garch$beta1
                  
                  allData[[allDataIndex]] <- list(
                    #"paths" = paths,
                    "garch" = garch_par,
                    "jump_par" = paths$jump_par, 
                    "time_par" = paths$innovations_fit, 
                    "Markov_probs" = paths$Markov_probs,
                    "rates" = rates,
                    "VaR" = VaR,
                    "observed" = observed,
                    "beginTime" = seq_time_begin[j],
                    "endTime" = seq_time_end[j]#,
                    #"train" = train,
                    #"test" = test,
                    #"arrivalTimes" = arrivalTimes
                  )
                  allDataIndex <- allDataIndex + 1
                }
                list("Data" = allData, "dist_time" = distribution_time, "dist_jump" = distribution_jumps, "numberOfVaR" = numberOfVaR)
              }
    outname <- paste("BID_GBPUSD", "/", ti, "_bidPrice_GBP_USD_", "NegativeBinomial", as.character(inc_min),".Rdata", sep = "") 
    saveRDS(allModels, file = outname)

    stopCluster(cl)
  }
}










