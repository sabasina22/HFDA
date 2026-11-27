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
CleanedData <- read_csv(Files[3])


head(CleanedData)

distribution_time_list <- c(#"bootsrap",
                            #"CTS",
                            "exp"#,
                            #"gamma"
)

distribution_jumps_list <- c(#"PoissonTweedie"#,
  #"Pareto",
  #"DiscreteStable",
  "Poisson"#,
  #"NegativeBinomial"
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
  "2024-07-15"#,
  #"2024-07-16"#,
  #"2024-07-17",
  #"2024-07-18",
  #"2024-07-19"#,
  #"2024-07-22",
  #"2024-07-23",
  #"2024-07-24"#,
  #"2024-07-25"#,
  #"2024-07-26"
)



setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/Codes_Run_models")



for(inc_min in c(10, 20, 60)){
  
  
  for(t in days_seq){
    
    char_beginTime_first <- paste(t, " 03:00:00 GMT", sep = "")
    char_beginTime_last <- paste(t, " 11:50:00 GMT", sep = "")

    
    char_endTime_first <- paste(t, " 12:00:00 GMT", sep = "")
    char_endTime_last <- paste(t, " 20:50:00 GMT", sep = "")

    
    beginTime_first <- ymd_hms(char_beginTime_first)
    beginTime_last <- ymd_hms(char_beginTime_last)
    
    endTime_first <- ymd_hms(char_endTime_first)
    endTime_last <- ymd_hms(char_endTime_last)
    
    
    increment <- inc_min * 60
    
    seq_time_begin <- seq(beginTime_first, beginTime_last, increment)
    seq_time_end <- seq(endTime_first, endTime_last, increment)
    
    len_seq <- length(seq_time_begin)
    
    
    allModels <- list()
    allmodels_index <- 1
    
    
    
    
    for(distribution_time in distribution_time_list){
      for(distribution_jumps in distribution_jumps_list){
        
        
        allData <- list()
        allDataIndex <- 1
        numberOfVaR <- c()
        
        for(j in 1:len_seq){
          
          train <- CleanedData[(CleanedData$datetime > seq_time_begin[j]) & (CleanedData$datetime < seq_time_end[j]), ]
          test <- CleanedData[(CleanedData$datetime > seq_time_end[j]) & (CleanedData$datetime < seq_time_end[j] + increment), ]
          
          #print(test, n = 1000)
          
          source("HighFrequencyFunctions.R")
          returns <- Returns_High_Frequency(train)
          arrivalTimes <- round(
            Interarival_High_Frequency(train)$interarivalTimes[3:length(Interarival_High_Frequency(train)$interarivalTimes)], 
            digits = 3
          )
          #print(arrivalTimes)
          
          #print(j)
          source("samplePath.R")
          m <- 5000
          paths <- samplePath_iid(m, increment, returns, distribution_jumps, arrivalTimes, distribution_time)
          
          p_0 <- test$Pure[1]
          
          rates <- rep(NA, m)
          for (i in 1:m) {
            rates[i] <- tail(cumsum(c(p_0, paths$paths[[i]]$jump[1:(length(paths$paths[[i]]$jump) - 1)])), n = 1)
          }
          
          VaR <- quantile(rates, 0.05)[[1]]
          observed <- tail(test$Pure, n = 1)
          
          numberOfVaR <- append(numberOfVaR, ifelse(VaR >= observed, 1, 0))
          
          

          
          allData[[allDataIndex]] <- list(
            #"paths" = paths,
            "jump_par" = paths$jump_par, 
            "time_par" = paths$innovations_fit, 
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
        allModels[[allmodels_index]] <- list("Data" = allData, "dist_time" = distribution_time, "dist_jump" = distribution_jumps, "numberOfVaR" = numberOfVaR)
        allmodels_index <- allmodels_index  +  1
      }
    }
    outname <- paste("for", "/", t, "NB", as.character(inc_min),".Rdata", sep = "") 
    saveRDS(allModels, file = outname)
  }
}



#ddd <- readRDS(file = "PoissonTweedie20/2024-07-01poissonTweedie_10_05.Rdata")








