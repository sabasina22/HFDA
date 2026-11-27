



library("tidyverse")

setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/VarianceCheck/Markov/poissonTweedie20")

files <-list.files()


#
# data_sample <- readRDS(files[1])
#
#
# # i is for time distribution
# for(i in 1:3){
#   print(data_sample[[1]][[i]][[1]]$dist_time)
# }
#
#
# # j in for jump distribution
# for(j in 1:1){
#   print(data_sample[[1]][[1]][[j]]$dist_jump)
# }
#
#
#
# # k is for the days
# for(k in 1:4){
#   print(data_sample[[k]][[1]][[1]]$Data[[1]]$beginTime)
# }
#





j <- 1
allData50 <- list()





for(R in 1:50){

  data_day <- readRDS(files[R])

  alldists <- list()


  #for different time distributions
  for(i in 1:3){

    exceptions_day <- list()

    for(day in 1:4){
      n <- length(data_day[[day]][[i]][[j]]$Data)

      exceptions01 <- rep(NA, n)
      exceptions025 <- rep(NA, n)
      exceptions05 <- rep(NA, n)
      exceptions10 <- rep(NA, n)

      for(t in 1:n){
        exceptions01[t]  <- ifelse(quantile(data_day[[day]][[i]][[j]]$Data[[t]]$rates, 0.01)[[1]] > data_day[[day]][[i]][[j]]$Data[[t]]$observed, 1, 0)
        exceptions025[t]  <- ifelse(quantile(data_day[[day]][[i]][[j]]$Data[[t]]$rates, 0.025)[[1]] > data_day[[day]][[i]][[j]]$Data[[t]]$observed, 1, 0)
        exceptions05[t]  <- ifelse(quantile(data_day[[day]][[i]][[j]]$Data[[t]]$rates, 0.05)[[1]] > data_day[[day]][[i]][[j]]$Data[[t]]$observed, 1, 0)
        exceptions10[t]  <- ifelse(quantile(data_day[[day]][[i]][[j]]$Data[[t]]$rates, 0.10)[[1]] > data_day[[day]][[i]][[j]]$Data[[t]]$observed, 1, 0)
      }

      ex.rates01 <- sum(exceptions01 == 1)/length(exceptions01)
      ex.rates025 <- sum(exceptions025 == 1)/length(exceptions025)
      ex.rates05 <- sum(exceptions05 == 1)/length(exceptions05)
      ex.rates10 <- sum(exceptions10 == 1)/length(exceptions10)

      exceptions_day[[day]] <-list(
        "ex.rates01" = ex.rates01,
        "ex.rates025" = ex.rates025,
        "ex.rates05" = ex.rates05,
        "ex.rates10" = ex.rates10
      )
    }
    alldists[[i]] <- list("exceptions_day" = exceptions_day,
                          "dist" = data_day[[day]][[i]][[j]]$dist_time)
  }
  allData50[[R]] <- alldists
}


# data_sample <- readRDS(files[10])
#
#
# quantile(data_sample[[1]][[1]][[1]]$Data[[1]]$rates,, 0.05)[[1]]
# data_sample[[1]][[1]][[1]]$Data[[1]]$observed
#
#
#
#
#
# allData50[[10]][[1]]$exceptions_day[[1]]$ex.rates05
#
#
#
#
#
#
# for(i in 1:50){
#   print(allData50[[i]][[1]]$exceptions_day[[4]]$ex.rates025  )
# }
#
# for(i in 1:3){
#   print(allData50[[50]][[i]]$dist)
# }










days <- rep(c(15,18,23,25), 3)
level_01 <- rep(0.01, 12)
level_025 <- rep(0.025, 12)
level_05 <- rep(0.05, 12)
level_10 <- rep(0.10, 12)

dist <- c()

sd_0.01 <- c()
mean_0.01 <- c()

sd_0.025 <- c()
mean_0.025 <- c()

sd_0.05 <- c()
mean_0.05 <- c()

sd_0.10 <- c()
mean_0.10 <- c()



for(j in 1:3){

  #dist <- append(dist, allData50[[50]][[j]]$dist)

  for(day in 1:4){
    dist <- append(dist, allData50[[50]][[j]]$dist)


    ex01 <- rep(NA, 50)
    ex025 <- rep(NA, 50)
    ex05 <- rep(NA, 50)
    ex10 <- rep(NA, 50)

    for(i in 1:50){
      ex01[i] <- allData50[[i]][[j]]$exceptions_day[[day]]$ex.rates01
      ex025[i] <-allData50[[i]][[j]]$exceptions_day[[day]]$ex.rates025
      ex05[i] <- allData50[[i]][[j]]$exceptions_day[[day]]$ex.rates05
      ex10[i] <- allData50[[i]][[j]]$exceptions_day[[day]]$ex.rates10
    }

    sd_0.01 <- append(sd_0.01, round(sd(ex01), digits = 4))
    mean_0.01 <- append(mean_0.01, round(mean(ex01), digits = 4))

    sd_0.025 <- append(sd_0.025, round(sd(ex025), digits = 4))
    mean_0.025 <- append(mean_0.025, round(mean(ex025), digits = 4))

    sd_0.05 <- append(sd_0.05, round(sd(ex05), digits = 4))
    mean_0.05 <- append(mean_0.05, round(mean(ex05), digits = 4))

    sd_0.10 <- append(sd_0.10, round(sd(ex10), digits = 4))
    mean_0.10 <- append(mean_0.10, round(mean(ex10), digits = 4))

  }
}

seperator <- rep("&", 12)

df <- data.frame("dist" = dist,
                 "seperator" = seperator,
                 "day" = days,
                 "seperator" = seperator,

                 "level_01" = level_01,
                 "seperator" = seperator,
                 "mean_01" = mean_0.01,
                 "seperator" = seperator,
                 "sd_01" = sd_0.01,
                 "seperator" = seperator,

                 "level_025" = level_025,
                 "seperator" = seperator,
                 "mean_025" = mean_0.025,
                 "seperator" = seperator,
                 "sd_025" = sd_0.025,
                 "seperator" = seperator,

                 "level_05" = level_05,
                 "seperator" = seperator,
                 "mean_05" = mean_0.05,
                 "seperator" = seperator,
                 "sd_05" = sd_0.05,
                 "seperator" = seperator,


                 "level_10" = level_10,
                 "seperator" = seperator,
                 "mean_10" = mean_0.10,
                 "seperator" = seperator,
                 "sd_10" = sd_0.10

)



df

write_csv(df , file = paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/plots/Markov/Variance/","variance_analysisPT20.csv"))







var <- rep(NA, 50)
for(i in 1:50){
  print(allData50[[i]][[1]]$exceptions_day[[2]]$ex.rates01)
  var[i]  <-  allData50[[i]][[1]]$exceptions_day[[2]]$ex.rates01
}






mean(var)

sd(var)

