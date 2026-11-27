library("tidyverse")
library("dplyr")
library("fGarch")
library("SubTS")
library("ggplot2")
library("cowplot")


library("tidyr")


library("doParallel")
library("lubridate")
library("fGarch")

setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Data/RawData/EuroUSDJuly24")


files <-list.files()

df <- data.frame()
for(i in files){
  df.new <- read_csv(i, col_names = c("Time", "Ask", "Bid", "AskVolume", "BidVolume"), skip = 1)
  df <- rbind(df, df.new)
}

df <- df[order(df$Time), ]

setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming")

source("High Frequency/Codes/Functions/HighFrequencyFunctions.R")


CleanedData <- Cleaning_High_Frequency(df, 100000)

str(CleanedData)
head(CleanedData)




beginTime_first <- ymd_hms("2024-07-01 03:00:00 GMT")
beginTime_last <- ymd_hms("2024-07-01 11:50:00 GMT")

endTime_first <- ymd_hms("2024-07-01 12:00:00 GMT")
endTime_last <- ymd_hms("2024-07-01 20:50:00 GMT")

increment <- 10 * 60

seq_time_begin <- seq(beginTime_first, beginTime_last, increment)
seq_time_end <- seq(endTime_first, endTime_last, increment)

len_seq <- length(seq_time_begin)

j <- 1

train <- CleanedData[(CleanedData$Time > seq_time_begin[j]) & (CleanedData$Time < seq_time_end[j]), ]
test <- CleanedData[(CleanedData$Time > seq_time_end[j]) & (CleanedData$Time < seq_time_end[j] + increment), ]



jumps_acf <- train$Return[train$Return != 0]

train_acf <- rep(NA, 101)
for(i in 1:101){
  train_acf[i] <- acf(jumps_acf/abs(jumps_acf), lag.max = 100, plot = FALSE)[[1]][[i]]
}




setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Run models/ForPlots")
data_markov <- readRDS("2024-07-01all_markov10.Rdata")
jumps_acf_sim <- data_markov[[2]][[1]]$Data[[1]]$paths$paths[[1]]$jump
sim10_acf <- rep(NA, 101)
for(i in 1:101){
  sim10_acf[i] <- acf(jumps_acf_sim/abs(jumps_acf_sim), lag.max = 100, plot = FALSE)[[1]][[i]]
}


setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Run models/ForPlots")
data_markov <- readRDS("2024-07-01all_markov20.Rdata")
jumps_acf_sim <- data_markov[[2]][[1]]$Data[[1]]$paths$paths[[1]]$jump

sim20_acf <- rep(NA, 101)
for(i in 1:101){
  sim20_acf[i] <- acf(jumps_acf_sim/abs(jumps_acf_sim), lag.max = 100, plot = FALSE)[[1]][[i]]
}


setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Run models/ForPlots")
data_markov <- readRDS("2024-07-01all_markov60.Rdata")
jumps_acf_sim <- data_markov[[2]][[1]]$Data[[1]]$paths$paths[[1]]$jump

sim60_acf <- rep(NA, 101)
for(i in 1:101){
  sim60_acf[i] <- acf(jumps_acf_sim/abs(jumps_acf_sim), lag.max = 100, plot = FALSE)[[1]][[i]]
}





setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Run models/ForPlots")
data_markov <- readRDS("2024-07-01all_markov360.Rdata")
jumps_acf_sim <- data_markov[[2]][[1]]$Data[[1]]$paths$paths[[2]]$jump

sim360_acf <- rep(NA, 101)
for(i in 1:101){
  sim360_acf[i] <- acf(jumps_acf_sim/abs(jumps_acf_sim), lag.max = 100, plot = FALSE)[[1]][[i]]
}






vector1 <- train_acf
vector2 <- sim360_acf


df <- data.frame(
  Category = factor(0:100),  
  train_acf = vector1,
  simulated_360_acf = vector2
)


df_long <- df %>%
  pivot_longer(cols = c(train_acf, simulated_360_acf), names_to = "Variable", values_to = "Value")



n <- length(jumps_acf)
conf_interval <- 1.96 / sqrt(n)



ggplot(df_long, aes(x = Category, y = Value, fill = Variable)) +
  geom_bar(stat = "identity", position = "dodge") +  
  labs(title = "",
       x = "Lag",
       y = "Acf") +
  scale_fill_manual(values = c("train_acf" = "black", "simulated_360_acf" = "darkgray"), name = "") +
  geom_hline(yintercept = conf_interval, linetype = "dashed", color = "blue") +  
  geom_hline(yintercept = -conf_interval, linetype = "dashed", color = "blue") +
  geom_hline(yintercept = 0,color = "black") +
  theme_bw() +
  theme(legend.key.width = unit(10, "mm"),
        legend.position = c(.85, .8),
        legend.justification = c(0, 0),
        legend.box.background = element_blank(),
        legend.background = element_blank(),
        panel.grid.major = element_blank())



ggsave("acf_360.pdf",  width = 600, height = 200, units = c("mm"), 
       path = "/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Pictures/Markov")





























acf(jumps_acf_sim/abs(jumps_acf_sim), lag.max = 100)
















jumps_acf <- train$Return[train$Return != 0]
acf(jumps_acf, lag.max = 100)
a <- jumps_acf/ abs(jumps_acf)
acf(a, lag.max = 100)



calculate_transition_matrix(a)



setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Run models/ForPlots")

data_markov <- readRDS("2024-07-01all_markov10.Rdata")




jumps_acf_sim <- data_markov[[2]][[1]]$Data[[1]]$paths$paths[[1]]$jump
acf(jumps_acf_sim/abs(jumps_acf_sim), lag.max = 100)

acf(jumps_acf_sim, lag.max = 100)






cor(jumps_acf[1: length(jumps_acf)-1], jumps_acf[2:length(jumps_acf)])


acf(jumps_acf/abs(jumps_acf))


acf_values_jumps <- acf(jumps_acf, lag.max = 100, plot = FALSE)

acf_data_jumps <- data.frame(
  Lag = as.numeric(acf_values_jumps$lag),
  ACF = acf_values_jumps$acf
)

n <- length(res.stand)
conf_interval <- 1.96 / sqrt(n)


ggplot(acf_data_jumps, aes(x = Lag, y = ACF)) +
  geom_bar(stat = "identity", fill = "black", width = 0.4) +
  geom_hline(yintercept = conf_interval, linetype = "dashed", color = "blue") +  
  geom_hline(yintercept = -conf_interval, linetype = "dashed", color = "blue") +
  geom_hline(yintercept = 0,color = "black") +
  theme_bw() +
  theme(
    legend.key.width = unit(0, "mm"),
    legend.position = c(0.66, 0.7),
    legend.justification = c(0, 0),
    legend.box.background = element_blank(),
    legend.background = element_blank(),
    panel.grid.major = element_blank()
  ) +
  xlab("Lag") +
  ylab("Jumps ACF") 


ggsave("AcfJumps.pdf",  width = 200, height = 200, units = c("mm"), 
       path = "/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Pictures/Dissertation")








jumps_acf <- train$Return[train$Return != 0]^2

acf(jumps_acf, lag.max = 100)


acf_values_jumps <- acf(jumps_acf, lag.max = 100, plot = FALSE)

acf_data_jumps <- data.frame(
  Lag = as.numeric(acf_values_jumps$lag),
  ACF = acf_values_jumps$acf
)

n <- length(res.stand)
conf_interval <- 1.96 / sqrt(n)


ggplot(acf_data_jumps, aes(x = Lag, y = ACF)) +
  geom_bar(stat = "identity", fill = "black", width = 0.4) +
  geom_hline(yintercept = conf_interval, linetype = "dashed", color = "blue") +  
  geom_hline(yintercept = -conf_interval, linetype = "dashed", color = "blue") +
  geom_hline(yintercept = 0,color = "black") +
  theme_bw() +
  theme(
    legend.key.width = unit(0, "mm"),
    legend.position = c(0.66, 0.7),
    legend.justification = c(0, 0),
    legend.box.background = element_blank(),
    legend.background = element_blank(),
    panel.grid.major = element_blank()
  ) +
  xlab("Lag") +
  ylab("Squared Jumps ACF") 


ggsave("AcfSquaredJumps.pdf",  width = 200, height = 200, units = c("mm"), 
       path = "/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Pictures/Dissertation")

















