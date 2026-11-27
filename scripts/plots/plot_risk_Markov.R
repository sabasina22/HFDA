library("tidyverse")
library("dplyr")
library("fGarch")
library("SubTS")
library("ggplot2")
library("cowplot")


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

# 
# setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Run models/ForPlots")
# allModels <- readRDS("2024-07-01all_markov10.Rdata")


setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Codes_plots/SimulatedForPlot/Markov")
allModels <- readRDS("2024-07-01_allModels_markov_10.Rdata")
# setwd("/Volumes/My Passport/Study/High Frequency Financial models/untitled folder/PoissonTweedie10")
# 
# allModels <- readRDS("2024-07-01poissonTweedie_10.Rdata")
  
  
# data <- allModels[[2]][[1]]$Data[[1]]
# 
# 
# 
# 
# saveRDS(data, file = "poissonTweedie05.Rdata")
# 
# 
# 
# 
# 
# 
# allModels <-readRDS("poissonTweedie05.Rdata")



j <- 1
test <- CleanedData[(CleanedData$Time > seq_time_end[j]) & (CleanedData$Time < seq_time_end[j] + increment), ]


i <- 2
k <- 1
    



p <- ggplot() +
  geom_step(aes(x = test$Time, y = test$Pure),
            color = "black", linetype = "solid", linewidth = 1.5, alpha = 1, show.legend = F) 

for (l in 1:15) {
  x_values <- seq_time_end[1] + cumsum(c(0, allModels[[i]][[k]]$Data[[1]]$paths$paths[[l]]$times))
  y_values <- test$Pure[1] + cumsum(c(0, allModels[[i]][[k]]$Data[[1]]$paths$paths[[l]]$jump))
  point_value <- allModels[[i]][[k]]$Data[[1]]$rates[l]
  
  p <- p + geom_step(data = data.frame(x = x_values, y = y_values), 
                     aes(x = x, y = y),
                     color = "gray", linetype = "solid", linewidth = 0.5, alpha = 1, show.legend = F)
  
  p <- p + geom_point(data = data.frame(x = tail(test$Time, n = 1), y = point_value),
                      aes(x = x, y = y),
                      color = "gray", shape = 4, size = 4)
}

p <- p + 
  geom_step(aes(x = test$Time, y = test$Pure),
            color = "black", linetype = "solid", linewidth = 1.5, alpha = 1, show.legend = F) +
  geom_point(aes(x = tail(test$Time, n = 1),
                 y = allModels[[1]][[1]]$Data[[1]]$observed, shape = "Observed value", color = "Observed value"),
              size = 4, show.legend = T) +
 
  geom_point(data = data.frame(x = tail(test$Time, n = 1), y = allModels[[i]][[k]]$Data[[1]]$VaR),
             aes(x = x, y = y, color = "VaR", shape = "VaR"),
              size = 4, show.legend = T) + 
  
  
  # geom_point(data = data.frame(x = tail(test$Time, n = 1), y = mean(allModels[[i]][[k]]$Data[[1]]$rates[allModels[[i]][[k]]$Data[[1]]$rates <= allModels[[i]][[k]]$Data[[1]]$VaR])),
  #            aes(x = x, y = y,  color = "ES", shape = "ES"),
  #            size = 4, show.legend = T) + 
  
  geom_vline(xintercept = tail(test$Time, n = 1), 
             alpha = 0.6, color = "red", linetype = "dashed") +
  
  scale_colour_manual(name = "",
                      values = c("Observed value" = "black",
                                 "VaR" = "darkred"#,
                                 #"ES" = "darkgreen"
                                 
                      )) +
  scale_shape_manual(name = "",
                     values = c("Observed value" = 15,
                                "VaR" = 16#,
                                #"ES" = 17
                     )) +



  theme_bw() +
  theme(legend.key.width = unit(10, "mm"),
        legend.position = c(0, 0),
        legend.justification = c(0, 0),
        legend.box.background = element_blank(),
        legend.background = element_blank(),
        panel.grid.major = element_blank()) +
  xlab("Time") +
  ylab("Pure-mid price")

# Display the plot
print(p)





ggsave("15samplePath.pdf",  width = 400, height = 200, units = c("mm"), 
       path = "/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/plots/Markov/OtherPlots")














ggplot() + 
  geom_density( aes(x = allModels[[i]][[k]]$Data[[1]]$rates)
                ,color = "black", linetype = "solid", adjust= 1, alpha = 0.1,  show.legend = F) +
  geom_point(data = data.frame(x = allModels[[i]][[k]]$Data[[1]]$VaR, y = 0),
             aes(x = x, y = y, color = "VaR" , shape = "VaR" ),
             size = 4) + 
  # geom_point(data = data.frame(x = mean(allModels[[i]][[k]]$Data[[1]]$rates[allModels[[i]][[k]]$Data[[1]]$rates <= allModels[[i]][[k]]$Data[[1]]$VaR]), y = 0),
  #            aes(x = x, y = y, color = "ES", shape = "ES"),
  #            size = 4) + 
  geom_point(data = data.frame(x = allModels[[1]][[1]]$Data[[1]]$observed, y = 0),
             aes(x = x, y = y, color = "Observed value", shape = "Observed value"),
             size = 4) + 
  geom_hline(yintercept = 0) +
  
  scale_colour_manual(name = "",
                      values = c("Observed value" = "black",
                                 "VaR" = "darkred"#,
                                 #"ES" = "darkgreen"
                                 
                      )) +
  scale_shape_manual(name = "",
                        values = c("Observed value" = 15,
                                   "VaR" = 16#,
                                   #"ES" = 17
                        )) +
  
  
  theme_bw() + 
  theme( legend.key.width = unit(10, "mm"),
         legend.position = c(0,.1),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(), 
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlab("Pure-mid price") + 
  ylab("probability") 


ggsave("densitySimulated.pdf",  width = 200, height = 200, units = c("mm"), 
       path = "/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/plots/Markov/OtherPlots")








setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Codes_plots/SimulatedForPlot/Markov")
allModels <- readRDS("2024-07-01_CTS_PT_Model_markov_allday_10.Rdata")





times <- seq_time_end + increment
observed <- rep(NA, len_seq)
VaR_e <- rep(NA, len_seq)
ES_e <- rep(NA, len_seq)
ex_e <- rep(NA, len_seq)

i <- 1
k <- 1

for(u in 1:len_seq){
  # test <- CleanedData[(CleanedData$Time > seq_time_end[u]) & (CleanedData$Time < seq_time_end[u] + increment), ]
  # times[u] <- tail(test$Time, n = 1)
  observed[u] <- allModels[[i]][[k]]$Data[[u]]$observed
  VaR_e[u] <- allModels[[i]][[k]]$Data[[u]]$VaR
  ES_e[u] <- mean(allModels[[i]][[k]]$Data[[u]]$rates[allModels[[i]][[k]]$Data[[u]]$rates <= allModels[[i]][[k]]$Data[[u]]$VaR])
  ex_e[u] <- ifelse(allModels[[i]][[k]]$Data[[u]]$observed < allModels[[i]][[k]]$Data[[u]]$VaR, 1, 0)
}


ggplot() + 
  geom_line( aes(x = times, y = observed, color = "Observed value", linetype = "Observed value")
                , alpha = 1,  show.legend = T) +
  geom_line( aes(x = times, y = VaR_e, color = "VaR", linetype = "VaR")
             ,  alpha = 1,  show.legend = T) +
  # geom_line( aes(x = times, y = ES_e, color = "ES", linetype = "ES")
  #            ,  alpha = 1,  show.legend = T) +
  geom_point( aes(x = times, y = observed, color = "Observed value")
             , alpha = 1,  show.legend = F) +
  geom_point( aes(x = times, y = VaR_e, color = "VaR")
             ,  alpha = 1,  show.legend = F) +
  # geom_point( aes(x = times, y = ES_e, color = "ES")
  #            ,  alpha = 1,  show.legend = F) +
  geom_point(aes(x = times[ex_e == 1], y = rep(max(observed)+50, length(observed))[ex_e == 1]), color = "Darkred", shape = 6, size = 3, show.legend = F) + 
  scale_colour_manual(name = "",
                      values = c("Observed value" = "black",
                                 "VaR" = "darkred"#,
                                 #"ES" = "darkgreen"
                                 
                      )) +
  scale_linetype_manual(name = "",
                        values = c("Observed value" = "solid",
                                   "VaR" = "dotdash"#,
                                   #"ES" = "dotted"
                        )) +
  theme_bw() + 
  theme( legend.key.width = unit(10, "mm"),
         legend.position = c(0,0),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(), 
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlab("Time") + 
  ylab("Pure-mid price") 


ggsave("exceptions.pdf",  width = 200, height = 200, units = c("mm"), 
       path = "/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/plots/Markov/OtherPlots")




