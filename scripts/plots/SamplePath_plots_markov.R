library("tidyverse")
library("dplyr")
library("fGarch")
library("SubTS")
library("ggplot2")
library("cowplot")


library("doParallel")
library("lubridate")
library("fGarch")



setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/RawData/EURUSD_July24")


files <-list.files()

df <- data.frame()
for(i in files){
  df.new <- read_csv(i, col_names = c("Time", "Ask", "Bid", "AskVolume", "BidVolume"), skip = 1)
  df <- rbind(df, df.new)
}

df <- df[order(df$Time), ]

setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming")

source("High Frequency/Codes/Functions/HighFrequencyFunctions.R")


CleanedData <- Cleaning_High_Frequency(df, 100000)

str(CleanedData)
head(CleanedData)



# #not iid
# beginTime_first <- ymd_hms("2024-07-01 03:00:00 GMT")
# beginTime_last <- ymd_hms("2024-07-01 11:50:00 GMT")
#
# endTime_first <- ymd_hms("2024-07-01 12:00:00 GMT")
# endTime_last <- ymd_hms("2024-07-01 20:50:00 GMT")
#
# increment <- 10 * 60
#
# seq_time_begin <- seq(beginTime_first, beginTime_last, increment)
# seq_time_end <- seq(endTime_first, endTime_last, increment)
#
# len_seq <- length(seq_time_begin)
#
#
#
#
# setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Codes_plots/SimulatedForPlot")
# allModels <- readRDS("2024-07-01all10.Rdata")
#








#iid
beginTime_first <- ymd_hms("2024-07-01 03:00:00 GMT")
beginTime_last <- ymd_hms("2024-07-01 11:50:00 GMT")

endTime_first <- ymd_hms("2024-07-01 12:00:00 GMT")
endTime_last <- ymd_hms("2024-07-01 20:50:00 GMT")

increment <- 10 * 60

seq_time_begin <- seq(beginTime_first, beginTime_last, increment)
seq_time_end <- seq(endTime_first, endTime_last, increment)

len_seq <- length(seq_time_begin)

# setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Run models/ForPlots")
# allModels <- readRDS("2024-07-01all_markov10.Rdata")



setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/Codes_plots/SimulatedForPlot/Markov")
allModels <- readRDS("2024-07-01_allModels_markov_10.Rdata")





j <- 1
test <- CleanedData[(CleanedData$Time > seq_time_end[j]) & (CleanedData$Time < seq_time_end[j] + increment), ]

model_number <- 5
model_number_2 <- 2

for(i in 1:4){
  for(j in 1:5){
    ggplot() +
      geom_step(aes(x = test$Time, y = test$Pure, color = "observed path", linetype = "observed path", linewidth = "observed path",),
                alpha = 1, show.legend = T) +
      #geom_point(aes(x = tail(test$Time, n=1), y = tail(test$Pure,n=1))) +
      geom_point(aes(x = tail(test$Time, n=1), y = allModels[[i]][[1]]$Data[[1]]$observed), shape = 4, size = 4) +

      geom_step(aes(x = seq_time_end[1] +  cumsum(c(0,allModels[[i]][[j]]$Data[[1]]$paths$paths[[model_number]]$times)),
                    y = test$Pure[1] +  cumsum(c(0, allModels[[i]][[j]]$Data[[1]]$paths$paths[[model_number]]$jump)),
                    color = "sample path 1", linetype = "sample path 1", linewidth = "sample path 1"),
                alpha = 1, show.legend = T) +
      geom_step(aes(x = seq_time_end[1] +  cumsum(c(0,allModels[[i]][[j]]$Data[[1]]$paths$paths[[model_number_2]]$times)),
                    y = test$Pure[1] +  cumsum(c(0, allModels[[i]][[j]]$Data[[1]]$paths$paths[[model_number_2]]$jump)),
                    color = "sample path 2", linetype = "sample path 2", linewidth = "sample path 2"),
                alpha = 1, show.legend = T) +

      geom_point(aes(x = tail(test$Time, n=1), y = allModels[[i]][[j]]$Data[[1]]$rates[model_number ]), color = "darkred", shape = 4, size = 4) +
      geom_point(aes(x = tail(test$Time, n=1), y = allModels[[i]][[j]]$Data[[1]]$rates[model_number_2]), color = "darkgreen", shape = 4, size = 4) +


      geom_vline(xintercept = tail(test$Time, n=1), alpha = 0.6, color = "red", linetype = "dashed") +


      scale_colour_manual(name = "",
                          values = c("observed path" = "black",
                                     "sample path 1" = "darkred",
                                     "sample path 2" = "darkgreen"

                          )) +
      scale_linetype_manual(name = "",
                            values = c("observed path" = "solid",
                                       "sample path 1" = "solid",
                                       "sample path 2" = "solid"
                            )) +
      scale_linewidth_manual(name = "",
                             values = c("observed path" = 1.2,
                                        "sample path 1" = 0.5,
                                        "sample path 2" = 0.5
                             )) +
      theme_bw() +
      theme(
        legend.key.width = unit(10, "mm"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16),
        legend.position = c(0.05, 0.04),
        legend.justification = c(0, 0),
        #legend.box.background = element_rect(color = "black", fill = "white", size = 0.5),
        legend.background = element_blank(),
        panel.grid.major = element_blank()
      ) +
      xlab("Time") +
      ylab("Pure-mid price") + 
      ylim(107400, 107600)

    nameOfPlot <- paste("samplePath", allModels[[i]][[j]]$dist_time, allModels[[i]][[j]]$dist_jump, "_Markov.pdf", sep="")
    ggsave(nameOfPlot,  width = 400, height = 200, units = c("mm"),
           path = "/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/plots/Markov/SamplePaths")

  }
}














