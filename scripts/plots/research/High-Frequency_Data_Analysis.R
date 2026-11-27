library("ggplot2")
library("tidyverse")
library("moments")
library("fGarch")
library("SubTS")

setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/Clean_data")
Files <-list.files()
CleanedData <- read_csv(Files[5])

currency <- "USDJPY2/"
pathToSavePlots <- paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Plots/Data_Analysis/", currency)

monthOfPlot <- "JULY"
yearOfPlot <- "2024"

PlotSpecifics <- paste0(monthOfPlot, "_", yearOfPlot, "_")

dir.create(pathToSavePlots)




#plots hourly bid, ask and puremid prices between beginTime to lastTime 
beginTime <- ymd_hms("2024-07-01 00:00:00 GMT")
endTime <- ymd_hms("2024-07-01 01:00:00 GMT")
lastTime <- ymd_hms("2024-07-31 24:00:00 GMT") #"2024-04-28 23:59:38.388 GMT"
increment <- 60*60

dir.create(paste0(pathToSavePlots , PlotSpecifics, "Hourly"))

while(endTime < lastTime){
  train <- CleanedData[(CleanedData$datetime > beginTime) & (CleanedData$datetime < endTime), ]
  ggplot() +
    geom_step(aes(x = train$datetime, y = train$AskTick, color= "Ask", linetype = "Ask"), alpha = .7, show.legend = T) +
    geom_step(aes(x = train$datetime, y = train$BidTick, color = "Bid", linetype ="Bid"), alpha = .7, show.legend = T) +
    geom_step(aes(x = train$datetime, y = train$Pure, color = "Pure-mid", linetype ="Pure-mid"), alpha = 1, show.legend = T) +
    scale_colour_manual(name = "",
                        values = c("Ask" = "darkblue",
                                   "Bid" = "darkgreen",
                                   "Pure-mid" = "darkred")) +
    scale_linetype_manual(name = "",
                          values = c("Ask" = "dashed",
                                     "Bid" = "dotdash",
                                     "Pure-mid" = "solid")) +
    theme_bw() +
    theme( legend.key.width = unit(10, "mm"),
           legend.position = c(0,0),
           legend.justification = c(0, 0),
           legend.box.background = element_blank(),
           legend.background = element_blank(),
           panel.grid.minor = element_blank()) +
    xlim(train$datetime[1] - 300, train$datetime[1] + increment) +
    xlab("datetime") +
    ylab("Price ")
  name <- paste0(toString(train$datetime[1]), ".pdf")
  ggsave(name, width = 400, height = 200, units = c("mm"),
         path = paste0(pathToSavePlots, PlotSpecifics, "Hourly"))
  beginTime <- beginTime + increment
  endTime <- endTime + increment
}



#plots 10 mins of data
time_start <- ymd_hms("2024-07-01 03:00:00 GMT")
time_end <- ymd_hms("2024-07-01 03:10:00 GMT")
day1_1min <- CleanedData[(CleanedData$datetime > time_start) & (CleanedData$datetime < time_end),]
ggplot() +
  geom_point(aes(x = day1_1min$datetime, y = day1_1min$BidTick, color ="Bid price", shape = "Bid price"), size = 2, show.legend = T) +
  geom_point(aes(x = day1_1min$datetime, y = day1_1min$AskTick, color = "Ask price", shape = "Ask price"), size = 2, show.legend = T) +
  geom_point(aes(x = day1_1min$datetime, y = day1_1min$Pure, color = "Pure-mid price", shape = "Pure-mid price"),size = 2, show.legend = T) +
  geom_step(aes(x = day1_1min$datetime, y = day1_1min$Pure, color = "Pure-mid price"), color = "pink" , show.legend = T) +
  scale_colour_manual(name = "",
                      values = c("Ask price" = "darkblue",
                                 "Bid price" = "darkgreen",
                                 "Pure-mid price" = "red")) +
  scale_shape_manual(name = "",
                     values = c("Ask price" = 21,
                                "Bid price" = 22,
                                "Pure-mid price" = 20)) +
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0,0),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.minor = element_blank(),
         legend.title = element_text(size = 16),
         legend.text = element_text(size = 14)
  ) +
  xlab("Time (seconds)") +
  ylab("Price in Ticks")

dir.create(paste0(pathToSavePlots, PlotSpecifics, "10mins"))
ggsave("10mins.pdf", width = 400, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "10mins"))



#######################################################################################################################################################
# intensity of price changes in one week
dir.create(paste0(pathToSavePlots, PlotSpecifics, "Intensity"))


beginTime <- ymd_hms("2024-07-01 00:00:00 GMT")
endTime <- ymd_hms("2024-07-01 01:00:00 GMT")
lastTime <- ymd_hms("2024-07-05 21:00:00 GMT") #"2024-04-28 23:59:38.388 GMT"
increment <- 60*60
time <- c()
counts <- c()
pos <- c()
neg <- c()
sd <- c()
col<- c()
while(endTime < lastTime){
  train <- CleanedData[(CleanedData$datetime > beginTime) & (CleanedData$datetime < endTime), ]
  col <- append(col, day(train$datetime[1]))
  time <- append(time, train$datetime[1])
  counts <- append(counts, sum(train$Return != 0))
  pos <- append(pos, sum(train$Return > 0))
  neg <- append(neg, sum(train$Return < 0))
  sd <- append(sd, sd(train$Pure))
  
  beginTime <- beginTime + increment
  endTime <- endTime + increment
}

max.index <- rep(NA, 5)
min.index <- rep(NA, 5)

for(i in 1:length(max.index)){
  
  max.index[i] <- which(counts == max(counts[col == i]))[1]
  min.index[i] <- which(counts == min(counts[col == i]))[1]
}
ind <- time<ymd_hms("2024-07-05 21:00:00 GMT")

ggplot() +
  geom_point(aes(x = time[ind], y = counts[ind]), color = col[ind], shape =4, size = 2,  show.legend = T) +
  geom_line(aes(x = time[ind], y = counts[ind]), color = col[ind], alpha = 1, linewidth = 1.1,  show.legend = T) +
  annotate("text", x = time[ind][max.index], y=counts[ind][max.index]+100, label = format(time[max.index], "%H:%S")) +
  annotate("text", x = time[ind][min.index], y=counts[ind][min.index]-100, label = format(time[min.index], "%H:%S")) +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0,0),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         
         panel.grid.minor = element_blank()) +
  xlab("Time") +
  ylab("Number of times that pure-mid price changes")

ggsave("intensityInWeek.pdf", width = 400, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Intensity"))


#sd of pure-mid price
ggplot() +
  geom_point(aes(x = time[ind], y = sd[ind]), color = col[ind], shape = col[ind], size = 2,  show.legend = T) +
  geom_line(aes(x = time[ind], y = sd[ind]), color = col[ind], alpha = 0.5, size = 1.1,  show.legend = T) +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0,0),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         
         panel.grid.minor = element_blank()) +
  xlab("Time") +
  ylab("Standard deviatin of pure-mid price")

ggsave("sdPureMid.pdf", width = 400, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics,"Intensity"))


# intensity of price changes in one month
beginTime <- ymd_hms("2024-07-01 00:00:00 GMT")
endTime <- ymd_hms("2024-07-01 01:00:00 GMT")
lastTime <- ymd_hms("2024-07-31 24:00:00 GMT") #"2024-04-28 23:59:38.388 GMT"

increment <- 60*60


time <- c()
counts <- c()
pos <- c()
neg <- c()
sd <- c()

col<- c()

while(endTime < lastTime){
  
  train <- CleanedData[(CleanedData$datetime > beginTime) & (CleanedData$datetime < endTime), ]
  
  col <- append(col, day(train$datetime[1]))
  time <- append(time, train$datetime[1])
  counts <- append(counts, sum(train$Return != 0))
  pos <- append(pos, sum(train$Return > 0))
  neg <- append(neg, sum(train$Return < 0))
  sd <- append(sd, sd(train$Pure))
  
  beginTime <- beginTime + increment
  endTime <- endTime + increment
}


max.index <- rep(NA, 31)
min.index <- rep(NA, 31)

for(i in 1:length(max.index)){
  
  max.index[i] <- which(counts == max(counts[col == i]))[1]
  min.index[i] <- which(counts == min(counts[col == i]))[1]
}


ggplot() +
  geom_point(aes(x = time, y = counts), color = "black", shape = ".", size = 1,  show.legend = T) +
  geom_line(aes(x = time, y = counts), color = "black", alpha = 1, size = 0.7,  show.legend = T) +

  annotate("text", x = time[max.index], y=counts[max.index]+100, label = format(time[max.index], "%H:%S")) +
  annotate("text", x = time[min.index], y=counts[min.index]-100, label = format(time[min.index], "%H:%S")) +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0,0),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.minor = element_blank()) +
  xlab("Time") +
  ylab("Number of times that pure-mid price changes")

ggsave("intensityInMonth.pdf", width = 400, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics,"Intensity"))


#jumps in pure-mid price
ggplot() +
  geom_point(aes(x = day1_1min$datetime[day1_1min$Return != 0], y = day1_1min$Return[day1_1min$Return != 0]), color ="black", size = 2, shape = 3, show.legend = T) +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0,0),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         
         panel.grid.minor = element_blank()) +
  xlab("Time (seconds)") +
  ylab("Jumps")


ggsave("1hourJumps.pdf", width = 400, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics,"Intensity"))


#######################################################################################################################################################
#modeling
dir.create(paste0(pathToSavePlots, PlotSpecifics, "Fitting"))

time_start <- ymd_hms("2024-07-01 03:00:00 GMT")
time_end <- ymd_hms("2024-07-01 12:00:00 GMT")
train <- CleanedData[(CleanedData$datetime > time_start) & (CleanedData$datetime < time_end),]

time_start <- ymd_hms("2024-07-01 12:00:00 GMT")
time_end <- ymd_hms("2024-07-01 12:10:00 GMT")
test <- CleanedData[(CleanedData$datetime > time_start) & (CleanedData$datetime < time_end),]



setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/Codes_Run_models")



source("HighFrequencyFunctions.R")
returns <- Returns_High_Frequency(train)
arrivalTimes <- round(Interarival_High_Frequency(train)$interarivalTimes[3:length(Interarival_High_Frequency(train)$interarivalTimes)], digits = 3)


return_test <- Returns_High_Frequency(test)
arrivalTimes_test <- round(Interarival_High_Frequency(test)$interarivalTimes[3:length(Interarival_High_Frequency(test)$interarivalTimes)], digits = 3)



mean(arrivalTimes)
sd(arrivalTimes)



skewness(arrivalTimes)
kurtosis(arrivalTimes)



distributions <- c("Proportions",
                   "DiscreteStable",
                   #"DiscreteTruncatedStable",
                   #"pRDTS",
                   "PoissonTweedie",
                   #"Exponential",
                   #"BetaPrime",
                   "Pareto",
                   #"M.L.PoissonTweedie",
                   #"M.L.BetaPrime",
                   #"M.L.Pareto",
                   #"M.L.DiscreteStable"#,
                   "Poisson",
                   "NegativeBinomial"
)


positive_dist_all <- list()
negative_dist_all <- list()

positive_par_all <- list()
negative_par_all <- list()



source("LikelihoodFunctions.R")



for(j in 1:length(distributions)){
  
  pos_all <- Par_likelihood(returns$positive, distributions[j])
  positive_dist_all[[distributions[j]]] <- pos_all$dist
  positive_par_all[[distributions[j]]] <- pos_all$parameters
  
  
  neg_all <- Par_likelihood(-1 * returns$negative, distributions[j])
  negative_dist_all[[distributions[j]]] <- neg_all$dist
  negative_par_all[[distributions[j]]] <- neg_all$parameters
  
}


k=max(return_test$positive)

e_pro_po_test <- rep(NA, 200)
for(i in 1:200) {
  e_pro_po_test[i] <- length(which(return_test$positive == i)) / length(return_test$positive)
}


e_pro_po_train <- rep(NA, 200)
for(i in 1:200) {
  e_pro_po_train[i] <- length(which(returns$positive == i)) / length(returns$positive)
}


up <- 8



ggplot() +
  geom_point(aes(x = 1:up, y = e_pro_po_train[1:up], color ="Empirical", shape = "Empirical"),size = 4, alpha = 1, show.legend = T) +
  #geom_point(aes(x = 1:7, y = e_pro_po_test[1:7], color ="Test", shape = "Test"), size =4, alpha = 0.6, show.legend = T) +
  geom_point(aes(x = 1:up, y = positive_dist_all$Pareto[1:up], color ="Zero-Truncated DPTS", shape = "Zero-Truncated DPTS"), alpha = 1, size = 5, show.legend = T) +
  #geom_point(aes(x = 1:5, y = positive_dist_all$BetaPrime[1:5] , color ="zero truncated beta prime tempering", shape = "zero truncated beta prime tempering"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up+0.05, y = positive_dist_all$PoissonTweedie[1:up], color ="Zero-Truncated Poisson Tweedie", shape = "Zero-Truncated Poisson Tweedie"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = positive_dist_all$DiscreteStable[1:up], color ="Zero-Truncated Discrete Stable", shape = "Zero-Truncated Discrete Stable"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = positive_dist_all$Poisson[1:up], color ="Zero-Truncated Poisson", shape = "Zero-Truncated Poisson"), size = 5, show.legend = T) +
  geom_point(aes(x = 1:up-0.05, y = positive_dist_all$NegativeBinomial[1:up], color ="Zero-Truncated Negative Binomial", shape = "Zero-Truncated Negative Binomial"), size = 5, show.legend = T) +
  scale_colour_manual(name = "",
                      values = c("Empirical" = "red",
                                 #"Test" = "blue",
                                 "Zero-Truncated DPTS" = "darkorchid4",
                                 #"zero truncated beta prime tempering" = "tan4",
                                 "Zero-Truncated Poisson Tweedie" = "darkgreen",
                                 "Zero-Truncated Discrete Stable" = "purple4",
                                 "Zero-Truncated Negative Binomial" = "black",
                                 "Zero-Truncated Poisson" = "brown4"#,
                      )) +
  scale_shape_manual(name = "",
                     values = c("Empirical" = 19,
                                #"Test" = 15,
                                "Zero-Truncated DPTS" = 21,
                                #"zero truncated beta prime tempering" = 4,
                                "Zero-Truncated Poisson Tweedie" = 10,
                                "Zero-Truncated Discrete Stable" = 5,
                                "Zero-Truncated Negative Binomial" = 7,
                                "Zero-Truncated Poisson" = 9
                     )) +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0.6,0.75),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlab("") +
  ylab("")

ggsave("DistPosjumps8.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))



ggplot() +
  geom_point(aes(x = 1:up, y = -log10(e_pro_po_train[1:up]), color ="Empirical", shape = "Empirical"),size = 4, alpha = 1, show.legend = T) +
  #geom_point(aes(x = 1:7, y = e_pro_po_test[1:7], color ="Test", shape = "Test"), size =4, alpha = 0.6, show.legend = T) +
  geom_point(aes(x = 1:up, y = -log10(positive_dist_all$Pareto[1:up]), color ="Zero-Truncated DPTS", shape = "Zero-Truncated DPTS"), alpha = 1, size = 5, show.legend = T) +
  #geom_point(aes(x = 1:5, y = positive_dist_all$BetaPrime[1:5] , color ="zero truncated beta prime tempering", shape = "zero truncated beta prime tempering"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up+0.05, y = -log10(positive_dist_all$PoissonTweedie[1:up]), color ="Zero-Truncated Poisson Tweedie", shape = "Zero-Truncated Poisson Tweedie"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = -log10(positive_dist_all$DiscreteStable[1:up]), color ="Zero-Truncated Discrete Stable", shape = "Zero-Truncated Discrete Stable"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = -log10(positive_dist_all$Poisson[1:up]), color ="Zero-Truncated Poisson", shape = "Zero-Truncated Poisson"), size = 5, show.legend = T) +
  geom_point(aes(x = 1:up-0.05, y = -log10(positive_dist_all$NegativeBinomial[1:up]), color ="Zero-Truncated Negative Binomial", shape = "Zero-Truncated Negative Binomial"), size = 5, show.legend = T) +
  scale_colour_manual(name = "",
                      values = c("Empirical" = "red",
                                 #"Test" = "blue",
                                 "Zero-Truncated DPTS" = "darkorchid4",
                                 #"zero truncated beta prime tempering" = "tan4",
                                 "Zero-Truncated Poisson Tweedie" = "darkgreen",
                                 "Zero-Truncated Discrete Stable" = "purple4",
                                 "Zero-Truncated Negative Binomial" = "black",
                                 "Zero-Truncated Poisson" = "brown4"#,
                      )) +
  scale_shape_manual(name = "",
                     values = c("Empirical" = 19,
                                #"Test" = 15,
                                "Zero-Truncated DPTS" = 21,
                                #"zero truncated beta prime tempering" = 4,
                                "Zero-Truncated Poisson Tweedie" = 10,
                                "Zero-Truncated Discrete Stable" = 5,
                                "Zero-Truncated Negative Binomial" = 7,
                                "Zero-Truncated Poisson" = 9
                     )) +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0,0.75),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlab("") +
  ylab("")

ggsave("DistPosjumps_log8.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))








ggplot() +
  geom_point(aes(x = 1:up, y = (e_pro_po_train[1:up]), color ="Empirical", shape = "Empirical"),size = 4, alpha = 1, show.legend = T) +
  #geom_point(aes(x = 1:7, y = e_pro_po_test[1:7], color ="Test", shape = "Test"), size =4, alpha = 0.6, show.legend = T) +
  geom_point(aes(x = 1:up, y = (positive_dist_all$Pareto[1:up]), color ="Zero-Truncated DPTS", shape = "Zero-Truncated DPTS"), alpha = 1, size = 5, show.legend = T) +
  #geom_point(aes(x = 1:5, y = positive_dist_all$BetaPrime[1:5] , color ="zero truncated beta prime tempering", shape = "zero truncated beta prime tempering"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up+0.05, y = (positive_dist_all$PoissonTweedie[1:up]), color ="Zero-Truncated Poisson Tweedie", shape = "Zero-Truncated Poisson Tweedie"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = (positive_dist_all$DiscreteStable[1:up]), color ="Zero-Truncated Discrete Stable", shape = "Zero-Truncated Discrete Stable"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = (positive_dist_all$Poisson[1:up]), color ="Zero-Truncated Poisson", shape = "Zero-Truncated Poisson"), size = 5, show.legend = T) +
  geom_point(aes(x = 1:up-0.05, y = (positive_dist_all$NegativeBinomial[1:up]), color ="Zero-Truncated Negative Binomial", shape = "Zero-Truncated Negative Binomial"), size = 5, show.legend = T) +
  scale_y_log10() +
  scale_colour_manual(name = "",
                      values = c("Empirical" = "red",
                                 #"Test" = "blue",
                                 "Zero-Truncated DPTS" = "darkorchid4",
                                 #"zero truncated beta prime tempering" = "tan4",
                                 "Zero-Truncated Poisson Tweedie" = "darkgreen",
                                 "Zero-Truncated Discrete Stable" = "purple4",
                                 "Zero-Truncated Negative Binomial" = "black",
                                 "Zero-Truncated Poisson" = "brown4"#,
                      )) +
  scale_shape_manual(name = "",
                     values = c("Empirical" = 19,
                                #"Test" = 15,
                                "Zero-Truncated DPTS" = 21,
                                #"zero truncated beta prime tempering" = 4,
                                "Zero-Truncated Poisson Tweedie" = 10,
                                "Zero-Truncated Discrete Stable" = 5,
                                "Zero-Truncated Negative Binomial" = 7,
                                "Zero-Truncated Poisson" = 9
                     )) +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0.0,0.0),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlab("") +
  ylab("")

ggsave("DistPosjumps_yScale_log8.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))






k=max(-1 * return_test$negative)
e_pro_neg_test <- rep(NA, 200)
for(i in 1:200) {
  e_pro_neg_test[i] <- length(which((-1 * return_test$negative) == i)) / length(return_test$negative)
}


e_pro_neg_train <- rep(NA, 200)
for(i in 1:200) {
  e_pro_neg_train[i] <- length(which((-1 * returns$negative) == i)) / length(returns$negative)
}





ggplot() +
  geom_point(aes(x = 1:up, y = e_pro_neg_train[1:up], color ="Empirical", shape = "Empirical"),size = 4, alpha =1, show.legend = T) +
  #geom_point(aes(x = 1:7, y = e_pro_neg_test[1:7], color ="Test", shape = "Test"), size = 4, alpha = 0.4, show.legend = T) +
  geom_point(aes(x = 1:up, y = negative_dist_all$Pareto[1:up], color ="Zero-Truncated DPTS", shape = "Zero-Truncated DPTS"), size = 5, show.legend = T) +
  #geom_point(aes(x = 1:5, y = negative_dist_all$BetaPrime[1:5] , color ="zero truncated beta prime tempering", shape = "zero truncated beta prime tempering"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up+0.05, y = negative_dist_all$PoissonTweedie[1:up], color ="Zero-Truncated Poisson Tweedie", shape = "Zero-Truncated Poisson Tweedie"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = negative_dist_all$DiscreteStable[1:up], color ="Zero-Truncated Discrete Stable", shape = "Zero-Truncated Discrete Stable"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = negative_dist_all$Poisson[1:up] , color ="Zero-Truncated Poisson", shape = "Zero-Truncated Poisson"), size = 5, show.legend = T) +
  geom_point(aes(x = 1:up-0.05, y = negative_dist_all$NegativeBinomial[1:up] , color ="Zero-Truncated Negative Binomial", shape = "Zero-Truncated Negative Binomial"), size = 5, show.legend = T) +
  scale_colour_manual(name = "",
                      values = c("Empirical" = "red",
                                 #"Test" = "blue",
                                 "Zero-Truncated DPTS" = "darkorchid4",
                                 #"zero truncated beta prime tempering" = "tan4",
                                 "Zero-Truncated Poisson Tweedie" = "darkgreen",
                                 "Zero-Truncated Discrete Stable" = "purple4",
                                 "Zero-Truncated Negative Binomial" = "black",
                                 "Zero-Truncated Poisson" = "brown4"#,
                      )) +
  scale_shape_manual(name = "",
                     values = c("Empirical" = 19,
                                #"Test" = 15,
                                "Zero-Truncated DPTS" = 21,
                                #"zero truncated beta prime tempering" = 4,
                                "Zero-Truncated Poisson Tweedie" = 10,
                                "Zero-Truncated Discrete Stable" = 5,
                                "Zero-Truncated Negative Binomial" = 7,
                                "Zero-Truncated Poisson" = 9
                     ))  +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0.6,0.75),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlab("") +
  ylab("")

ggsave("DistNegjumps8.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))




ggplot() +
  geom_point(aes(x = 1:up, y = -log10(e_pro_neg_train[1:up]), color ="Empirical", shape = "Empirical"),size = 4, alpha =1, show.legend = T) +
  #geom_point(aes(x = 1:7, y = e_pro_neg_test[1:7], color ="Test", shape = "Test"), size = 4, alpha = 0.4, show.legend = T) +
  geom_point(aes(x = 1:up, y = -log10(negative_dist_all$Pareto[1:up]), color ="Zero Truncated DPTS", shape = "Zero Truncated DPTS"), size = 5, show.legend = T) +
  #geom_point(aes(x = 1:5, y = negative_dist_all$BetaPrime[1:5] , color ="zero truncated beta prime tempering", shape = "zero truncated beta prime tempering"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up+0.05, y = -log10(negative_dist_all$PoissonTweedie[1:up]), color ="Zero-Truncated Poisson Tweedie", shape = "Zero-Truncated Poisson Tweedie"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = -log10(negative_dist_all$DiscreteStable[1:up]), color ="Zero-Truncated Discrete Stable", shape = "Zero-Truncated Discrete Stable"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = -log10(negative_dist_all$Poisson[1:up]) , color ="Zero-Truncated Poisson", shape = "Zero-Truncated Poisson"), size = 5, show.legend = T) +
  geom_point(aes(x = 1:up-0.05, y = -log10(negative_dist_all$NegativeBinomial[1:up]) , color ="Zero-Truncated Negative Binomial", shape = "Zero-Truncated Negative Binomial"), size = 5, show.legend = T) +
  scale_colour_manual(name = "",
                      values = c("Empirical" = "red",
                                 #"Test" = "blue",
                                 "Zero-Truncated DPTS" = "darkorchid4",
                                 #"zero truncated beta prime tempering" = "tan4",
                                 "Zero-Truncated Poisson Tweedie" = "darkgreen",
                                 "Zero-Truncated Discrete Stable" = "purple4",
                                 "Zero-Truncated Negative Binomial" = "black",
                                 "Zero-Truncated Poisson" = "brown4"#,
                      )) +
  scale_shape_manual(name = "",
                     values = c("Empirical" = 19,
                                #"Test" = 15,
                                "Zero-Truncated DPTS" = 21,
                                #"zero truncated beta prime tempering" = 4,
                                "Zero-Truncated Poisson Tweedie" = 10,
                                "Zero-Truncated Discrete Stable" = 5,
                                "Zero-Truncated Negative Binomial" = 7,
                                "Zero-Truncated Poisson" = 9
                     ))  +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0.0,0.75),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlab("") +
  ylab("")

ggsave("DistNegjumps_log8.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))







ggplot() +
  geom_point(aes(x = 1:up, y = e_pro_neg_train[1:up], color ="Empirical", shape = "Empirical"),size = 4, alpha =1, show.legend = T) +
  #geom_point(aes(x = 1:7, y = e_pro_neg_test[1:7], color ="Test", shape = "Test"), size = 4, alpha = 0.4, show.legend = T) +
  geom_point(aes(x = 1:up, y = negative_dist_all$Pareto[1:up], color ="Zero-Truncated DPTS", shape = "Zero-Truncated DPTS"), size = 5, show.legend = T) +
  #geom_point(aes(x = 1:5, y = negative_dist_all$BetaPrime[1:5] , color ="zero truncated beta prime tempering", shape = "zero truncated beta prime tempering"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up+0.05, y = negative_dist_all$PoissonTweedie[1:up], color ="Zero-Truncated Poisson Tweedie", shape = "Zero-Truncated Poisson Tweedie"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = negative_dist_all$DiscreteStable[1:up], color ="Zero-Truncated Discrete Stable", shape = "Zero-Truncated Discrete Stable"), alpha = 1, size = 5, show.legend = T) +
  geom_point(aes(x = 1:up, y = negative_dist_all$Poisson[1:up] , color ="Zero-Truncated Poisson", shape = "Zero-Truncated Poisson"), size = 5, show.legend = T) +
  geom_point(aes(x = 1:up-0.05, y = negative_dist_all$NegativeBinomial[1:up] , color ="Zero-Truncated Negative Binomial", shape = "Zero-Truncated Negative Binomial"), size = 5, show.legend = T) +
  scale_y_log10() +
  scale_colour_manual(name = "",
                      values = c("Empirical" = "red",
                                 #"Test" = "blue",
                                 "Zero-Truncated DPTS" = "darkorchid4",
                                 #"zero truncated beta prime tempering" = "tan4",
                                 "Zero-Truncated Poisson Tweedie" = "darkgreen",
                                 "Zero-Truncated Discrete Stable" = "purple4",
                                 "Zero-Truncated Negative Binomial" = "black",
                                 "Zero-Truncated Poisson" = "brown4"#,
                      )) +
  scale_shape_manual(name = "",
                     values = c("Empirical" = 19,
                                #"Test" = 15,
                                "Zero-Truncated DPTS" = 21,
                                #"zero truncated beta prime tempering" = 4,
                                "Zero-Truncated Poisson Tweedie" = 10,
                                "Zero-Truncated Discrete Stable" = 5,
                                "Zero-Truncated Negative Binomial" = 7,
                                "Zero-Truncated Poisson" = 9
                     ))  +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0.0,0.0),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlab("") +
  ylab("")

ggsave("DistNegjumps_ySclae_log8.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))


############################################################################################################################################


time_start1 <- ymd_hms("2024-07-01 03:00:00 GMT")
time_end1 <- ymd_hms("2024-07-01 04:00:00 GMT")
train1 <- CleanedData[(CleanedData$datetime > time_start) & (CleanedData$datetime < time_end),]


setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/Codes_Run_models")



source("HighFrequencyFunctions.R")
returns1 <- Returns_High_Frequency(train1)
arrivalTimes1 <- round(Interarival_High_Frequency(train1)$interarivalTimes[3:length(Interarival_High_Frequency(train1)$interarivalTimes)], digits = 3)





ggplot() +
  geom_point(aes(x = 1:length(arrivalTimes1), y = arrivalTimes1),size = 0.5, alpha = 0.4, show.legend = T) +
  geom_line(aes(x = 1:length(arrivalTimes1), y = arrivalTimes1),linewidth = 0.5, alpha = 0.4, show.legend = T) +
  
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0.66,0.7),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlab("") +
  ylab("Time (second)")

ggsave("timesPlotTraning_1hour.pdf",  width = 400, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))








ggplot() +
  geom_density( aes(x = arrivalTimes), adjust= 1, size = 1.5, show.legend = F) +
  geom_histogram(mapping = aes(x = arrivalTimes, y = after_stat(density))
                 ,
                 bins = 20,
                 fill = "steelblue",
                 color = "white",
                 alpha = 0.6,
                 binwidth = .25) +
  theme_bw() +
  theme( legend.key.width = unit(0, "mm"),
         legend.position = c(0.66,0.7),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlim(0,15) +
  ylim(0,0.6) +
  xlab("Interarrival Times") +
  ylab("")
ggsave("InterarrivalHist.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))

####################################################################################################################################################


acf_values_ariTime <- acf(arrivalTimes, lag.max = 100, plot = FALSE)

acf_data_ariTime <- data.frame(
  Lag = acf_values_ariTime$lag,
  ACF = acf_values_ariTime$acf
)

n <- length(arrivalTimes)
conf_interval <- 1.96 / sqrt(n)

ggplot(acf_data_ariTime, aes(x = Lag, y = ACF)) +
  geom_bar(stat = "identity", fill = "black", width = 0.4) +
  geom_hline(yintercept = conf_interval, linetype = "dashed", color = "blue") +  # Upper bound
  geom_hline(yintercept = -conf_interval, linetype = "dashed", color = "blue") +
  geom_hline(yintercept = 0,color = "black") +# Lower bound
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
  ylab("ACF")



ggsave("AcfArrivalTimes.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))










fitted.model <- garchFit(formula = ~garch(1,1), arrivalTimes, include.mean = F, cond.dist = "QMLE")
res.stand <- residuals(fitted.model, standardize = T)

alpha0 <- fitted.model@fit$par[[1]]
alpha1 <- fitted.model@fit$par[[2]]
beta1 <- fitted.model@fit$par[[3]]

S_n <- arrivalTimes[length(arrivalTimes)]
sigma_n <- fitted.model@sigma.t[length(fitted.model@sigma.t)]










acf_values_stanRes <- acf(res.stand, lag.max = 100, plot = FALSE)

acf_data_stanRes <- data.frame(
  Lag = as.numeric(acf_values_stanRes$lag),
  ACF = acf_values_stanRes$acf
)

n <- length(res.stand)
conf_interval <- 1.96 / sqrt(n)


ggplot(acf_data_stanRes, aes(x = Lag, y = ACF)) +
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
  ylab("ACF")


ggsave("AcfStandResidual.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))






acf_values_stanResSq <- acf(res.stand^2, lag.max = 100, plot = FALSE)

acf_data_stanResSq <- data.frame(
  Lag = as.numeric(acf_values_stanResSq$lag),
  ACF = acf_values_stanResSq$acf
)

n <- length(res.stand)
conf_interval <- 1.96 / sqrt(n)


ggplot(acf_data_stanResSq, aes(x = Lag, y = ACF)) +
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
  ylab("ACF")


ggsave("AcfSquareStandResidual.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))

######################################################################################################################################


jumps_acf <- train$Return[train$Return != 0]

acf(abs(jumps_acf), lag.max = 100)
acf(jumps_acf, lag.max = 100)
acf((jumps_acf)^2, lag.max = 100)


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
  ylab("ACF")


ggsave("AcfJumps.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))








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
  ylab("ACF")


ggsave("AcfSquaredJumps.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))

##############################################################################################################################################




loglikelihood_CTS <- function(c){
  return(-1 * (sum(log(dSubCTS(res.stand, alpha = c[1],  c = c[2], ell = c[3])) )))
}

lowBounds <- c(0.1, 0.01, 0.0001, 0.00001, 0.000001)
upBounds <- c(10, 100, 1000, 10000, Inf)


found_result <- FALSE
for (low in lowBounds) {
  if (found_result) break
  for (up in upBounds) {
    result <- tryCatch({
      CTS_res_par <- optim(c(0.2, 1, 1), loglikelihood_CTS, lower = c(low, low, low), upper = c(0.9999, up, up), method = "L-BFGS-B")$par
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

##########################################
loglikelihood_dgamma <- function(c){
  return(-1 * (sum(log(dgamma(res.stand, shape = c[1],  rate = c[2])) )))
}


gamma_par <- optim(c(1, 1), loglikelihood_dgamma, lower = c(0.01, 0.01), upper = c(Inf, Inf), method = "L-BFGS-B")$par
###########################################


z = 0:100/10

ggplot() +
  geom_density( aes(x = res.stand, color = "Standardized Residuals", linetype = "Standardized Residuals"), show.legend = F) +
  geom_line(aes(x = z, y = dexp(z, rate = 1/mean(res.stand)), linetype = "Exponential", color = "Exponential"), show.legend = T) +
  geom_line(aes(x = z, y = dgamma(z, shape= gamma_par[1], rate = gamma_par[2]), linetype= "Gamma", color = "Gamma"), show.legend = T) +
  geom_line(aes(x = z, y = dSubCTS(z, alpha = CTS_res_par[1], c = CTS_res_par[2], ell = CTS_res_par[3]), linetype= "Tweedie", color = "Tweedie"), show.legend = T) +
  scale_colour_manual(name = "",
                      values = c("Standardized Residuals" = "black",
                                 "Exponential" = "darkred",
                                 "Gamma" = "darkgreen",
                                 "Tweedie" = "darkblue"
                      )) +
  scale_linetype_manual(name = "",
                        values = c("Standardized Residuals" = "solid",
                                   "Exponential" = "dotted",
                                   "Gamma" = "dashed",
                                   "Tweedie" = "dotdash"
                        )) +
  theme_bw() +
  theme( legend.key.width = unit(10, "mm"),
         legend.position = c(0,0),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.minor = element_blank()) +
  xlim(0,8) +
  ylim(0,1) +
  xlab("") +
  ylab("")


ggsave("ResidualFits.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))


ggplot() +
  stat_qq(aes(sample = res.stand), distribution = qnorm,
          alpha = 0.7) +
  geom_segment(aes(x = -5, y = -5, xend = 5, yend = 5), color = "black") +
  theme_bw() +
  theme( legend.key.width = unit(8, "mm"),
         legend.position = c(0.66,0.7),
         legend.justification = c(0, 0),
         legend.box.background = element_blank(),
         legend.background = element_blank(),
         panel.grid.major = element_blank()
  ) +
  xlab("Theoretical distribution (standard normal diatribution)") +
  ylab("Empirical distribution ")


ggsave("qq_plot_standRes.pdf",  width = 200, height = 200, units = c("mm"),
       path = paste0(pathToSavePlots, PlotSpecifics, "Fitting"))















