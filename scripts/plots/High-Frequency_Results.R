library("tidyverse")
library("dplyr")
library("fGarch")
library("SubTS")
library("ggplot2")
library("cowplot")


library("doParallel")
library("lubridate")
library("fGarch")

# distribution_time_list <- c("bootsrap",
#                             "CTS",
#                             "exp",
#                             "gamma"
# )
#
#
# distribution_jumps_list <- c(#"PoissonTweedie"#,
#   "Pareto"#,
#   #"DiscreteStable",
#   #"Poisson",
#   #"NegativeBinomial"
# )
#---------------------------------------------------------------------------------

currency <- "GBPUSD"
monthOfPlot <- "July"
yearOfPlot <- "2024"


pathToSavePlots <- paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Plots/Results/BID/")

dir.create(paste0(pathToSavePlots, currency))

dir.create(paste0(pathToSavePlots, currency, "/", monthOfPlot, "_", yearOfPlot))

mainPath <- paste0(pathToSavePlots, currency, "/", monthOfPlot, "_", yearOfPlot, "/")


#poisson Tweedie
num_days <- 10

jumps_inc <- c()
jumps_day <- c()
jumps_dist <- c()
jumps_positive <- c()
jumps_negative <- c()
#setwd("/Volumes/My Passport/Study/High Frequency Financial models/No Sample Paths Data")


setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/Simulation/GarchMarkov/GBPUSD_July24_BidPrice_Markov_GARCH/NewSimulation")

folders <-list.files()

#folders <-folders[-c(4)]


allData <- list()
allData_index <- 1



for(f in folders){

  wd <- paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/Simulation/GarchMarkov/GBPUSD_July24_BidPrice_Markov_GARCH/NewSimulation", f)
  setwd(wd)
  files <- list.files()


  inc <- as.integer(substr(f, nchar(f) - 1, nchar(f)))


  data_AllDays <- list()
  models <- list()


  for(d in 1:(length(files))){

    data_day <- readRDS(files[d])

    models_index <- 1

    len_data1 <- length(data_day)
    for(i in 1:len_data1){

      len_data2 <- length(data_day[[i]])
      for(j in 1:len_data2){


        n <- length(data_day[[i]][[j]]$Data)


        observed <- rep(NA, n)

        quant01 <- rep(NA, n)
        quant025 <- rep(NA, n)
        quant05 <- rep(NA, n)
        quant10 <- rep(NA, n)

        exceptions01 <- rep(NA, n)
        exceptions025 <- rep(NA, n)
        exceptions05 <- rep(NA, n)
        exceptions10 <- rep(NA, n)


        time_fit <- rep(NA, n)
        pos_jump_fit <- rep(NA, n)
        neg_jump_fit <- rep(NA, n)

        alpha0 <- rep(NA, n)
        alpha1 <- rep(NA, n)
        beta1 <- rep(NA, n)


        alpha_stable <- rep(NA, n)


        for(t in 1:n){

          observed[t] <- data_day[[i]][[j]]$Data[[t]]$observed

          quant01[t] <- quantile(data_day[[i]][[j]]$Data[[t]]$rates, 0.01)[[1]]
          quant025[t] <- quantile(data_day[[i]][[j]]$Data[[t]]$rates, 0.025)[[1]]
          quant05[t] <- quantile(data_day[[i]][[j]]$Data[[t]]$rates, 0.05)[[1]]
          quant10[t] <- quantile(data_day[[i]][[j]]$Data[[t]]$rates, 0.10)[[1]]


          exceptions01[t]  <- ifelse(quantile(data_day[[i]][[j]]$Data[[t]]$rates, 0.01)[[1]] > data_day[[i]][[j]]$Data[[t]]$observed, 1, 0)
          exceptions025[t]  <- ifelse(quantile(data_day[[i]][[j]]$Data[[t]]$rates, 0.025)[[1]] > data_day[[i]][[j]]$Data[[t]]$observed, 1, 0)
          exceptions05[t]  <- ifelse(quantile(data_day[[i]][[j]]$Data[[t]]$rates, 0.05)[[1]] > data_day[[i]][[j]]$Data[[t]]$observed, 1, 0)
          exceptions10[t]  <- ifelse(quantile(data_day[[i]][[j]]$Data[[t]]$rates, 0.10)[[1]] > data_day[[i]][[j]]$Data[[t]]$observed, 1, 0)


          time_fit[t] <- data_day[[i]][[j]]$Data[[t]]$time_par$value
          pos_jump_fit[t] <- data_day[[i]][[j]]$Data[[t]]$jump_par$positiveJumps$value
          neg_jump_fit[t] <- data_day[[i]][[j]]$Data[[t]]$jump_par$negativeJumps$value

          alpha0[t] <- data_day[[i]][[j]]$Data[[t]]$garch[1]
          alpha1[t] <- data_day[[i]][[j]]$Data[[t]]$garch[2]
          beta1[t] <- data_day[[i]][[j]]$Data[[t]]$garch[3]

          alpha_stable[t] <- data_day[[i]][[j]]$Data[[t]]$jump_par$positiveJumps$parameters[1]



        }

        ex.rates01 <- sum(exceptions01 == 1)/length(exceptions01)
        ex.rates025 <- sum(exceptions025 == 1)/length(exceptions025)
        ex.rates05 <- sum(exceptions05 == 1)/length(exceptions05)
        ex.rates10 <- sum(exceptions10 == 1)/length(exceptions10)




        models[[models_index]] <- list("day" = d,
                                       "dist_time" = data_day[[i]][[j]]$dist_time,
                                       "dist_jump" = data_day[[i]][[j]]$dist_jump,
                                       "exceptions01" = exceptions01,
                                       "exceptions025" = exceptions025,
                                       "exceptions05" = exceptions05,
                                       "exceptions10" = exceptions10,
                                       "ex.rates01" = ex.rates01,
                                       "ex.rates025" = ex.rates025,
                                       "ex.rates05" = ex.rates05,
                                       "ex.rates10" = ex.rates10,
                                       "time_fit" = time_fit,
                                       "pos_jump_fit" = pos_jump_fit,
                                       "neg_jump_fit" = neg_jump_fit,
                                       "garch_alpha0" = alpha0,
                                       "garch_alpha1" = alpha1,
                                       "garch_beta1" = beta1,
                                       "alpha_stable" = alpha_stable,
                                       "horizon" = inc,
                                       "observed" = observed,
                                       "quant01" = quant01,
                                       "quant025" = quant025,
                                       "quant05" = quant05,
                                       "quant10" = quant10
        )
        models_index <- models_index+1
      }
    }

    data_AllDays[[d]] <- models
  }


  for(a in 1:num_days){

    jumps_inc <- append(jumps_inc, rep(inc, length(data_AllDays[[a]][[2]]$pos_jump_fit)))
    jumps_day <- append(jumps_day, rep(data_AllDays[[a]][[2]]$day, length(data_AllDays[[a]][[2]]$pos_jump_fit)))
    jumps_dist <- append(jumps_dist,rep(data_AllDays[[a]][[2]]$dist_jump, length(data_AllDays[[a]][[2]]$pos_jump_fit)))

    jumps_positive <- append(jumps_positive, data_AllDays[[a]][[2]]$pos_jump_fit)
    jumps_negative <- append(jumps_negative, data_AllDays[[a]][[2]]$neg_jump_fit)
  }


  allData[[allData_index]] <- data_AllDays
  allData_index <- allData_index + 1


  day_len <- length(data_AllDays[[1]][[1]]$exceptions05)



  data <- data.frame(
    days = rep(c("day 1", "day 2", "day 3", "day 4", "day 5","day 6","day 7","day 8","day 9","day 10"), each = day_len*3),
    model = rep(rep(c("CTS", "exp", "gamma"), each = day_len), times = num_days ),
    MLE = c(-data_AllDays[[1]][[2]]$time_fit,
            -data_AllDays[[1]][[3]]$time_fit,
            -data_AllDays[[1]][[4]]$time_fit,
            -data_AllDays[[2]][[2]]$time_fit,
            -data_AllDays[[2]][[3]]$time_fit,
            -data_AllDays[[2]][[4]]$time_fit,
            -data_AllDays[[3]][[2]]$time_fit,
            -data_AllDays[[3]][[3]]$time_fit,
            -data_AllDays[[3]][[4]]$time_fit,
            -data_AllDays[[4]][[2]]$time_fit,
            -data_AllDays[[4]][[3]]$time_fit,
            -data_AllDays[[4]][[4]]$time_fit,
            -data_AllDays[[5]][[2]]$time_fit,
            -data_AllDays[[5]][[3]]$time_fit,
            -data_AllDays[[5]][[4]]$time_fit,
            -data_AllDays[[6]][[2]]$time_fit,
            -data_AllDays[[6]][[3]]$time_fit,
            -data_AllDays[[6]][[4]]$time_fit,
            -data_AllDays[[7]][[2]]$time_fit,
            -data_AllDays[[7]][[3]]$time_fit,
            -data_AllDays[[7]][[4]]$time_fit,
            -data_AllDays[[8]][[2]]$time_fit,
            -data_AllDays[[8]][[3]]$time_fit,
            -data_AllDays[[8]][[4]]$time_fit,
            -data_AllDays[[9]][[2]]$time_fit,
            -data_AllDays[[9]][[3]]$time_fit,
            -data_AllDays[[9]][[4]]$time_fit,
            -data_AllDays[[10]][[2]]$time_fit,
            -data_AllDays[[10]][[3]]$time_fit,
            -data_AllDays[[10]][[4]]$time_fit
    ))


  ggplot(data, aes(x = interaction(model, days), y = MLE, fill = model)) +
    geom_boxplot() +
    theme_minimal() +
    labs(title = paste("Boxplots for MLE values for ten days for innovations from CTS, exponential and gamma distributions for", inc, "minutes horizon"),
         x = "Day",
         y = "Values")

  ggsave(paste0(mainPath, "FittingBoxPlots_Risk_",f,"Box_plot_interarrivaltimes_markov.pdf"),
         width = 1200, height = 200, units = c("mm"))


}









#setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/Simulation")



# jumps_df <- data.frame("Horizon" = jumps_inc,
#                        "day" = jumps_day,
#                        "distribution" = jumps_dist,
#                        "positive" = -jumps_positive,
#                        "negative" = -jumps_negative)
# 
# 
# 
# 
# labels_x <- c("D.S.1", "N.B.1", "Pareto.1", "Poisson.1", "P.T.1",
#               "D.S.2", "N.B.2", "Pareto.2", "Poisson.2", "P.T.2",
#               "D.S.3", "N.B.3", "Pareto.3", "Poisson.3", "P.T.3",
#               "D.S.4", "N.B.4", "Pareto.4", "Poisson.4", "P.T.4",
#               "D.S.5", "N.B.5", "Pareto.5", "Poisson.5", "P.T.5",
#               "D.S.6", "N.B.6", "Pareto.6", "Poisson.6", "P.T.6",
#               "D.S.7", "N.B.7", "Pareto.7", "Poisson.7", "P.T.7",
#               "D.S.8", "N.B.8", "Pareto.8", "Poisson.8", "P.T.8",
#               "D.S.9", "N.B.9", "Pareto.9", "Poisson.9", "P.T.9",
#               "D.S.10", "N.B.10", "Pareto.10", "Poisson.10", "P.T.10")
# 
# ggplot(jumps_df[jumps_df$Horizon == 10,], aes(x = interaction(distribution, day), y = positive, fill = distribution, shape = distribution)) +
#   geom_boxplot() +
#   theme_minimal() +
#   labs(title = paste("Boxplots for MLE values of positive jump distributions for ten days for 10 minutes horizon"),
#        x = "Day",
#        y = "Values") +
#   scale_x_discrete(labels = labels_x)
# ggsave(paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/plots/Markov/FittingBoxPlots_Risk/","Box_plot_alljumps_positive_10_markov.pdf"),
#        width = 1200, height = 200, units = c("mm"))
# 
# 
# 
# 
# 
# 
# ggplot(jumps_df[jumps_df$Horizon == 20,], aes(x = interaction(distribution, day), y = positive, fill = distribution)) +
#   geom_boxplot() +
#   theme_minimal() +
#   labs(title = paste("Boxplots for MLE values of positive jump distributions for ten days for 20 minutes horizon"),
#        x = "Day",
#        y = "Values")+
#   scale_x_discrete(labels = labels_x)
# ggsave(paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/plots/Markov/FittingBoxPlots_Risk/","Box_plot_alljumps_positive_20_markov.pdf"),
#        width = 1200, height = 200, units = c("mm"))
# 
# 
# 
# 
# 
# 
# ggplot(jumps_df[jumps_df$Horizon == 60,], aes(x = interaction(distribution, day), y = positive, fill = distribution)) +
#   geom_boxplot() +
#   theme_minimal() +
#   labs(title = paste("Boxplots for MLE values of positive jump distributions for ten days for 60 minutes horizon"),
#        x = "Day",
#        y = "Values")+
#   scale_x_discrete(labels = labels_x)
# ggsave(paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/plots/Markov/FittingBoxPlots_Risk/","Box_plot_alljumps_positive_60_markov.pdf"),
#        width = 1200, height = 200, units = c("mm"))
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# ggplot(jumps_df[jumps_df$Horizon == 10,], aes(x = interaction(distribution, day), y = negative, fill = distribution)) +
#   geom_boxplot() +
#   theme_minimal() +
#   labs(title = paste("Boxplots for MLE values of negative jump distributions for ten days for 10 minutes horizon"),
#        x = "Day",
#        y = "Values")+
#   scale_x_discrete(labels = labels_x)
# ggsave(paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/plots/Markov/FittingBoxPlots_Risk/","Box_plot_alljumps_negative_10_markov.pdf"),
#        width = 1200, height = 200, units = c("mm"))
# 
# 
# 
# 
# 
# 
# ggplot(jumps_df[jumps_df$Horizon == 20,], aes(x = interaction(distribution, day), y = negative, fill = distribution)) +
#   geom_boxplot() +
#   theme_minimal() +
#   labs(title = paste("Boxplots for MLE values of negative jump distributions for ten days for 20 minutes horizon"),
#        x = "Day",
#        y = "Values")+
#   scale_x_discrete(labels = labels_x)
# ggsave(paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/plots/Markov/FittingBoxPlots_Risk/","Box_plot_alljumps_negative_20_markov.pdf"),
#        width = 1200, height = 200, units = c("mm"))
# 
# 
# 
# 
# 
# 
# ggplot(jumps_df[jumps_df$Horizon == 60,], aes(x = interaction(distribution, day), y =  negative, fill = distribution)) +
#   geom_boxplot() +
#   theme_minimal() +
#   labs(title = paste("Boxplots for MLE values of negative jump distributions for ten days for 60 minutes horizon"),
#        x = "Day",
#        y = "Values")+
#   scale_x_discrete(labels = labels_x)
# ggsave(paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Research/Programming/High Frequency/Codes/plots/Markov/FittingBoxPlots_Risk/","Box_plot_alljumps_negative_60_markov.pdf"),
#        width = 1200, height = 200, units = c("mm"))
# 
# 
# 
































#-------------------------------------------------------------------------------------------------------




calculate_transition_matrix <- function(sequence) {

  transitions <- matrix(0, nrow = 2, ncol = 2,
                        dimnames = list(c("0", "1"), c("0", "1")))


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




#i is for any folder
for(i in 1:4){
  print(allData[[i]][[2]][[4]]$dist_jump)
}


# i is for time model
for(i in 1:4){
  print(allData[[1]][[1]][[i]]$dist_time)
}










for(j in 1:4){
  for(k in 1:4){


    observed <- c()
    var01 <- c()
    var025 <- c()
    var05 <- c()
    var10 <- c()

    ex01 <- c()
    ex025 <- c()
    ex05 <- c()
    ex10 <- c()

    for(i in 1:10){
      observed <- append(observed, allData[[j]][[i]][[k]]$observed)
      var01 <- append(var01,  allData[[j]][[i]][[k]]$quant01)
      var025 <- append(var025,  allData[[j]][[i]][[k]]$quant025)
      var05 <- append(var05,  allData[[j]][[i]][[k]]$quant05)
      var10 <- append(var10,  allData[[j]][[i]][[k]]$quant10)

      ex01 <- append(ex01, allData[[j]][[i]][[k]]$exceptions01)
      ex025 <- append(ex025, allData[[j]][[i]][[k]]$exceptions025)
      ex05 <- append(ex05, allData[[j]][[i]][[k]]$exceptions05)
      ex10 <- append(ex10, allData[[j]][[i]][[k]]$exceptions10)
    }


    horizon <- allData[[j]][[i]][[k]]$horizon
    jump <- allData[[j]][[i]][[k]]$dist_jump
    time <- allData[[j]][[i]][[k]]$dist_time

    times <- 1:length(observed)

    # ggplot() +
    #   # geom_point( aes(x = times, y = observed, color = "Observed value")
    #   #            , alpha = 1,  show.legend = T) +
    #   geom_line( aes(x = times, y = observed, color = "Observed value", linetype = "Observed value")
    #              , alpha = 1,  show.legend = T, linewidth = 1.11) +
    #   geom_line( aes(x = times, y = var01, color = "VaR(0.01)", linetype = "VaR(0.01)")
    #              ,  alpha = 1,  show.legend = T) +
    #   geom_line( aes(x = times, y = var025, color = "VaR(0.025)", linetype = "VaR(0.025)")
    #              ,  alpha = 1,  show.legend = T) +
    #   geom_line( aes(x = times, y = var05, color = "VaR(0.05)", linetype = "VaR(0.05)")
    #              ,  alpha = 1,  show.legend = T) +
    #   #geom_line( aes(x = times, y = var10, color = "VaR(0.10)", linetype = "VaR(0.10)")
    #   #           ,  alpha = 1,  show.legend = T) +
    #   geom_point(aes(x = times[ex01 == 1], y = rep(max(observed)+100, length(observed))[ex01 == 1], color = "VaR(0.01)", shape = "VaR(0.010)"), size = 3, show.legend = T) +
    #   geom_point(aes(x = times[ex025 == 1], y = rep(max(observed)+200, length(observed))[ex025 == 1], color = "VaR(0.025)", shape = "VaR(0.0250)"), size = 3, show.legend = T) +
    #   geom_point(aes(x = times[ex05 == 1], y = rep(max(observed)+300, length(observed))[ex05 == 1], color = "VaR(0.05)", shape = "VaR(0.050)"), size = 3, show.legend = T) +
    #  # geom_point(aes(x = times[ex10 == 1], y = rep(max(observed)+400, length(observed))[ex10 == 1], color = "VaR(0.10)", shape = "VaR(0.100)"), size = 3, show.legend = T) +
    #   annotate("text", x = -0.03 * length(times), y=max(observed)+100, label = as.character(formatC(sum(ex01 == 1)/length(ex01), format = "e", digits = 2)), size = 3) +
    #   annotate("text", x = - 0.03 * length(times), y=max(observed)+200, label = as.character(formatC(sum(ex025 == 1)/length(ex025), format = "e", digits = 2)), size = 3) +
    #   annotate("text", x = -0.03 * length(times), y=max(observed)+300, label = as.character(formatC(sum(ex05 == 1)/length(ex05), format = "e", digits = 2)), size = 3) +
    #   #annotate("text", x = -0.03 * length(times), y=max(observed)+400, label = as.character(formatC(sum(ex10 == 1)/length(ex10), format = "e", digits = 2)), size = 3) +
    #
    #   geom_vline(xintercept = seq(from = 1, to = times[length(times)], by = length(times)/10) - 0.5, alpha = 0.6, color = "black", linetype = "dashed") +
    #
    #   scale_colour_manual(name = "",
    #                       values = c("Observed value" = "black",
    #                                  "VaR(0.025)" = "darkorchid4",
    #                                  "VaR(0.025)" = "darkgreen",
    #                                  "VaR(0.05)" = "darkred"#,
    #                                  #"VaR(0.10)" = "darkblue"
    #
    #                       )) +
    #   scale_linetype_manual(name = "",
    #                         values = c("Observed value" = "solid",
    #                                    "VaR(0.01)" = "dotted",
    #                                    "VaR(0.025)" = "dotdash",
    #                                    "VaR(0.05)" = "solid"#,
    #                                    #"VaR(0.10)" = "dotted"
    #                         )) +
    #   scale_shape_manual(name = "",
    #                         values = c("VaR(0.010)" = 1,
    #                                    "VaR(0.0250)" = 3,
    #                                    "VaR(0.050)" = 2#,
    #                                    #"VaR(0.100)" = 6
    #                         )) +
    #   guides(linetype = guide_legend(order = 1, override.aes = list(shape = NA)),
    #          shape = guide_legend(order = 2, override.aes = list(linetype = NA)),
    #          color = guide_legend(order = 1)) +
    #   theme_bw() +
    #   theme(
    #     legend.key.width = unit(10, "mm"),
    #     legend.text = element_text(size = 14),
    #     legend.title = element_text(size = 16),
    #     legend.position = c(0.05, 0.05),
    #     legend.justification = c(0, 0),
    #     legend.box.background = element_rect(color = "black", fill = "white", size = 0.5),
    #     legend.background = element_blank(),
    #     panel.grid.major = element_blank()
    #   ) +
    #   xlab("Time Index") +
    #   ylab("Pure-mid price")


    ggplot() +
      geom_line(aes(x = times, y = observed, color = "Observed value", linetype = "Observed value"),
                alpha = 1, show.legend = TRUE, linewidth = 1.11) +
      geom_line(aes(x = times, y = var01, color = "alpha = 0.01", linetype = "alpha = 0.01"),
                alpha = 1, show.legend = TRUE) +
      geom_line(aes(x = times, y = var025, color = "alpha = 0.025", linetype = "alpha = 0.025"),
                alpha = 1, show.legend = TRUE) +
      geom_line(aes(x = times, y = var05, color = "alpha = 0.05", linetype = "alpha = 0.05"),
                alpha = 1, show.legend = TRUE) +

      geom_point(aes(x = times[ex01 == 1], y = rep(max(observed)+100, length(observed))[ex01 == 1],
                     color = "alpha = 0.01", shape = "alpha = 0.01"), size = 3, show.legend = TRUE) +
      geom_point(aes(x = times[ex025 == 1], y = rep(max(observed)+200, length(observed))[ex025 == 1],
                     color = "alpha = 0.025", shape = "alpha = 0.025"), size = 3, show.legend = TRUE) +
      geom_point(aes(x = times[ex05 == 1], y = rep(max(observed)+300, length(observed))[ex05 == 1],
                     color = "alpha = 0.05", shape = "alpha = 0.05"), size = 3, show.legend = TRUE) +

      annotate("text", x = -0.03 * length(times), y = max(observed)+100,
               label = formatC(sum(ex01 == 1)/length(ex01), format = "e", digits = 2), size = 3) +
      annotate("text", x = -0.03 * length(times), y = max(observed)+200,
               label = formatC(sum(ex025 == 1)/length(ex025), format = "e", digits = 2), size = 3) +
      annotate("text", x = -0.03 * length(times), y = max(observed)+300,
               label = formatC(sum(ex05 == 1)/length(ex05), format = "e", digits = 2), size = 3) +

      geom_vline(xintercept = seq(from = 1, to = times[length(times)], by = length(times)/10) - 0.5,
                 alpha = 0.6, color = "black", linetype = "dashed") +

      scale_colour_manual(name = "",
                          values = c("Observed value" = "black",
                                     "alpha = 0.01" = "darkorchid4",
                                     "alpha = 0.025" = "darkgreen",
                                     "alpha = 0.05" = "darkred")) +
      scale_linetype_manual(name = "",
                            values = c("Observed value" = "solid",
                                       "alpha = 0.01" = "dotted",
                                       "alpha = 0.025" = "dotdash",
                                       "alpha = 0.05" = "solid")) +
      scale_shape_manual(name = "",
                         values = c("alpha = 0.01" = 1,
                                    "alpha = 0.025" = 3,
                                    "alpha = 0.05" = 2)) +
      guides(
        linetype = guide_legend(order = 1, override.aes = list(shape = NA)),
        shape = guide_legend(order = 2, override.aes = list(linetype = NA)),
        color = guide_legend(order = 1)
      ) +
      theme_bw() +
      theme(
        legend.key.width = unit(10, "mm"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 16),
        legend.position = c(0.0, 0.01),
        legend.justification = c(0, 0),
        #legend.box.background = element_rect(color = "black", fill = "white", size = 0.5),
        legend.background = element_blank(),
        panel.grid.major = element_blank()
      ) +
      xlab("Time Index") +
      ylab("Pure-mid price")


    name <- paste0(jump, time, horizon, "var_markov.pdf")
    ggsave(name,  width = 400, height = 200, units = c("mm"),
           path = paste0(mainPath))





  }
  }



































for(level_alpha in c(0.01,  0.025, 0.05, 0.10)){

time_dists <- c()
jump_dist <- c()
horizon <- c()
confidence <- c()
p_values_rand <- c()
p_values_uc <- c()
p_values_all <- c()


point_es <- c()


spacer <- c()
end <- c()

pi0_seq <- c()
pi1_seq <- c()
pihat_seq <- c()



#level_alpha <- 0.025


for(j in 1:4){
  for(k in 1:4){

    ex <- c()
    for(i in 1:10){
      if(level_alpha == 0.01){
        ex <- append(ex, allData[[j]][[i]][[k]]$exceptions01)
      }
      if(level_alpha == 0.025){
        ex <- append(ex, allData[[j]][[i]][[k]]$exceptions025)
      }
      if(level_alpha == 0.05){
        ex <- append(ex, allData[[j]][[i]][[k]]$exceptions05)
      }
      if(level_alpha == 0.10){
        ex <- append(ex, allData[[j]][[i]][[k]]$exceptions10)
      }
    }
    transition_matrix <- calculate_transition_matrix(ex)

    t00 <- transition_matrix$count[1,1]
    t01 <- transition_matrix$count[1,2]
    t10 <- transition_matrix$count[2,1]
    t11 <- transition_matrix$count[2,2]


    pi0 <- transition_matrix$prob[1,2]
    pi1 <- transition_matrix$prob[2,2]

    pi_hat <-  ( transition_matrix$count[1,2] + transition_matrix$count[2,2])/ (sum(transition_matrix$count))

    LRind <- -2 * log((1-pi_hat)^{t00+t10} * pi_hat^{t01+t11}) + 2 * log((1-pi0)^{t00} * pi0^{t01} *(1-pi1)^{t10} * pi1^{t11})
    p_value_rand <- 1- pchisq(LRind , 1, ncp = 0, lower.tail = TRUE, log.p = FALSE)


    SEQ_T <- length(ex)
    SEQ_N <- sum(ex == 1)
    Prob <- level_alpha

    LRuc <- -2 * log((1-Prob)^{SEQ_T - SEQ_N} * (Prob)^{SEQ_N}) + 2 * log((1-(SEQ_N/SEQ_T))^{SEQ_T - SEQ_N} * ((SEQ_N/SEQ_T))^{SEQ_N})
    p_value_uc <- 1- pchisq(LRuc , 1, ncp = 0, lower.tail = TRUE, log.p = FALSE)


    LRcc <- LRuc + LRind
    p_value_all <- 1- pchisq(LRcc  , 2, ncp = 0, lower.tail = TRUE, log.p = FALSE)






    time_dists <- append(time_dists, allData[[j]][[i]][[k]]$dist_time)
    jump_dist <- append(jump_dist, allData[[j]][[i]][[k]]$dist_jump)
    horizon <- append(horizon, allData[[j]][[i]][[k]]$horizon)

    point_es <- append(point_es, formatC(SEQ_N/SEQ_T, format = "e", digits = 2))
    p_values_uc <- append(p_values_uc, formatC(p_value_uc, format = "e", digits = 2) )

    p_values_rand <- append(p_values_rand, formatC( p_value_rand, format = "e", digits = 2) )
    p_values_all<- append(p_values_all, formatC(p_value_all, format = "e", digits = 2) )
    confidence  <- append(confidence , Prob)
    spacer <- append(spacer, "&")


    pi0_seq <- append(pi0_seq, formatC(pi0, format = "e", digits = 2))
    pi1_seq <- append(pi1_seq, formatC(pi1, format = "e", digits = 2))
    pihat_seq <- append(pihat_seq, formatC(pi_hat, format = "e", digits = 2))

    end <- append(end, "\\")
  }
}


star_pvalue <- rep("", length(spacer))
mark <- rep("", length(spacer))

df <- data.frame(list("jump" = jump_dist,
                      "spacer" = spacer,
                      "time" = time_dists,
                      "spacer" = spacer,
                      "horizon" = horizon,
                      "spacer" = spacer,
                      "level" = confidence,
                      "spacer" = spacer,
                      "point es" = point_es,
                      "mark" = mark,
                      "spacer" = spacer,
                      "p values uc" = p_values_uc,
                      "spacer" = spacer,
                      "star.1" = star_pvalue,
                      "spacer" = spacer,
                      "pi0 seq" = pi0_seq,
                      "spacer" = spacer,
                      "pi1 seq" = pi1_seq,
                      "spacer" = spacer,
                      "pihat seq" = pihat_seq,
                      "spacer" = spacer,
                      "p value rand" = p_values_rand,
                      "spacer" = spacer,
                      "star.2" = star_pvalue,
                      "spacer" = spacer,
                      "p values all" = p_values_all,
                      "spacer" = spacer,
                      "star.3" = star_pvalue,
                      "end" = end
))



df[as.numeric(df$p.values.uc) >= 0.01 & as.numeric(df$p.values.uc)< 0.05, "star.1"] <- "(*)"
df[as.numeric(df$p.values.uc) >= 0.001 & as.numeric(df$p.values.uc)< 0.01, "star.1"] <- "(**)"
df[as.numeric(df$p.values.uc) < 0.001, "star.1"] <- "(***)"




df[as.numeric(df$p.value.rand) >= 0.01 & as.numeric(df$p.values.rand)< 0.05, "star.2"] <- "(*)"
df[as.numeric(df$p.values.rand) >= 0.001 & as.numeric(df$p.values.rand)< 0.01, "star.2"] <- "(**)"
df[as.numeric(df$p.values.rand) < 0.001, "star.2"] <- "(***)"





df[as.numeric(df$p.values.all) >= 0.01 & as.numeric(df$p.values.all)< 0.05, "star.3"] <- "(*)"
df[as.numeric(df$p.values.all) >= 0.001 & as.numeric(df$p.values.all)< 0.01, "star.3"] <- "(**)"
df[as.numeric(df$p.values.all) < 0.001, "star.3"] <- "(***)"


#df[df$jump == "DiscreteStable", "jump"] <- "Discrete Stable"
df[df$jump == "NegativeBinomial", "jump"] <- "Negative Binomial"
#df[df$jump == "Pareto", "jump"] <- "DTS (Pareto Tempering)"
#df[df$jump == "Poisson", "jump"] <- "Poisson"
df[df$jump == "PoissonTweedie", "jump"] <- "DTS (Poisson Tweedie)"

df[df$time == "bootsrap", "time"] <- "bootstrap"
df[df$time == "exp", "time"] <- "exponential"
df[df$time == "CTS", "time"] <- "Tweedie"
df[df$time == "bootsrap", "time"] <- "bootstrap"






differences  <- abs(as.numeric(df[, "point.es"]) - level_alpha)

minimum_value10 <- min(differences[df$horizon == "10"])
minimum_value20 <- min(differences[df$horizon == "20"])
#minimum_value60 <- min(differences[df$horizon == "60"])

df[df$horizon == 10 &  differences == minimum_value10 , "mark"] <- "here"
df[df$horizon == 20 &  differences == minimum_value20 , "mark"] <- "here"
#df[df$horizon == 60 &  differences == minimum_value60 , "mark"] <- "here"





write_csv(df , file = paste0(mainPath,"table_bid_Garch_markov", substr(as.character(level_alpha), 3, nchar(as.character(level_alpha))), ".csv"))

}












