
Cleaning_High_Frequency <- function(df, tik){

  #make the dataframe from data

  # options(digits.secs = 3)
  # options(scipen = 999)
  # 
  dataFrame <- data.frame(df)
  # 
  # dataFrame$Time <- dmy_hms(dataFrame$Time, tz = "GMT")
  # dataFrame$timestamp <- as.numeric(dataFrame$Time) * 1000
  #-----------------------------------------------------------------------------

  #these options will
  #   1- Put the time to miliseconds
  #   2- Avoid R to use scientific numbers when we get the time stamps

  #-----------------------------------------------------------------------------

  #finding pure mid_prices and price changes
  puremid <- rep(NA, length(dataFrame$Ask))
  returns <- rep(NA, length(dataFrame$Ask))

  #dataFrame$Ask <- dataFrame$Ask - min(dataFrame$Bid)
  #dataFrame$Bid <- dataFrame$Bid - min(dataFrame$Bid)

  dataFrame$AskTick <- dataFrame$Ask * tik
  dataFrame$BidTick <- dataFrame$Bid * tik
  puremid[1] <- (dataFrame$AskTick[1] + dataFrame$BidTick[1]) / 2

  returns[1] <- 0


  for(i in 2:length(dataFrame$AskTick)){

    if (puremid[i-1] < dataFrame$BidTick[i]){
      puremid[i] = dataFrame$BidTick[i] + 0.5
    }
    else if (puremid[i-1] > dataFrame$AskTick[i]){
      puremid[i] = dataFrame$AskTick[i] - 0.5
    }
    else  {
      puremid[i] = puremid[i-1]
    }

    returns[i] = puremid[i] - puremid[i-1]

  }

  dataFrame$Pure <- puremid
  dataFrame$Return <- round(returns)
  #create two columns
  #   1- Shows the time of the day
  #   2- Shows the time stamp. Multiplying by 1000 give the time stamp by miliseconds

  #
  # dataFrame$Timing <- format(strptime(dataFrame$Gmt.time, format = "%d.%m.%Y %H:%M:%OS"), "%H:%M:%OS")
  # dataFrame$timestamp <- as.numeric(strptime(dataFrame$Timing, format = "%H:%M:%OS"))*1000


  #-----------------------------------------------------------------------------
  #Split the data in three parts
  #   1- work hours which is from 13:30 to 20:30 GMT --- in EST will be from 9:30 to 16:00
  #   2- before work hours
  #   3- after work hours

  # work_hours <- dataFrame[(dataFrame$Timing > "14:30:00:00.000") & (dataFrame$Timing < "18:00:00:00.000"),]
  # before_hours <- dataFrame[(dataFrame$Timing < "14:30:00:00.000"),]
  # after_hours <- dataFrame[(dataFrame$Timing > "18:00:00:00.000"),]
  #
  # out <- list("dataFrame" = dataFrame,
  #             "work" = work_hours,
  #             "after" =  after_hours,
  #             "before" = before_hours)
  # return(out)
  return(dataFrame)
}








Cleaning_High_Frequency_bid <- function(df, tik){
  dataFrame <- data.frame(df)
  returns <- rep(NA, length(dataFrame$Ask))
  dataFrame$AskTick <- round(dataFrame$Ask * tik)
  dataFrame$BidTick <- round(dataFrame$Bid * tik)

  dataFrame$Return <- c(0,
    round(diff(dataFrame$BidTick))
  )
  return(dataFrame)
}







Cleaning_High_Frequency_ask <- function(df, tik){
  dataFrame <- data.frame(df)
  returns <- rep(NA, length(dataFrame$Ask))
  dataFrame$AskTick <- round(dataFrame$Ask * tik)
  dataFrame$BidTick <- round(dataFrame$Bid * tik)

  dataFrame$Return <- c(0,
    round(diff(dataFrame$AskTick))
  )
  return(dataFrame)
}





Cleaning_High_Frequency_mid <- function(df, tik){

  #make the dataframe from data

  # options(digits.secs = 3)
  # options(scipen = 999)
  # 
  # dataFrame <- data.frame(df)
  # 
  # dataFrame$Time <- dmy_hms(dataFrame$Time, tz = "GMT")
  # dataFrame$timestamp <- as.numeric(dataFrame$Time) * 1000
  #-----------------------------------------------------------------------------

  #these options will
  #   1- Put the time to miliseconds
  #   2- Avoid R to use scientific numbers when we get the time stamps

  #-----------------------------------------------------------------------------

  #finding pure mid_prices and price changes
  sizeAsk <- length(dataFrame$Ask)
  puremid <- rep(NA, sizeAsk)
  returns <- rep(NA, sizeAsk)



  dataFrame$AskTick <- dataFrame$Ask * tik
  dataFrame$BidTick <- dataFrame$Bid * tik
  midprice <- (dataFrame$AskTick + dataFrame$BidTick) / 2

  puremid <- ifelse(abs(midprice %% 1) < 1e-8, midprice - 0.5, midprice)
  
  returns[1] <- 0
  returns[2:(sizeAsk)] <- diff(puremid)


  dataFrame$Pure <- puremid
  dataFrame$Return <- round(returns)

  return(dataFrame)
}

################################################################################
################################################################################
################################################################################



Returns_High_Frequency <- function(df){

  dataFrame <- data.frame(df)

  #-----------------------------------------------------------------------------
  #finding positive, negative and zero returns
  all_returns <- round(dataFrame[dataFrame$Return != 0,"Return"])

  positive_returns <- round(dataFrame[dataFrame$Return > 0,"Return"])
  positive_proportion <-  length(dataFrame[dataFrame$Return > 0,"Return"])/ length(dataFrame[,"Return"])

  negative_returns <- round(dataFrame[dataFrame$Return < 0,"Return"])
  negative_proportion <-  length(dataFrame[dataFrame$Return < 0,"Return"])/ length(dataFrame[,"Return"])

  zero_returns <- round(dataFrame[dataFrame$Return == 0,"Return"])
  zero_proportion <-  length(dataFrame[dataFrame$Return == 0,"Return"])/ length(dataFrame[,"Return"])

  #-----------------------------------------------------------------------------
  #-----------------------------------------------------------------------------

  out <- list("all_returns" = all_returns,
              "positive" = positive_returns,
              "positive_proportion" = positive_proportion,
              "negative" = negative_returns,
              "negative_proportion" = negative_proportion,
              "zero_proportion" = zero_proportion)


  return(out)
}

################################################################################
################################################################################
################################################################################

Interarival_High_Frequency <- function(df){

  dataFrame <- data.frame(df)


  #-------------------------------------------------------------------------------
  #Finding interarival times

  #finding the time difference between data
  timediff <- rep(NA, length(dataFrame$Ask))
  timediff[2:length(timediff)] <- diff(dataFrame$timestamp)
  dataFrame$timediff <- timediff

  #finding where returns changed
  dataFrame$jumps <- ifelse(dataFrame$Return == 0, 0, 1)
  ones <- which(dataFrame$jumps == 1)
  lenjumps <- length(ones)
  timebetweenjumps <- rep(NA, lenjumps)

  for(i in 1:lenjumps){
    if(i == 1){
      timebetweenjumps[i] = sum(dataFrame$timediff[1:ones[i]] )
    }
    else{
      timebetweenjumps[i] = sum(dataFrame$timediff[ones[i-1]:ones[i]] ) - dataFrame$timediff[ones[i-1]]
    }
  }

  interarivalTimes <- timebetweenjumps/1000
  out <- list("interarivalTimes" = interarivalTimes,
              "df" = dataFrame)
  return(out)
}



