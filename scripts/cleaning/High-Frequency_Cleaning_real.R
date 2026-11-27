library("tidyverse")
library("dplyr")
library("tidyr")
library("lubridate")
library("readr")

options(digits.secs = 3)
options(scipen = 999)

setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/RawData/Real_Data")


folders <-list.files()
folders[1]

for(j in folders[1]){
  setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/RawData/Real_Data")
  files <- list.files(j)

    df <- read_csv(paste0(j, '/', files),
                     col_names = c("timestamp", "Ask", "Bid", "AskVolume", "BidVolume"),
                     #col_types = cols(DATE=col_character(), TIME=col_character(), Bid=col_double(), Ask=col_double(), LAST=col_double(), VOLUME=col_double(), FLAGS=col_integer()),
                     #delim = "\t", 
                   na = "", skip = 1) %>%
      rename_with(~ gsub("[<>]", "", .x)) %>%
      mutate(datetime = as_datetime(timestamp / 1000),
             date = as.Date(datetime),
             time = format(datetime, "%H:%M:%S")
             ) %>%
      #mutate(Datetime = as.POSIXct(paste(DATE, TIME), format = "%Y.%m.%d %H:%M:%OS", tz = "UTC")) %>%
      arrange(datetime) %>%
      #fill(Bid, Ask, .direction = "down") %>%
      #mutate(Timestamp = as.numeric(Datetime) * 1000) %>%
      #distinct(Timestamp, .keep_all = TRUE) %>% 
      select(datetime, timestamp, Ask, Bid)
    
    
    setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/Codes_Run_models")
    source("HighFrequencyFunctions.R")
    CleanedData <- Cleaning_High_Frequency_ask(df, 100000)
    
    
    write_csv(CleanedData, paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/Clean_data/Clean_ask_", files))
}



























