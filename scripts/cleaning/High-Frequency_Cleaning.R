library("tidyverse")
library("dplyr")
library("tidyr")


options(digits.secs = 3)
options(scipen = 999)

setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/RawData/2024")


folders <-list.files()
folders[6]

for(j in folders[6]){
  setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/RawData/2024")
  files <- list.files(j)

    df <- read_delim(paste0(j, '/', files),
                     col_names = c("DATE", "TIME", "Bid", "Ask", "LAST", "VOLUME", "FLAGS"),
                     col_types = cols(DATE=col_character(), TIME=col_character(), Bid=col_double(), Ask=col_double(), LAST=col_double(), VOLUME=col_double(), FLAGS=col_integer()),
                     delim = "\t", na = "", skip = 1) %>%
      rename_with(~ gsub("[<>]", "", .x)) %>%
      mutate(Datetime = as.POSIXct(paste(DATE, TIME), format = "%Y.%m.%d %H:%M:%OS", tz = "UTC")) %>%
      arrange(Datetime) %>%
      fill(Bid, Ask, .direction = "down") %>%
      mutate(Timestamp = as.numeric(Datetime) * 1000) %>%
      distinct(Timestamp, .keep_all = TRUE) %>% 
      select(Datetime, Timestamp, Bid, Ask)
    
    
    setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Codes/Codes_Run_models")
    source("HighFrequencyFunctions.R")
    CleanedData <- Cleaning_High_Frequency(df, 1000)
    
    
    write_csv(CleanedData, paste0("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/Clean_data/Clean_", files))
}



























