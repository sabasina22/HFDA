library("tidyverse")

library("tidyr")
library("lubridate")


options(digits.secs = 3)
options(scipen = 999)

setwd("/PATH/TO/CLOUD_DRIVE/My Drive/Research/DTS/Programming/High Frequency/Data/RawData/EURUSD_July24")


folders <-list.files()
folders[1]

library(readr)
library(dplyr)


# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

raw_data_path <- paste0(
  "/PATH/TO/",
  "CLOUD_DRIVE/My Drive/",
  "Research/DTS/Programming/High Frequency/Data/RawData/",
  "EURUSD_July24"
)

code_path <- paste0(
  "/PATH/TO/",
  "CLOUD_DRIVE/My Drive/",
  "Research/DTS/Programming/High Frequency/Codes/",
  "Codes_Run_models"
)

output_path <- paste0(
  "/PATH/TO/",
  "CLOUD_DRIVE/My Drive/",
  "Research/DTS/Programming/High Frequency/Data/Clean_data"
)

dir.create(
  output_path,
  recursive = TRUE,
  showWarnings = FALSE
)

source(
  file.path(
    code_path,
    "HighFrequencyFunctions.R"
  )
)

# Find the folders inside EURUSD_July24
folders <- list.dirs(
  path = raw_data_path,
  recursive = FALSE,
  full.names = FALSE
)

# Use folders[1] to process only the first folder.
# Change it to folders to process every folder.
folders_to_process <- folders[1]

# ------------------------------------------------------------
# Process each selected folder
# ------------------------------------------------------------

for (j in folders_to_process) {
  
  input_folder <- file.path(
    raw_data_path,
    j
  )
  
  # Find all CSV files in the folder
  files <- sort(list.files(
    path = input_folder,
    pattern = "\\.csv$",
    full.names = TRUE,
    ignore.case = TRUE
  ))
  
  if (length(files) == 0) {
    warning("No CSV files found in: ", input_folder)
    next
  }
  
  valid_data <- list()
  valid_index <- 1
  
  # ----------------------------------------------------------
  # Read and check each CSV file
  # ----------------------------------------------------------
  
  for (file in files) {
    
    current_data <- tryCatch(
      read_csv(
        file,
        col_names = FALSE,
        col_types = cols(
          .default = col_character()
        ),
        na = "",
        skip = 1,
        show_col_types = FALSE
      ),
      error = function(e) {
        warning(
          "Could not read ",
          basename(file),
          ": ",
          conditionMessage(e)
        )
        return(NULL)
      }
    )
    
    if (is.null(current_data)) {
      next
    }
    
    # Check that the file has exactly five columns
    if (ncol(current_data) != 5) {
      warning(
        "Skipping ",
        basename(file),
        ": expected 5 columns but found ",
        ncol(current_data),
        "."
      )
      next
    }
    
    # Assign the column names
    names(current_data) <- c(
      "timestamp_text",
      "Ask",
      "Bid",
      "AskVolume",
      "BidVolume"
    )
    
    # Optionally keep the source filename
    current_data <- current_data %>%
      mutate(
        source_file = basename(file)
      )
    
    valid_data[[valid_index]] <- current_data
    valid_index <- valid_index + 1
  }
  
  # Stop processing this folder if no valid files were found
  if (length(valid_data) == 0) {
    warning(
      "No valid five-column CSV files found in: ",
      input_folder
    )
    next
  }
  
  # ----------------------------------------------------------
  # Merge all valid files
  # ----------------------------------------------------------
  
  combined_data <- bind_rows(valid_data)
  
  message(
    "Folder ", j, ": merged ",
    length(valid_data), " valid files with ",
    nrow(combined_data), " total rows."
  )
  
  # ----------------------------------------------------------
  # Convert and organize the merged data
  # ----------------------------------------------------------
  
  df <- combined_data %>%
    mutate(
      Ask = parse_double(
        Ask,
        na = c("", "NA")
      ),
      
      Bid = parse_double(
        Bid,
        na = c("", "NA")
      ),
      
      AskVolume = parse_double(
        AskVolume,
        na = c("", "NA")
      ),
      
      BidVolume = parse_double(
        BidVolume,
        na = c("", "NA")
      ),
      
      # Example input:
      # "02.07.2024 00:00:00.167"
      datetime = as.POSIXct(
        timestamp_text,
        format = "%d.%m.%Y %H:%M:%OS",
        tz = "UTC"
      ),
      
      # Milliseconds since Unix epoch
      timestamp = round(
        as.numeric(datetime) * 1000
      ),
      
      date = as.Date(
        datetime,
        tz = "UTC"
      ),
      
      time = format(
        datetime,
        format = "%H:%M:%OS3",
        tz = "UTC"
      )
    ) %>%
    filter(
      !is.na(datetime)
    ) %>%
    arrange(datetime) %>%
    select(
      datetime,
      timestamp,
      Ask,
      Bid
    )
  
  # ----------------------------------------------------------
  # Apply the cleaning function
  # ----------------------------------------------------------
  
  CleanedData <- Cleaning_High_Frequency(
    df,
    100000
  )
  
  # ----------------------------------------------------------
  # Save one merged and cleaned file per folder
  # ----------------------------------------------------------
  
  output_file <- file.path(
    output_path,
    paste0(
      "Clean_",
      j,
      ".csv"
    )
  )
  
  write_csv(
    CleanedData,
    output_file
  )
  
  message(
    "Saved: ",
    output_file
  )
}
