source("scripts/modeling/Cleaning.R")
root <- tempfile("hfda-cleaning-")
dir.create(root)
on.exit(unlink(root, recursive = TRUE), add = TRUE)
raw <- file.path(root, "raw")
dir.create(raw)
output <- file.path(root, "clean.csv")
writeLines(c("Gmt time,Ask,Bid,AskVolume,BidVolume",
             "15.07.2024 12:00:02.000,1.0003,1.0001,1,1",
             "15.07.2024 12:00:00.123,1.0002,1.0000,1,1"),
           file.path(raw, "one.csv"))
writeLines(c("timestamp,askPrice,bidPrice,askVolume,bidVolume",
             "1721044800123,1.0002,1.0000,1,1",
             "1721044801000,1.0003,1.0001,1,1"),
           file.path(raw, "two.csv"))
writeLines(c("<DATE>\t<TIME>\t<BID>\t<ASK>\t<LAST>\t<VOLUME>\t<FLAGS>",
             "2024.07.15\t12:00:03.456\t1.0002\t1.0004\t0\t0\t0"),
           file.path(raw, "three.tsv"))
file.create(file.path(raw, "empty.csv"))
warnings <- character()
result <- withCallingHandlers(
  clean_high_frequency(raw, 10000, output_file = output),
  warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
cleaned <- readr::read_csv(result, show_col_types = FALSE)
stopifnot(length(warnings) == 1L, grepl("empty", warnings),
          nrow(cleaned) == 5L, !is.unsorted(cleaned$timestamp),
          sum(duplicated(cleaned$timestamp)) == 1L,
          all(c("datetime", "timestamp", "Ask", "Bid", "Pure", "Return") %in% names(cleaned)),
          all(abs(as.numeric(cleaned$datetime) * 1000 - cleaned$timestamp) < 0.001),
          identical(cleaned$Return, round(cleaned$Return)))
stopifnot(grepl("12:00:00.123000Z", readLines(output)[2], fixed = TRUE))
stopifnot(inherits(try(clean_high_frequency(raw, 10000, output_file = output),
                       silent = TRUE), "try-error"))
suppressWarnings(clean_high_frequency(raw, 10000, output_file = output,
                                      duplicates = "first", overwrite = TRUE))
stopifnot(nrow(readr::read_csv(output, show_col_types = FALSE)) == 4L)
raw_quotes <- suppressWarnings(read_raw_quotes(raw))
stopifnot(identical(names(raw_quotes), c("datetime", "timestamp", "Ask", "Bid")),
          nrow(raw_quotes) == 5L, !is.unsorted(raw_quotes$timestamp),
          inherits(raw_quotes$datetime, "POSIXct"), identical(rownames(raw_quotes),
                                                              as.character(1:5)),
          raw_quotes$Ask[5] == 1.0004, raw_quotes$Bid[5] == 1.0002,
          inherits(try(read_raw_quotes(file.path(root, "missing")), silent = TRUE),
                   "try-error"))

custom <- file.path(root, "custom.csv")
writeLines(c("when,sell,buy", "2024-07-15 12:00:00.000,1.0002,1.0000",
             "2024-07-15 12:00:01.000,,1.0001"), custom)
cols <- list(datetime = "when", ask = "sell", bid = "buy")
stopifnot(inherits(try(clean_high_frequency(custom, 10000, output_file = output,
                                           columns = cols, overwrite = TRUE), silent = TRUE),
                   "try-error"))
clean_high_frequency(custom, 10000, output_file = output, price = "bid",
                     columns = cols, fill_missing = TRUE, overwrite = TRUE)
custom_result <- readr::read_csv(output, show_col_types = FALSE)
stopifnot(nrow(custom_result) == 2L, custom_result$Ask[2] == 1.0002,
          identical(custom_result$Return, c(0, 1)))

mapped_time <- file.path(root, "mapped-time.csv")
writeLines(c("timestamp,time_stamp,when,date,clock,Ask,Bid",
             "0,1000,2024-07-15 12:00:01.000,2024-07-15,12:00:02.000,1.0002,1.0000"),
           mapped_time)
time_mappings <- list(list(timestamp = "time_stamp"), list(datetime = "when"),
                      list(time = "clock"))
for (i in seq_along(time_mappings)) {
  clean_high_frequency(mapped_time, 10000, output_file = output,
                       columns = time_mappings[[i]], overwrite = TRUE)
  mapped_result <- readr::read_csv(output, show_col_types = FALSE)
  stopifnot(identical(mapped_result$timestamp, c(1000, 1721044801000, 1721044802000)[i]))
}
for (columns in list(list(timestamp = "timestamp", datetime = "when"),
                     list(timestamp = "timestamp", date = "date"),
                     list(datetime = "when", time = "clock"))) {
  err <- tryCatch(clean_high_frequency(mapped_time, 10000, output_file = output,
                                        columns = columns, overwrite = TRUE),
                  error = conditionMessage)
  stopifnot(grepl("Conflicting time column mappings", err, fixed = TRUE))
}

repo <- getwd()
project <- file.path(root, "project")
instrument_dir <- file.path(project, "data", "raw", "FX", "TEST_July_2024")
dir.create(instrument_dir, recursive = TRUE)
writeLines(c("timestamp,Ask,Bid", "1721044800000,1.0002,1.0000"),
           file.path(instrument_dir, "ticks.csv"))
writeLines(c("timestamp,Ask,Bid", "1721044800000,1.0002,1.0000"),
           file.path(project, "outside.csv"))
setwd(project)
default_outputs <- tryCatch(c(
  clean_high_frequency("data/raw/FX/TEST_July_2024", 10000,
                       scripts_dir = file.path(repo, "scripts", "modeling")),
  clean_high_frequency("data/raw/FX/TEST_July_2024/ticks.csv", 10000,
                       scripts_dir = file.path(repo, "scripts", "modeling")),
  clean_high_frequency("outside.csv", 10000,
                       scripts_dir = file.path(repo, "scripts", "modeling"))
), finally = setwd(repo))
stopifnot(identical(default_outputs,
                    c(file.path("data", "clean", "FX", "Clean_TEST_July_2024.csv"),
                      file.path("data", "clean", "FX", "TEST_July_2024", "Clean_ticks.csv"),
                      file.path("data", "clean", "Clean_outside.csv"))),
          all(file.exists(file.path(project, default_outputs))))

bad <- file.path(root, "bad.csv")
writeLines(c("timestamp,Ask,Bid", "1721044800000,1.0000,1.0000"), bad)
before <- readBin(output, "raw", n = file.info(output)$size)
stopifnot(inherits(try(clean_high_frequency(bad, 10000, output_file = output,
                                           overwrite = TRUE), silent = TRUE), "try-error"),
          identical(before, readBin(output, "raw", n = file.info(output)$size)))
writeLines(c("Gmt time,Ask,Bid", "invalid,1.0002,1.0000"), bad)
stopifnot(inherits(try(clean_high_frequency(bad, 10000, output_file = output,
                                           overwrite = TRUE), silent = TRUE), "try-error"))
writeLines(c("timestamp,Ask,Bid", "1721044800000,invalid,1.0000"), bad)
stopifnot(inherits(try(clean_high_frequency(bad, 10000, output_file = output,
                                           overwrite = TRUE), silent = TRUE), "try-error"))
