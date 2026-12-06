.hfda_clean_column <- function(headers, aliases, supplied, label) {
  if (!is.null(supplied)) {
    if (!is.character(supplied) || length(supplied) != 1L || is.na(supplied) ||
        !supplied %in% headers) stop("Invalid ", label, " column mapping", call. = FALSE)
    return(supplied)
  }
  normalized <- tolower(gsub("[^[:alnum:]]", "", headers))
  found <- headers[normalized %in% aliases]
  if (length(found) > 1L) {
    stop("Ambiguous ", label, " columns; supply columns explicitly", call. = FALSE)
  }
  if (length(found)) found else NULL
}

.hfda_read_quotes <- function(file, columns, delimiter, datetime_format) {
  if (is.null(delimiter)) {
    first <- readLines(file, n = 1L, warn = FALSE)
    delimiter <- if (grepl("\t", first, fixed = TRUE)) "\t" else ","
  }
  header <- names(readr::read_delim(
    file, delim = delimiter, n_max = 0, col_types = readr::cols(.default = "c"),
    show_col_types = FALSE, name_repair = "minimal"
  ))
  if (anyDuplicated(header) || any(!nzchar(header))) {
    stop("Invalid column names in ", file, call. = FALSE)
  }
  find_column <- function(name, aliases) {
    .hfda_clean_column(header, aliases, columns[[name]], name)
  }
  ask <- find_column("ask", c("ask", "askprice"))
  bid <- find_column("bid", c("bid", "bidprice"))
  explicit_timestamp <- !is.null(columns[["timestamp"]])
  explicit_datetime <- !is.null(columns[["datetime"]])
  explicit_split <- !is.null(columns[["date"]]) || !is.null(columns[["time"]])
  explicit_sources <- sum(explicit_timestamp, explicit_datetime, explicit_split)
  if (explicit_sources > 1L) {
    stop("Conflicting time column mappings. Choose timestamp, datetime, or date and time.",
         call. = FALSE)
  }
  detect_time <- explicit_sources == 0L
  timestamp <- if (detect_time || explicit_timestamp) find_column("timestamp", "timestamp")
  datetime <- if (detect_time || explicit_datetime) {
    find_column("datetime", c("datetime", "gmttime"))
  }
  date <- if (detect_time || explicit_split) find_column("date", "date")
  time <- if (detect_time || explicit_split) find_column("time", "time")
  if (is.null(ask) || is.null(bid) ||
      (is.null(timestamp) && is.null(datetime) && (is.null(date) || is.null(time)))) {
    stop("Unsupported columns in ", file, "; specify ask, bid and timestamp or datetime columns",
         call. = FALSE)
  }
  if (!is.null(timestamp)) {
    time_columns <- timestamp
  } else if (!is.null(datetime)) {
    time_columns <- datetime
  } else {
    time_columns <- c(date, time)
  }
  selected <- c(ask, bid, time_columns)
  if (anyDuplicated(selected)) stop("Column mappings must identify distinct columns", call. = FALSE)
  types <- c(setNames(list(readr::col_double(), readr::col_double()), c(ask, bid)),
             setNames(lapply(time_columns, function(x) {
               if (!is.null(timestamp)) readr::col_double() else readr::col_character()
             }), time_columns))
  data <- readr::read_delim(
    file, delim = delimiter, col_types = do.call(readr::cols_only, types),
    show_col_types = FALSE, progress = FALSE, num_threads = 1
  )
  problems <- readr::problems(data)
  if (nrow(problems)) {
    stop("Could not parse ", nrow(problems), " field(s) in ", file,
         " (first problem at row ", problems$row[1], ")", call. = FALSE)
  }
  if (!nrow(data)) return(NULL)
  if (!is.null(timestamp)) {
    milliseconds <- data[[timestamp]]
    if (any(!is.finite(milliseconds)) || any(abs(milliseconds) > 2^53)) {
      stop("Invalid Unix-millisecond timestamp in ", file, call. = FALSE)
    }
    times <- as.POSIXct(milliseconds / 1000, origin = "1970-01-01", tz = "UTC")
  } else {
    text <- if (!is.null(datetime)) data[[datetime]] else paste(data[[date]], data[[time]])
    if (is.null(datetime_format)) {
      first <- text[which(!is.na(text) & nzchar(text))[1]]
      if (is.na(first)) stop("Missing date-times in ", file, call. = FALSE)
      datetime_format <- if (grepl("^[0-9]{2}\\.[0-9]{2}\\.[0-9]{4} ", first)) {
        "%d.%m.%Y %H:%M:%OS"
      } else if (grepl("^[0-9]{4}\\.[0-9]{2}\\.[0-9]{2} ", first)) {
        "%Y.%m.%d %H:%M:%OS"
      } else if (grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2} ", first)) {
        "%Y-%m-%d %H:%M:%OS"
      } else {
        stop("Unrecognized date-time format in ", file, "; specify datetime_format", call. = FALSE)
      }
    }
    times <- suppressWarnings(readr::parse_datetime(
      text, format = datetime_format, locale = readr::locale(tz = "UTC")
    ))
    issues <- readr::problems(times)
    if (nrow(issues) || anyNA(times)) {
      stop("Invalid date-time values in ", file,
           if (nrow(issues)) paste0(" (first problem at row ", issues$row[1] + 1L, ")"),
           call. = FALSE)
    }
    milliseconds <- as.numeric(times) * 1000
  }
  if (anyNA(times) || any(!is.finite(as.numeric(times)))) {
    stop("Invalid date-times in ", file, call. = FALSE)
  }
  data.frame(datetime = times, timestamp = milliseconds,
             Ask = data[[ask]], Bid = data[[bid]])
}

.hfda_raw_files <- function(input) {
  if (!is.character(input) || !length(input) || anyNA(input) || any(!nzchar(input))) {
    stop("input must name one folder or one or more files", call. = FALSE)
  }
  if (length(input) == 1L && dir.exists(input)) {
    files <- sort(list.files(input, pattern = "[.](csv|tsv|txt)$",
                             full.names = TRUE, ignore.case = TRUE))
    default_name <- basename(normalizePath(input, mustWork = TRUE))
    source_dir <- dirname(normalizePath(input, mustWork = TRUE))
  } else {
    files <- input
    default_name <- if (length(files) == 1L) tools::file_path_sans_ext(basename(files)) else NULL
    source_dir <- dirname(files[1])
  }
  if (!length(files) || any(!file.exists(files)) || any(dir.exists(files)) ||
      anyDuplicated(normalizePath(files, mustWork = TRUE))) {
    stop("input must identify distinct existing raw files", call. = FALSE)
  }
  list(files = files, default_name = default_name, source_dir = source_dir)
}

.hfda_check_read_options <- function(columns, delimiter, datetime_format) {
  if (!is.list(columns) || (length(columns) &&
      (is.null(names(columns)) || anyDuplicated(names(columns)) ||
       any(!names(columns) %in% c("ask", "bid", "timestamp", "datetime", "date", "time"))))) {
    stop("columns must be a named list of supported column mappings", call. = FALSE)
  }
  if (!is.null(delimiter) && (!is.character(delimiter) || length(delimiter) != 1L ||
                              is.na(delimiter) || nchar(delimiter) != 1L)) {
    stop("delimiter must be one character", call. = FALSE)
  }
  if (!is.null(datetime_format) && (!is.character(datetime_format) ||
      length(datetime_format) != 1L || is.na(datetime_format) || !nzchar(datetime_format))) {
    stop("datetime_format must be a nonempty format string", call. = FALSE)
  }
}

.hfda_read_raw_files <- function(files, columns, delimiter, datetime_format) {
  empty <- files[file.info(files)$size == 0]
  if (length(empty)) warning("Skipping ", length(empty), " empty file(s): ",
                             paste(basename(empty), collapse = ", "), call. = FALSE)
  files <- setdiff(files, empty)
  if (!length(files)) stop("No nonempty raw files found", call. = FALSE)
  parts <- lapply(files, .hfda_read_quotes, columns = columns, delimiter = delimiter,
                  datetime_format = datetime_format)
  if (any(vapply(parts, is.null, logical(1)))) {
    warning("Skipping header-only file(s): ",
            paste(basename(files[vapply(parts, is.null, logical(1))]), collapse = ", "),
            call. = FALSE)
  }
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) stop("No raw quote rows found", call. = FALSE)
  data <- if (length(parts) == 1L) parts[[1]] else do.call(rbind, parts)
  rm(parts)
  if (is.unsorted(data$timestamp)) data <- data[order(data$timestamp, method = "radix"), ]
  rownames(data) <- NULL
  data
}

# Reads raw quotes as the cleaner does, without cleaning them: files are merged in
# filename order and sorted by time. Returns datetime, timestamp, Ask, and Bid.
read_raw_quotes <- function(input, columns = list(), delimiter = NULL, datetime_format = NULL) {
  files <- .hfda_raw_files(input)$files
  .hfda_check_read_options(columns, delimiter, datetime_format)
  .hfda_read_raw_files(files, columns, delimiter, datetime_format)
}

# Inputs under data/raw/ are cleaned into the same subfolders of data/clean/,
# such as data/raw/FX/<instrument> into data/clean/FX/; other inputs into data/clean/.
.hfda_clean_directory <- function(source_dir) {
  raw_root <- normalizePath(file.path("data", "raw"), winslash = "/", mustWork = FALSE)
  source_dir <- normalizePath(source_dir, winslash = "/", mustWork = TRUE)
  prefix <- paste0(raw_root, "/")
  if (!startsWith(source_dir, prefix)) return(file.path("data", "clean"))
  file.path("data", "clean", substring(source_dir, nchar(prefix) + 1L))
}

clean_high_frequency <- function(input, tick_multiplier, price = "pure",
                                 output_file = NULL, duplicates = "keep",
                                 fill_missing = FALSE, columns = list(),
                                 delimiter = NULL, datetime_format = NULL,
                                 scripts_dir = file.path("scripts", "modeling"),
                                 overwrite = FALSE) {
  price <- match.arg(price, c("pure", "bid", "ask", "mid"))
  duplicates <- match.arg(duplicates, c("keep", "first", "last"))
  if (!is.numeric(tick_multiplier) || length(tick_multiplier) != 1L ||
      !is.finite(tick_multiplier) || tick_multiplier <= 0) {
    stop("tick_multiplier must be positive and finite", call. = FALSE)
  }
  raw_files <- .hfda_raw_files(input)
  files <- raw_files$files
  if (!is.logical(fill_missing) || length(fill_missing) != 1L || is.na(fill_missing) ||
      !is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("fill_missing and overwrite must be TRUE or FALSE", call. = FALSE)
  }
  .hfda_check_read_options(columns, delimiter, datetime_format)
  if (is.null(output_file)) {
    if (is.null(raw_files$default_name)) {
      stop("Provide output_file when combining multiple files", call. = FALSE)
    }
    output_file <- file.path(.hfda_clean_directory(raw_files$source_dir),
                             paste0("Clean_", raw_files$default_name, ".csv"))
  }
  if (!is.character(output_file) || length(output_file) != 1L ||
      is.na(output_file) || !nzchar(output_file)) stop("Invalid output_file", call. = FALSE)
  if (file.exists(output_file) && !overwrite) {
    stop("Output already exists: ", output_file, call. = FALSE)
  }
  if (file.exists(output_file) &&
      normalizePath(output_file) %in% normalizePath(files)) {
    stop("Output must not overwrite an input file", call. = FALSE)
  }
  helper <- file.path(scripts_dir, "HighFrequencyFunctions.R")
  if (!file.exists(helper)) stop("Required script not found: ", helper, call. = FALSE)
  env <- new.env(parent = environment())
  source(helper, local = env)

  data <- .hfda_read_raw_files(files, columns, delimiter, datetime_format)
  if (fill_missing) {
    for (column in c("Ask", "Bid")) {
      values <- data[[column]]
      last <- cummax(ifelse(!is.na(values), seq_along(values), 0L))
      values[last > 0L] <- values[last[last > 0L]]
      data[[column]] <- values
    }
  }
  if (any(!is.finite(data$Ask)) || any(!is.finite(data$Bid))) {
    stop("Ask and Bid must be finite; use fill_missing = TRUE for partial quote updates",
         call. = FALSE)
  }
  if (duplicates != "keep") {
    data <- data[!duplicated(data$timestamp, fromLast = duplicates == "last"), ]
  }
  cleaner <- switch(price, pure = env$clean_pure_price,
                    bid = env$clean_bid_price,
                    ask = env$clean_ask_price,
                    mid = env$clean_mid_price)
  cleaned <- cleaner(data, tick_multiplier)
  output_dir <- dirname(output_file)
  if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE)) {
    stop("Could not create output directory: ", output_dir, call. = FALSE)
  }
  temporary <- tempfile(pattern = ".clean-", tmpdir = output_dir)
  on.exit(unlink(temporary), add = TRUE)
  seconds <- floor(cleaned$timestamp / 1000)
  microseconds <- round((cleaned$timestamp - seconds * 1000) * 1000)
  carry <- microseconds == 1000000
  seconds[carry] <- seconds[carry] + 1
  microseconds[carry] <- 0
  cleaned$datetime <- paste0(
    format(as.POSIXct(seconds, origin = "1970-01-01", tz = "UTC"),
           "%Y-%m-%dT%H:%M:%S", tz = "UTC"),
    sprintf(".%06dZ", as.integer(microseconds))
  )
  readr::write_csv(cleaned, temporary)
  if (!file.rename(temporary, output_file)) {
    stop("Could not move cleaned output to ", output_file, call. = FALSE)
  }
  invisible(output_file)
}
