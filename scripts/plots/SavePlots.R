# Saved plots are organized by market, instrument, and category:
# <output_dir>/<market>/<instrument>/<category>[/<subfolder>]/<instrument>_<category>_<name>.<device>
# raw: raw quotes before cleaning; data: cleaned data before modeling; modeling: fits,
# diagnostics, and simulation results; other: any other plot of the instrument.
# Batches of plots, such as one plot per hour, use a subfolder such as hourly.

.hfda_plot_categories <- c("raw", "data", "modeling", "other")

.hfda_plot_names <- function(values, label, single = TRUE) {
  if (!is.character(values) || !length(values) || (single && length(values) != 1L) ||
      anyNA(values) || any(!grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", values))) {
    stop(label, " must be ", if (single) "one name" else "names",
         " of letters, digits, '.', '_' or '-'", call. = FALSE)
  }
}

plot_file <- function(instrument, category, name, market = "FX",
                      output_dir = file.path("results", "plots"), device = c("pdf", "png"),
                      subfolder = NULL) {
  device <- match.arg(device)
  .hfda_plot_names(market, "market")
  .hfda_plot_names(instrument, "instrument")
  .hfda_plot_names(name, "name", single = FALSE)
  if (!is.null(subfolder)) .hfda_plot_names(subfolder, "subfolder")
  if (!is.character(category) || length(category) != 1L ||
      !category %in% .hfda_plot_categories) {
    stop("category must be one of: ", paste(.hfda_plot_categories, collapse = ", "),
         call. = FALSE)
  }
  if (!is.character(output_dir) || length(output_dir) != 1L || is.na(output_dir) ||
      !nzchar(output_dir)) stop("output_dir must be one path", call. = FALSE)
  file.path(do.call(file.path, as.list(c(output_dir, market, instrument, category, subfolder))),
            paste0(instrument, "_", category, "_", name, ".", device))
}

# Width and height are in millimetres.
save_plot <- function(plot, instrument, category, name, market = "FX",
                      output_dir = file.path("results", "plots"), device = c("pdf", "png"),
                      width = 400, height = 200, overwrite = FALSE, subfolder = NULL) {
  device <- match.arg(device)
  if (!inherits(plot, "ggplot")) stop("plot must be a ggplot", call. = FALSE)
  path <- plot_file(instrument, category, name, market, output_dir, device, subfolder)
  if (length(path) != 1L) stop("name must be one name", call. = FALSE)
  if (!is.numeric(width) || length(width) != 1L || !is.finite(width) || width <= 0 ||
      !is.numeric(height) || length(height) != 1L || !is.finite(height) || height <= 0 ||
      !is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("width and height must be positive and overwrite TRUE or FALSE", call. = FALSE)
  }
  if (file.exists(path) && !overwrite) stop("Output already exists: ", path, call. = FALSE)
  directory <- dirname(path)
  if (!dir.exists(directory) && !dir.create(directory, recursive = TRUE)) {
    stop("Could not create output directory: ", directory, call. = FALSE)
  }
  ggplot2::ggsave(path, plot, width = width, height = height, units = "mm")
  invisible(path)
}
