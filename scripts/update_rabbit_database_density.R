#!/usr/bin/env Rscript

setwd("~/Documents/GitHub/AusVertPestErad")

get_option <- function(name, default = NULL) {
  arguments <- commandArgs(trailingOnly = TRUE)
  prefix <- paste0(name, "=")
  equals_match <- arguments[startsWith(arguments, prefix)]
  if (length(equals_match) > 0) {
    return(sub(prefix, "", equals_match[[1]], fixed = TRUE))
  }
  position <- match(name, arguments)
  if (!is.na(position) && position < length(arguments)) {
    return(arguments[[position + 1]])
  }
  default
}

database_path <- get_option(
  "--abundance",
  "data/input/rabbit_DB/SI2_DataAbundance.csv"
)
output_directory <- get_option(
  "--output",
  "data/output/rabbit_database_density"
)

if (!file.exists(database_path)) {
  stop(sprintf("Missing rabbit abundance database: %s", database_path), call. = FALSE)
}

abundance <- read.csv(
  database_path,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
required_columns <- c(
  "AustraliaUTMGrid10Km_ID", "RabbitsPerKm", "TransectWidth",
  "AustraliaState", "Year"
)
missing_columns <- setdiff(required_columns, names(abundance))
if (length(missing_columns) > 0) {
  stop(
    sprintf(
      "Rabbit abundance database is missing required columns: %s",
      paste(missing_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}

abundance$RabbitsPerKm <- as.numeric(abundance$RabbitsPerKm)
abundance$TransectWidth <- as.numeric(abundance$TransectWidth)
usable <- abundance[
  is.finite(abundance$RabbitsPerKm) &
    abundance$RabbitsPerKm >= 0 &
    is.finite(abundance$TransectWidth) &
    abundance$TransectWidth > 0,
]
if (nrow(usable) < 20) {
  stop("Too few abundance records have both counts and transect widths.", call. = FALSE)
}

# TransectWidth is treated as the total surveyed strip width in metres.
usable$density_per_km2 <- usable$RabbitsPerKm /
  (usable$TransectWidth / 1000)

# Avoid repeated visits and transects dominating the national screening
# distribution by reducing each 10-km grid cell to its median density.
grid_density <- aggregate(
  density_per_km2 ~ AustraliaUTMGrid10Km_ID,
  data = usable,
  FUN = median,
  na.rm = TRUE
)
names(grid_density)[2] <- "grid_median_density_per_km2"

quantiles <- quantile(
  grid_density$grid_median_density_per_km2,
  probs = c(0.10, 0.50, 0.90),
  names = FALSE,
  na.rm = TRUE,
  type = 7
)
if (!all(is.finite(quantiles)) || quantiles[[1]] <= 0) {
  stop("Rabbit database quantiles did not produce a positive low density.", call. = FALSE)
}

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
write.csv(
  usable,
  file.path(output_directory, "rabbit_abundance_records_with_density.csv"),
  row.names = FALSE
)
write.csv(
  grid_density,
  file.path(output_directory, "rabbit_10km_grid_density_summary.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    metric = c(
      "source_records",
      "records_with_count_and_width",
      "grid_cells_with_density",
      "density_low_per_km2",
      "density_mode_per_km2",
      "density_high_per_km2"
    ),
    value = c(
      nrow(abundance),
      nrow(usable),
      nrow(grid_density),
      quantiles[[1]],
      quantiles[[2]],
      quantiles[[3]]
    ),
    stringsAsFactors = FALSE
  ),
  file.path(output_directory, "rabbit_density_summary.csv"),
  row.names = FALSE
)

cat(sprintf(
  "Rabbit database density scenarios: %.2f / %.2f / %.2f animals per km2\n",
  quantiles[[1]], quantiles[[2]], quantiles[[3]]
))
