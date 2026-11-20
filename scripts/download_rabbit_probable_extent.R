get_option <- function(name, default = NULL) {
  arguments <- commandArgs(trailingOnly = TRUE)
  equals_prefix <- paste0(name, "=")
  equals_match <- arguments[startsWith(arguments, equals_prefix)]
  if (length(equals_match) > 0) {
    return(sub(equals_prefix, "", equals_match[[1]], fixed = TRUE))
  }
  position <- match(name, arguments)
  if (!is.na(position) && position < length(arguments)) {
    return(arguments[[position + 1]])
  }
  default
}

if (!requireNamespace("sf", quietly = TRUE)) {
  stop("Install the sf package before downloading the rabbit probable-extent layer.", call. = FALSE)
}

download_url <- get_option(
  "--url",
  paste0(
    "https://services1.arcgis.com/gtRkYQyUQLMTM1uS/arcgis/rest/services/",
    "rabbit_range/FeatureServer/0/query?where=1%3D1&outFields=*&",
    "returnGeometry=true&f=geojson"
  )
)
output_path <- get_option(
  "--output",
  "data/raw/national_distribution/rabbit_2026_probable_extent.geojson"
)

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
utils::download.file(download_url, output_path, mode = "wb", method = "libcurl")

rabbit_extent <- sf::st_read(output_path, quiet = TRUE)
if (nrow(rabbit_extent) == 0 || any(sf::st_is_empty(rabbit_extent))) {
  stop("The downloaded rabbit probable-extent layer is empty.", call. = FALSE)
}

area_km2 <- sum(as.numeric(sf::st_area(sf::st_transform(rabbit_extent, 3577)))) / 1e6
message(
  sprintf(
    "Downloaded %d rabbit probable-extent feature(s); modelled area: %.0f km2",
    nrow(rabbit_extent),
    area_km2
  )
)
