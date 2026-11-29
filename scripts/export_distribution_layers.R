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

for (package in c("terra", "rnaturalearth")) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(sprintf("Install the %s package before exporting distribution layers.", package), call. = FALSE)
  }
}

taxa_path <- get_option("--taxa", "data/input/ala_taxa.csv")
raw_directory <- get_option("--raw", "data/raw/ala")
authoritative_path <- get_option(
  "--authoritative",
  "data/input/authoritative_distribution_scenarios.csv"
)
rabbit_extent_path <- get_option(
  "--rabbit-probable-extent",
  "data/raw/national_distribution/rabbit_2026_probable_extent.geojson"
)
pig_layer_path <- get_option(
  "--pig-layer",
  "data/raw/national_distribution/abares_2024_feral_pig/feral_pig_ln(intensity).tif"
)
deer_layer_path <- get_option(
  "--deer-layer",
  "data/raw/national_distribution/abares_2026_all_deer_occurrence.tif"
)
output_directory <- get_option(
  "--output",
  "data/output/spatial_layers"
)
resolution_metres <- as.integer(get_option("--resolution-metres", "20000"))

if (is.na(resolution_metres) || resolution_metres <= 0) {
  stop("--resolution-metres must be a positive integer.", call. = FALSE)
}
for (path in c(taxa_path, raw_directory, authoritative_path,
               rabbit_extent_path, pig_layer_path, deer_layer_path)) {
  if (!file.exists(path) && !dir.exists(path)) {
    stop(sprintf("Missing spatial input: %s", path), call. = FALSE)
  }
}

taxa <- read.csv(taxa_path, stringsAsFactors = FALSE)
authoritative <- read.csv(authoritative_path, stringsAsFactors = FALSE)
required_taxa <- c("analysis_unit", "scientific_name")
required_authoritative <- c("analysis_unit", "distribution_source", "distribution_rule")
if (length(setdiff(required_taxa, names(taxa))) > 0) {
  stop("The taxa file is missing required columns.", call. = FALSE)
}
if (length(setdiff(required_authoritative, names(authoritative))) > 0) {
  stop("The authoritative distribution file is missing provenance columns.", call. = FALSE)
}

grid <- terra::rast(
  xmin = -2500000,
  xmax = 2500000,
  ymin = -5000000,
  ymax = -500000,
  resolution = resolution_metres,
  crs = "EPSG:3577"
)
rabbit_extent <- terra::vect(rabbit_extent_path)
if (!terra::same.crs(rabbit_extent, grid)) {
  rabbit_extent <- terra::project(rabbit_extent, terra::crs(grid))
}
rabbit_presence <- terra::rasterize(rabbit_extent, grid, field = 1, touches = TRUE)
aus_land <- terra::project(
  terra::vect(rnaturalearth::ne_countries(
    country = "Australia",
    returnclass = "sf"
  )),
  terra::crs(grid)
)
cat_landmass <- terra::rasterize(aus_land, grid, field = 1, touches = TRUE)
pig <- terra::rast(pig_layer_path)
deer <- terra::rast(deer_layer_path)
if (!terra::same.crs(deer, grid)) {
  deer <- terra::project(deer, terra::crs(grid), method = "near")
}

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
index <- list()
processed_units <- character()
write_layer <- function(raster, stem, method, source, rule, analysis_unit) {
  tif_path <- file.path(output_directory, paste0(stem, ".tif"))
  gpkg_path <- file.path(output_directory, paste0(stem, ".gpkg"))
  terra::writeRaster(raster, tif_path, overwrite = TRUE, filetype = "GTiff")
  polygons <- terra::as.polygons(raster, dissolve = TRUE, na.rm = TRUE)
  terra::writeVector(polygons, gpkg_path, layer = stem, overwrite = TRUE)
  data.frame(
    analysis_unit = analysis_unit,
    raster_path = tif_path,
    vector_path = gpkg_path,
    method = method,
    source = source,
    rule = rule,
    stringsAsFactors = FALSE
  )
}

for (index_row in seq_len(nrow(taxa))) {
  analysis_unit <- taxa$analysis_unit[[index_row]]
  scientific_name <- taxa$scientific_name[[index_row]]
  if (analysis_unit %in% processed_units) {
    next
  }
  file_stem <- gsub("[^a-z0-9]+", "_", tolower(scientific_name))
  authoritative_row <- authoritative[
    authoritative$analysis_unit == analysis_unit,
    ,
    drop = FALSE
  ]
  if (nrow(authoritative_row) > 1) {
    stop(sprintf("Multiple authoritative rows for %s.", analysis_unit), call. = FALSE)
  }

  if (analysis_unit == "pigs") {
    threshold <- log(0.001)
    pig_layers <- c("Lower_CI", "Median", "Upper_CI")
    for (layer_name in pig_layers) {
      footprint <- terra::ifel(pig[[layer_name]] >= threshold, 1, NA)
      stem <- paste0("pigs_", tolower(layer_name), "_footprint")
      index[[length(index) + 1L]] <- write_layer(
        footprint,
        stem,
        "ABARES/CSIRO relative-intensity footprint",
        authoritative_row$distribution_source,
        paste0("Cells with log relative intensity >= log(0.001); ", layer_name),
        analysis_unit
      )
    }
    processed_units <- c(processed_units, analysis_unit)
    next
  }

  if (analysis_unit == "deer") {
    layer <- terra::ifel(!is.na(deer), 1, NA)
    index[[length(index) + 1L]] <- write_layer(
      layer,
      "deer_combined_occurrence",
      "ABARES combined verified and modelled occurrence",
      authoritative_row$distribution_source,
      authoritative_row$distribution_rule,
      analysis_unit
    )
    processed_units <- c(processed_units, analysis_unit)
    next
  }

  if (analysis_unit == "rabbits") {
    record_path <- file.path(
      raw_directory,
      paste0(gsub("[^a-z0-9]+", "_", tolower(scientific_name)), ".csv")
    )
    records <- read.csv(record_path, stringsAsFactors = FALSE)
    coordinates <- records[
      is.finite(records$decimalLatitude) &
        is.finite(records$decimalLongitude),
      c("decimalLongitude", "decimalLatitude")
    ]
    points <- terra::project(
      terra::vect(
        coordinates,
        geom = c("decimalLongitude", "decimalLatitude"),
        crs = "EPSG:4326"
      ),
      terra::crs(grid)
    )
    cells <- unique(terra::cellFromXY(grid, terra::crds(points)))
    cells <- cells[
      !is.na(cells) &
        !is.na(terra::values(cat_landmass)[cells])
    ]
    ala_presence <- grid
    terra::values(ala_presence) <- NA
    ala_presence[cells] <- 1
    index[[length(index) + 1L]] <- write_layer(
      ala_presence,
      "rabbits_ala_occupied_cells",
      "Land-clipped ALA occupied 20-km cells",
      "Atlas of Living Australia records",
      "Finite Australian occurrence coordinates, including Tasmania, assigned to the common EPSG:3577 20-km grid.",
      analysis_unit
    )
    rabbit_combined <- terra::mask(
      terra::cover(rabbit_presence, ala_presence),
      cat_landmass
    )
    index[[length(index) + 1L]] <- write_layer(
      rabbit_combined,
      "rabbits_probable_extent_plus_ala",
      "DCCEEW probable extent plus ALA occupied 20-km cells",
      authoritative_row$distribution_source,
      paste0(
        authoritative_row$distribution_rule,
        " Unioned with land-clipped ALA occurrence cells, including Tasmania."
      ),
      analysis_unit
    )
    processed_units <- c(processed_units, analysis_unit)
    next
  }

  if (analysis_unit == "cats") {
    record_path <- file.path(
      raw_directory,
      paste0(gsub("[^a-z0-9]+", "_", tolower(scientific_name)), ".csv")
    )
    records <- read.csv(record_path, stringsAsFactors = FALSE)
    coordinates <- records[
      is.finite(records$decimalLatitude) &
        is.finite(records$decimalLongitude),
      c("decimalLongitude", "decimalLatitude")
    ]
    points <- terra::project(
      terra::vect(
        coordinates,
        geom = c("decimalLongitude", "decimalLatitude"),
        crs = "EPSG:4326"
      ),
      terra::crs(grid)
    )
    cells <- unique(terra::cellFromXY(grid, terra::crds(points)))
    cells <- cells[
      !is.na(cells) &
        !is.na(terra::values(cat_landmass)[cells])
    ]
    ala_presence <- grid
    terra::values(ala_presence) <- NA
    ala_presence[cells] <- 1
    index[[length(index) + 1L]] <- write_layer(
      ala_presence,
      "cats_ala_occupied_cells",
      "Land-clipped ALA occupied 20-km cells",
      "Atlas of Living Australia records",
      "Finite Australian occurrence coordinates, including Tasmania, assigned to the common EPSG:3577 20-km grid.",
      analysis_unit
    )
    cat_distribution <- terra::cover(cat_landmass, ala_presence)
    index[[length(index) + 1L]] <- write_layer(
      cat_distribution,
      "cats_national_landmass_plus_ala",
      "National landmass proxy plus land-clipped ALA occurrence",
      authoritative_row$distribution_source,
      paste0(
        authoritative_row$distribution_rule,
        " Spatial geometry is a landmass proxy supplemented by land-clipped ALA records, including Tasmania."
      ),
      analysis_unit
    )
    processed_units <- c(processed_units, analysis_unit)
    next
  }

  record_path <- file.path(raw_directory, paste0(file_stem, ".csv"))
  if (!file.exists(record_path)) {
    stop(sprintf("Missing ALA records: %s", record_path), call. = FALSE)
  }
  records <- read.csv(record_path, stringsAsFactors = FALSE)
  coordinates <- records[
    is.finite(records$decimalLatitude) & is.finite(records$decimalLongitude),
    c("decimalLongitude", "decimalLatitude")
  ]
  if (nrow(coordinates) == 0) {
    stop(sprintf("No finite ALA coordinates found for %s.", scientific_name), call. = FALSE)
  }
  points <- terra::vect(
    coordinates,
    geom = c("decimalLongitude", "decimalLatitude"),
    crs = "EPSG:4326"
  )
  projected_points <- terra::project(points, terra::crs(grid))
  cells <- unique(terra::cellFromXY(grid, terra::crds(projected_points)))
  cells <- cells[!is.na(cells)]
  layer <- grid
  terra::values(layer) <- NA
  layer[cells] <- 1
  index[[length(index) + 1L]] <- write_layer(
    layer,
    paste0(file_stem, "_ala_occupied_cells"),
    "ALA occurrence-derived occupied 20-km cells",
    "Atlas of Living Australia records",
    "Finite occurrence coordinates assigned to the common EPSG:3577 20-km grid.",
    analysis_unit
  )
  processed_units <- c(processed_units, analysis_unit)
}

index <- do.call(rbind, index)
write.csv(index, file.path(output_directory, "spatial_layer_index.csv"), row.names = FALSE)
message(sprintf("wrote %d spatial layer records to %s", nrow(index), normalizePath(output_directory)))
