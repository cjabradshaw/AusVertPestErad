setwd("~/Documents/GitHub/AusVertPestErad")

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
    stop(
      sprintf("install %s package before calculating spatial distributions", package),
      call. = FALSE
    )
  }
}

taxa_path <- get_option("--taxa", "data/input/ala_taxa.csv")
raw_directory <- get_option("--raw", "data/raw/ala")
density_path <- get_option("--density", "data/input/density_parameters.csv")
source_registry_path <- get_option("--source-registry", "data/input/source_register.csv")
reference_benchmarks_path <- get_option(
  "--reference-benchmarks",
  "data/input/reference_benchmarks.csv"
)
rabbit_extent_path <- get_option(
  "--rabbit-probable-extent",
  "data/raw/national_distribution/rabbit_2026_probable_extent.geojson"
)
output_directory <- get_option("--output", "data/output/ala_distribution_density")
resolution_metres <- as.integer(get_option("--resolution-metres", "20000"))
minimum_cells <- as.integer(get_option("--minimum-cells", "5"))

if (is.na(resolution_metres) || resolution_metres <= 0 ||
    is.na(minimum_cells) || minimum_cells < 1) {
  stop("grid resolution & minimum cells must be positive integers", call. = FALSE)
}
if (!file.exists(rabbit_extent_path)) {
  stop(
    sprintf(
      "Missing 2026 rabbit probable-extent layer: %s. Run scripts/download_rabbit_probable_extent.R first.",
      rabbit_extent_path
    ),
    call. = FALSE
  )
}

taxa <- read.csv(taxa_path, stringsAsFactors = FALSE)
required_taxa_columns <- c("analysis_unit", "scientific_name")
missing_taxa_columns <- setdiff(required_taxa_columns, names(taxa))
if (length(missing_taxa_columns) > 0) {
  stop(
    sprintf(
      "taxa file missing required columns: %s",
      paste(missing_taxa_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}

density_parameters <- read.csv(density_path, stringsAsFactors = FALSE, na.strings = c("", "NA"))
required_density_columns <- c(
  "scientific_name", "density_method", "adult_mass_kg", "adult_mass_se_kg",
  "allometry_applicable",
  "lower_density_multiplier", "upper_density_multiplier",
  "direct_density_low_per_km2", "direct_density_mode_per_km2",
  "direct_density_high_per_km2", "parameter_note"
)
missing_density_columns <- setdiff(required_density_columns, names(density_parameters))
if (length(missing_density_columns) > 0) {
  stop(
    sprintf(
      "Density parameter file missing required columns: %s",
      paste(missing_density_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}
if (any(!is.finite(density_parameters$adult_mass_kg)) ||
    any(!is.finite(density_parameters$adult_mass_se_kg)) ||
    any(density_parameters$adult_mass_kg <= 0) ||
    any(density_parameters$adult_mass_se_kg < 0)) {
  stop("Adult masses must be finite and positive, with non-negative standard errors.", call. = FALSE)
}
if (anyDuplicated(density_parameters$scientific_name)) {
  stop("density parameters must contain 1 row / scientific_name", call. = FALSE)
}

source_registry <- read.csv(source_registry_path, stringsAsFactors = FALSE)
required_source_columns <- c(
  "analysis_unit", "evidence_type", "pipeline_role", "source_url", "integration_status"
)
missing_source_columns <- setdiff(required_source_columns, names(source_registry))
if (length(missing_source_columns) > 0) {
  stop(
    sprintf(
      "Source register missing required columns: %s",
      paste(missing_source_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}

reference_benchmarks <- read.csv(
  reference_benchmarks_path,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
required_benchmark_columns <- c(
  "analysis_unit", "benchmark_name", "value", "units", "reference_year",
  "source_url", "interpretation"
)
missing_benchmark_columns <- setdiff(required_benchmark_columns, names(reference_benchmarks))
if (length(missing_benchmark_columns) > 0) {
  stop(
    sprintf(
      "reference benchmark file missing required columns: %s",
      paste(missing_benchmark_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}

grid <- terra::rast(
  xmin = -2500000,
  xmax = 2500000,
  ymin = -4500000,
  ymax = -500000,
  resolution = resolution_metres,
  crs = "EPSG:3577"
)
cell_area_km2 <- (resolution_metres / 1000)^2
rabbit_probable_extent <- terra::vect(rabbit_extent_path)
if (terra::nrow(rabbit_probable_extent) == 0) {
  stop("The 2026 rabbit probable-extent layer is empty.", call. = FALSE)
}
if (!terra::same.crs(rabbit_probable_extent, grid)) {
  rabbit_probable_extent <- terra::project(
    rabbit_probable_extent,
    terra::crs(grid)
  )
}
rabbit_presence <- terra::rasterize(
  rabbit_probable_extent,
  grid,
  field = 1,
  touches = TRUE
)
rabbit_occupied_cells <- which(!is.na(terra::values(rabbit_presence)))
rabbit_area_km2 <- sum(terra::expanse(rabbit_probable_extent, unit = "km"))
aus_land <- terra::project(
  terra::vect(rnaturalearth::ne_countries(
    country = "Australia",
    returnclass = "sf"
  )),
  terra::crs(grid)
)
land_presence <- terra::rasterize(aus_land, grid, field = 1, touches = TRUE)
taxon_summaries <- vector("list", nrow(taxa))
taxon_cells <- vector("list", nrow(taxa))

for (index in seq_len(nrow(taxa))) {
  scientific_name <- taxa$scientific_name[[index]]
  file_stem <- gsub("[^a-z0-9]+", "_", tolower(scientific_name))
  record_path <- file.path(raw_directory, paste0(file_stem, ".csv"))
  if (!file.exists(record_path)) {
    stop(sprintf("Missing downloaded ALA records: %s", record_path), call. = FALSE)
  }

  records <- read.csv(record_path, stringsAsFactors = FALSE)
  required_record_columns <- c("decimalLatitude", "decimalLongitude")
  missing_record_columns <- setdiff(required_record_columns, names(records))
  if (length(missing_record_columns) > 0) {
    stop(
      sprintf(
        "%s is missing required coordinates: %s",
        record_path,
        paste(missing_record_columns, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  coordinates <- records[
    is.finite(records$decimalLatitude) & is.finite(records$decimalLongitude),
    c("decimalLongitude", "decimalLatitude")
  ]
  points <- terra::vect(coordinates, geom = c("decimalLongitude", "decimalLatitude"), crs = "EPSG:4326")
  projected_points <- terra::project(points, "EPSG:3577")
  is_rabbit <- scientific_name == "Oryctolagus cuniculus"
  is_cat <- scientific_name == "Felis catus"
  ala_cells <- unique(terra::cellFromXY(grid, terra::crds(projected_points)))
  ala_cells <- ala_cells[
    !is.na(ala_cells) &
      !is.na(terra::values(land_presence)[ala_cells])
  ]
  ala_presence <- grid
  terra::values(ala_presence) <- NA
  ala_presence[ala_cells] <- 1
  occupied_cells <- if (is_rabbit) {
    combined_presence <- terra::mask(
      terra::cover(rabbit_presence, ala_presence),
      land_presence
    )
    which(!is.na(terra::values(combined_presence)))
  } else if (is_cat) {
    which(!is.na(terra::values(land_presence)))
  } else {
    sort(ala_cells)
  }
  occupied_cells <- occupied_cells[!is.na(occupied_cells)]
  eligible <- length(occupied_cells) >= minimum_cells

  taxon_summaries[[index]] <- data.frame(
    analysis_unit = taxa$analysis_unit[[index]],
    scientific_name = scientific_name,
    ala_records = nrow(coordinates),
    occupied_cells = length(occupied_cells),
    occupied_area_km2 = if (is_rabbit) {
      length(occupied_cells) * cell_area_km2
    } else {
      length(occupied_cells) * cell_area_km2
    },
    eligible_for_area_scenario = eligible,
    distribution_method = if (is_rabbit) {
      "DCCEEW 2026 probable extent plus land-clipped ALA occupied cells"
    } else if (is_cat) {
      "Australia landmass proxy supported by land-clipped ALA occupied cells"
    } else {
      "ALA occupied 20 km cells"
    },
    stringsAsFactors = FALSE
  )
  taxon_cells[[index]] <- data.frame(
    analysis_unit = taxa$analysis_unit[[index]],
    scientific_name = scientific_name,
    cell = occupied_cells,
    stringsAsFactors = FALSE
  )
}

taxon_summary <- do.call(rbind, taxon_summaries)
occupied_cells <- do.call(rbind, taxon_cells)
unit_cells <- unique(occupied_cells[c("analysis_unit", "cell")])
unit_summary <- do.call(
  rbind,
  lapply(split(taxon_summary, taxon_summary$analysis_unit), function(unit_taxa) {
    unit_name <- unit_taxa$analysis_unit[[1]]
    cells <- sum(unit_cells$analysis_unit == unit_name)
    data.frame(
      analysis_unit = unit_name,
      taxa_configured = nrow(unit_taxa),
      taxa_eligible = sum(unit_taxa$eligible_for_area_scenario),
      ala_records = sum(unit_taxa$ala_records),
      occupied_cells = cells,
      occupied_area_km2 = if (unit_name == "rabbits") {
        sum(unit_taxa$occupied_area_km2)
      } else {
        cells * cell_area_km2
      },
      complete_taxon_coverage = all(unit_taxa$eligible_for_area_scenario),
      stringsAsFactors = FALSE
    )
  })
)

density_summary <- merge(
  taxon_summary,
  density_parameters,
  by = "scientific_name",
  all.x = TRUE,
  sort = FALSE
)
density_summary$allometry_eligible <- FALSE
density_summary$direct_density_eligible <-
  density_summary$eligible_for_area_scenario &
  is.finite(density_summary$direct_density_low_per_km2) &
  is.finite(density_summary$direct_density_mode_per_km2) &
  is.finite(density_summary$direct_density_high_per_km2) &
  density_summary$direct_density_low_per_km2 > 0 &
  density_summary$direct_density_low_per_km2 <= density_summary$direct_density_mode_per_km2 &
  density_summary$direct_density_mode_per_km2 <= density_summary$direct_density_high_per_km2
density_summary$density_eligible <-
  density_summary$allometry_eligible | density_summary$direct_density_eligible
density_summary$allometric_density_per_km2 <- NA_real_
density_summary$density_low_per_km2 <- NA_real_
density_summary$density_mode_per_km2 <- NA_real_
density_summary$density_high_per_km2 <- NA_real_
density_summary$population_low <- NA_real_
density_summary$population_mode <- NA_real_
density_summary$population_high <- NA_real_

direct_rows <- which(density_summary$direct_density_eligible)
if (length(direct_rows) > 0) {
  density_summary$density_low_per_km2[direct_rows] <-
    density_summary$direct_density_low_per_km2[direct_rows]
  density_summary$density_mode_per_km2[direct_rows] <-
    density_summary$direct_density_mode_per_km2[direct_rows]
  density_summary$density_high_per_km2[direct_rows] <-
    density_summary$direct_density_high_per_km2[direct_rows]
}

population_rows <- which(density_summary$density_eligible)
if (length(population_rows) > 0) {
  density_summary$population_low[population_rows] <-
    density_summary$occupied_area_km2[population_rows] *
    density_summary$density_low_per_km2[population_rows]
  density_summary$population_mode[population_rows] <-
    density_summary$occupied_area_km2[population_rows] *
    density_summary$density_mode_per_km2[population_rows]
  density_summary$population_high[population_rows] <-
    density_summary$occupied_area_km2[population_rows] *
    density_summary$density_high_per_km2[population_rows]
}

unit_density_summary <- do.call(
  rbind,
  lapply(split(density_summary, density_summary$analysis_unit), function(unit_taxa) {
    density_complete <- all(unit_taxa$density_eligible)
    data.frame(
      analysis_unit = unit_taxa$analysis_unit[[1]],
      taxa_configured = nrow(unit_taxa),
      taxa_density_eligible = sum(unit_taxa$density_eligible),
      density_complete = density_complete,
      population_low = if (density_complete) sum(unit_taxa$population_low) else NA_real_,
      population_mode = if (density_complete) sum(unit_taxa$population_mode) else NA_real_,
      population_high = if (density_complete) sum(unit_taxa$population_high) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
)

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
write.csv(
  taxon_summary,
  file.path(output_directory, "taxon_distribution_summary.csv"),
  row.names = FALSE
)
write.csv(
  unit_summary,
  file.path(output_directory, "analysis_unit_distribution_summary.csv"),
  row.names = FALSE
)
write.csv(
  density_summary,
  file.path(output_directory, "taxon_density_population_scenarios.csv"),
  row.names = FALSE
)
write.csv(
  unit_density_summary,
  file.path(output_directory, "analysis_unit_density_population_scenarios.csv"),
  row.names = FALSE
)
write.csv(
  occupied_cells,
  file.path(output_directory, "taxon_occupied_cells.csv"),
  row.names = FALSE
)
write.csv(
  source_registry[source_registry$analysis_unit %in% unique(taxon_summary$analysis_unit), ],
  file.path(output_directory, "source_register_used.csv"),
  row.names = FALSE
)
write.csv(
  reference_benchmarks[
    reference_benchmarks$analysis_unit %in% unique(taxon_summary$analysis_unit),
  ],
  file.path(output_directory, "reference_benchmarks_used.csv"),
  row.names = FALSE
)

message(
  sprintf(
    "calculated occupied-cell distributions for %d taxa; %d meet occupied-cell threshold",
    nrow(taxon_summary),
    sum(taxon_summary$eligible_for_area_scenario)
  )
)
message(
  sprintf(
    "wrote distribution & allometric-density outputs to %s",
    normalizePath(output_directory)
  )
)

