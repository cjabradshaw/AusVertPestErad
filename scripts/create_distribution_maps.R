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

for (package in c("jpeg", "png", "terra", "rnaturalearth")) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(sprintf("Install the %s package before creating distribution maps.", package), call. = FALSE)
  }
}

taxa_path <- get_option("--taxa", "data/input/ala_taxa.csv")
raw_directory <- get_option("--raw", "data/raw/ala")
output_directory <- get_option("--output", "data/output/distribution_maps")
pig_reference_path <- get_option(
  "--pig-reference",
  "data/raw/national_distribution/abares_2024_feral_pig_distribution.png"
)
deer_layer_path <- get_option(
  "--deer-layer",
  "data/raw/national_distribution/abares_2026_all_deer_occurrence.tif"
)
cat_reference_path <- get_option(
  "--cat-reference",
  "data/raw/national_distribution/pestsmart_2023_feral_cat_national_maps.jpg"
)
rabbit_extent_path <- get_option(
  "--rabbit-probable-extent",
  "data/raw/national_distribution/rabbit_2026_probable_extent.geojson"
)
camel_density_path <- get_option(
  "--camel-density",
  paste0(
    "data/raw/national_distribution/soe_2016_camel_density/",
    "soe2016_lan4_0_1_LAN32/Camden2008.tif"
  )
)
resolution_metres <- as.integer(get_option("--resolution-metres", "20000"))
show_points <- tolower(get_option("--show-points", "true")) == "true"
display_maps <- tolower(get_option(
  "--display",
  if (interactive() && Sys.getenv("RSTUDIO") == "1") "true" else "false"
)) == "true"

if (is.na(resolution_metres) || resolution_metres <= 0) {
  stop("--resolution-metres must be a positive integer.", call. = FALSE)
}
if (!file.exists(pig_reference_path)) {
  stop(sprintf("Missing ABARES pig reference map: %s", pig_reference_path), call. = FALSE)
}
if (!file.exists(deer_layer_path)) {
  stop(sprintf("Missing ABARES combined deer layer: %s", deer_layer_path), call. = FALSE)
}
if (!file.exists(cat_reference_path)) {
  stop(sprintf("Missing PestSmart cat reference map: %s", cat_reference_path), call. = FALSE)
}
if (!file.exists(rabbit_extent_path)) {
  stop(sprintf("Missing 2026 rabbit probable-extent layer: %s", rabbit_extent_path), call. = FALSE)
}
if (!file.exists(camel_density_path)) {
  stop(sprintf("Missing 2008 camel-density layer: %s", camel_density_path), call. = FALSE)
}

taxa <- read.csv(taxa_path, stringsAsFactors = FALSE)
required_taxa_columns <- c("analysis_unit", "scientific_name")
missing_taxa_columns <- setdiff(required_taxa_columns, names(taxa))
if (length(missing_taxa_columns) > 0) {
  stop(
    sprintf(
      "The taxa file is missing required columns: %s",
      paste(missing_taxa_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}
grid <- terra::rast(
  xmin = -2500000,
  xmax = 2500000,
  ymin = -5000000,
  ymax = -500000,
  resolution = resolution_metres,
  crs = "EPSG:3577"
)
australia <- terra::project(
  terra::vect(rnaturalearth::ne_countries(
    country = "Australia",
    returnclass = "sf"
  )),
  terra::crs(grid)
)
cat_landmass <- terra::rasterize(australia, grid, field = 1, touches = TRUE)
pig_reference <- png::readPNG(pig_reference_path)
combined_deer_layer <- terra::rast(deer_layer_path)
cat_reference <- jpeg::readJPEG(cat_reference_path)
rabbit_probable_extent <- terra::vect(rabbit_extent_path)
camel_density <- terra::rast(camel_density_path)
if (!terra::same.crs(combined_deer_layer, grid)) {
  combined_deer_layer <- terra::project(combined_deer_layer, terra::crs(grid))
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
if (!terra::same.crs(camel_density, grid)) {
  camel_density <- terra::project(camel_density, terra::crs(grid))
}
deer_taxa <- taxa$scientific_name[taxa$analysis_unit == "deer"]

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
map_index <- vector("list", nrow(taxa))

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
  if (nrow(coordinates) == 0) {
    stop(sprintf("No finite coordinates found in %s", record_path), call. = FALSE)
  }

  points <- terra::vect(
    coordinates,
    geom = c("decimalLongitude", "decimalLatitude"),
    crs = "EPSG:4326"
  )
  projected_points <- terra::project(points, terra::crs(grid))
  point_cells <- terra::cellFromXY(grid, terra::crds(projected_points))
  point_cells <- point_cells[
    !is.na(point_cells) &
      !is.na(terra::values(cat_landmass)[point_cells])
  ]
  ala_presence <- grid
  terra::values(ala_presence) <- NA
  ala_presence[sort(unique(point_cells))] <- 1
  occupied_cells <- sort(unique(
    point_cells
  ))
  occupied_cells <- occupied_cells[!is.na(occupied_cells)]
  presence <- grid
  terra::values(presence) <- NA
  presence[occupied_cells] <- 1
  has_cat_layer <- scientific_name == "Felis catus"
  has_rabbit_layer <- scientific_name == "Oryctolagus cuniculus"
  if (has_cat_layer) {
    presence <- cat_landmass
  } else if (has_rabbit_layer) {
    presence <- terra::mask(
      terra::cover(rabbit_presence, presence),
      cat_landmass
    )
  }

  map_path <- file.path(output_directory, paste0(file_stem, "_distribution.png"))
  draw_map <- function() {
    has_pig_reference <- scientific_name == "Sus scrofa"
    has_cat_reference <- scientific_name == "Felis catus"
    has_deer_layer <- scientific_name %in% deer_taxa
    has_rabbit_extent <- scientific_name == "Oryctolagus cuniculus"
    has_camel_density <- scientific_name == "Camelus dromedarius"
    has_reference_panel <- has_pig_reference || has_cat_reference
    map_title <- if (has_rabbit_extent) {
      sprintf("%s: DCCEEW extent plus ALA occurrence", scientific_name)
    } else if (has_cat_layer) {
      sprintf("%s: national landmass proxy and ALA occurrence", scientific_name)
    } else if (has_reference_panel) {
      sprintf("%s\nALA occurrence and occupied 20 km cells", scientific_name)
    } else {
      sprintf("%s: ALA occurrence and occupied 20 km cells", scientific_name)
    }
    if (has_reference_panel) {
      graphics::layout(matrix(c(1, 2), nrow = 1))
    }
    graphics::par(mar = c(2.5, 2.5, 3.5, 1))
    terra::plot(
      australia,
      col = "#F5F5F0",
      border = "#595959",
      lwd = 0.8,
      axes = FALSE,
      asp = 1,
      main = map_title
    )
    if (has_deer_layer) {
      terra::plot(
        combined_deer_layer,
        add = TRUE,
        col = c("#2E7D32", "#A5D6A7"),
        legend = FALSE
      )
    }
    if (has_rabbit_extent) {
      terra::plot(
        rabbit_probable_extent,
        add = TRUE,
        col = grDevices::adjustcolor("#43A047", alpha.f = 0.25),
        border = NA
      )
    }
    if (has_camel_density) {
      terra::plot(
        camel_density,
        add = TRUE,
        col = hcl.colors(8, "YlOrRd", rev = TRUE),
        alpha = 0.35,
        legend = FALSE
      )
    }
    if (show_points) {
      terra::points(
        projected_points,
        pch = 16,
        cex = 0.08,
        col = grDevices::adjustcolor("#2A6FBB", alpha.f = 0.2)
      )
    }
    terra::plot(
      presence,
      add = TRUE,
      col = grDevices::adjustcolor("#F4A261", alpha.f = 0.55),
      legend = FALSE
    )
    if (has_cat_layer || has_rabbit_layer) {
      terra::plot(
        ala_presence,
        add = TRUE,
        col = grDevices::adjustcolor("#6A1B9A", alpha.f = 0.85),
        legend = FALSE
      )
    }
    terra::plot(australia, add = TRUE, border = "#3D3D3D", lwd = 0.8)
    legend_labels <- c(
      if (has_deer_layer) {
        c("ABARES verified deer occurrence", "ABARES modelled deer occurrence")
      },
      if (has_rabbit_extent) "DCCEEW 2026 probable rabbit extent",
      if (has_camel_density) "2008 SoE camel density (animals/km2)",
      if (has_cat_layer) "National landmass distribution proxy",
      if (has_cat_layer || has_rabbit_layer) "Land-clipped ALA occupied 20 km cell",
      if (show_points) "ALA occurrence record",
      if (!has_cat_layer) "Occupied 20 km cell"
    )
    legend_symbols <- c(
      if (has_deer_layer) c(15, 15),
      if (has_rabbit_extent) 15,
      if (has_camel_density) 15,
      if (has_cat_layer) 15,
      if (has_cat_layer || has_rabbit_layer) 15,
      if (show_points) 16,
      if (!has_cat_layer) 15
    )
    legend_colours <- c(
      if (has_deer_layer) c("#2E7D32", "#A5D6A7"),
      if (has_rabbit_extent) "#43A047",
      if (has_camel_density) "#D95F02",
      if (has_cat_layer) "#F4A261",
      if (has_cat_layer || has_rabbit_layer) "#6A1B9A",
      if (show_points) "#2A6FBB",
      if (!has_cat_layer) "#F4A261"
    )
    graphics::legend(
      "bottomleft",
      legend = legend_labels,
      pch = legend_symbols,
      col = legend_colours,
      pt.cex = 1.2,
      bty = "n",
      bg = grDevices::adjustcolor("white", alpha.f = 0.85)
    )
    graphics::mtext(
      if (has_rabbit_extent) {
        sprintf(
          "%d ALA records; %d modelled 20 km cells",
          nrow(coordinates),
          length(occupied_cells)
        )
      } else if (has_cat_layer) {
        sprintf(
          "%d ALA records; national landmass proxy shown",
          nrow(coordinates)
        )
      } else {
        sprintf("%d records; %d occupied cells", nrow(coordinates), length(occupied_cells))
      },
      side = 3,
      line = 0.4,
      cex = 0.8
    )
    if (has_reference_panel) {
      reference_image <- if (has_pig_reference) pig_reference else cat_reference
      reference_title <- if (has_pig_reference) {
        "ABARES 2024 national feral pig distribution"
      } else {
        "PestSmart national feral cat density model"
      }
      reference_subtitle <- if (has_pig_reference) {
        "Official relative-abundance reference map"
      } else {
        "Average-dry and wet conditions; Legge et al. (2017)"
      }
      reference_height <- dim(reference_image)[1]
      reference_width <- dim(reference_image)[2]
      graphics::par(mar = c(2.5, 0.5, 3.5, 0.5))
      graphics::plot.new()
      graphics::plot.window(
        xlim = c(0, reference_width),
        ylim = c(0, reference_height),
        asp = 1
      )
      graphics::rasterImage(
        reference_image,
        0,
        0,
        reference_width,
        reference_height
      )
      graphics::box()
      graphics::title(reference_title)
      graphics::mtext(
        reference_subtitle,
        side = 3,
        line = 0.4,
        cex = 0.8
      )
      graphics::layout(1)
    }
  }

  grDevices::png(map_path, width = 2000, height = 1800, res = 200)
  draw_map()
  grDevices::dev.off()
  if (display_maps) {
    draw_map()
  }

  map_index[[index]] <- data.frame(
    analysis_unit = taxa$analysis_unit[[index]],
    scientific_name = scientific_name,
    ala_records = nrow(coordinates),
    occupied_cells = length(occupied_cells),
    map_path = map_path,
    official_reference = if (scientific_name == "Sus scrofa") {
      "ABARES 2024 national feral pig distribution"
    } else if (scientific_name %in% deer_taxa) {
      "ABARES 2026 combined deer occurrence"
    } else if (scientific_name == "Camelus dromedarius") {
      "2016 SoE 2008 camel-density distribution"
    } else if (scientific_name == "Felis catus") {
      "National landmass proxy; PestSmart model retained as reference panel"
    } else if (scientific_name == "Oryctolagus cuniculus") {
      "DCCEEW 2026 MaxEnt-threshold probable rabbit extent"
    } else {
      ""
    },
    stringsAsFactors = FALSE
  )
  message(sprintf("Wrote %s", map_path))
}

write.csv(
  do.call(rbind, map_index),
  file.path(output_directory, "map_index.csv"),
  row.names = FALSE
)
