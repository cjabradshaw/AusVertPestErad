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

if (!requireNamespace("galah", quietly = TRUE)) {
  stop("Install the galah package before downloading ALA records.", call. = FALSE)
}

ala_email <- "cjabradshaw@gmail.com"
#ala_email <- trimws(Sys.getenv("ALA_EMAIL", unset = ""))
if (!nzchar(ala_email)) {
  stop("Set ALA_EMAIL to an email address registered with the Atlas of Living Australia.", call. = FALSE)
}

taxa_path <- get_option("--taxa", "data/input/ala_taxa.csv")
output_directory <- get_option("--output", "data/raw/ala")
minimum_year <- as.integer(get_option("--minimum-year", "2000"))
taxa <- read.csv(taxa_path, stringsAsFactors = FALSE)

required_columns <- c("analysis_unit", "scientific_name")
missing <- setdiff(required_columns, names(taxa))
if (length(missing) > 0 || any(!nzchar(taxa$scientific_name))) {
  stop("The taxa file must contain non-empty analysis_unit and scientific_name columns.", call. = FALSE)
}

galah::galah_config(email = ala_email, send_email = FALSE, verbose = FALSE)
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
download_status <- vector("list", nrow(taxa))

for (index in seq_len(nrow(taxa))) {
  scientific_name <- taxa$scientific_name[[index]]
  file_stem <- gsub("[^a-z0-9]+", "_", tolower(scientific_name))
  output_path <- file.path(output_directory, paste0(file_stem, ".csv"))

  if (file.exists(output_path)) {
    records <- read.csv(output_path, stringsAsFactors = FALSE)
    download_status[[index]] <- data.frame(
      analysis_unit = taxa$analysis_unit[[index]],
      scientific_name = scientific_name,
      records = nrow(records),
      status = "existing",
      detail = "",
      stringsAsFactors = FALSE
    )
    message(sprintf("Using %d existing records for %s", nrow(records), scientific_name))
    next
  }

  download_status[[index]] <- tryCatch(
    {
      records <- galah::galah_call() |>
        galah::galah_identify(scientific_name) |>
        galah::galah_filter(
          year >= minimum_year,
          basis_of_record %in% c(
            "HUMAN_OBSERVATION", "MACHINE_OBSERVATION", "PRESERVED_SPECIMEN"
          )
        ) |>
        galah::galah_select(decimalLatitude, decimalLongitude, year, species) |>
        galah::atlas_occurrences()

      records <- records[
        is.finite(records$decimalLatitude) & is.finite(records$decimalLongitude),
      ]
      write.csv(records, output_path, row.names = FALSE)
      message(sprintf("Downloaded %d records for %s", nrow(records), scientific_name))
      data.frame(
        analysis_unit = taxa$analysis_unit[[index]],
        scientific_name = scientific_name,
        records = nrow(records),
        status = "downloaded",
        detail = "",
        stringsAsFactors = FALSE
      )
    },
    error = function(error) {
      detail <- conditionMessage(error)
      message(sprintf("Failed to download %s: %s", scientific_name, detail))
      data.frame(
        analysis_unit = taxa$analysis_unit[[index]],
        scientific_name = scientific_name,
        records = NA_integer_,
        status = "failed",
        detail = detail,
        stringsAsFactors = FALSE
      )
    }
  )
}

write.csv(
  do.call(rbind, download_status),
  file.path(output_directory, "download_status.csv"),
  row.names = FALSE
)
