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

script_argument <- commandArgs()[startsWith(commandArgs(), "--file=")]
if (length(script_argument) != 1) {
  stop("run this script with Rscript", call. = FALSE)
}
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument)))
source(file.path(script_directory, "R", "pipeline_functions.R"))
fixed_cost_prior_module <- file.path(
  dirname(script_directory),
  "data/input/mobilisation_monitoring_priors.R"
)
if (!file.exists(fixed_cost_prior_module)) {
  stop(
    sprintf("Missing fixed-cost prior module: %s", fixed_cost_prior_module),
    call. = FALSE
  )
}
source(fixed_cost_prior_module)

input_path <- get_option("--input", "data/input/scenarios.csv")

taxa_path <- get_option("--taxa", "data/input/ala_taxa.csv")
density_parameters_path <- get_option(
  "--density-parameters",
  "data/input/density_parameters.csv"
)
functional_response_priors_path <- get_option(
  "--functional-response-priors",
  "data/input/functional_response_priors.csv"
)
helicopter_configurations_path <- get_option(
  "--helicopter-configurations",
  "data/input/helicopter_configurations.csv"
)
helicopter_taxa_path <- get_option(
  "--helicopter-taxa",
  "data/input/helicopter_taxon_configurations.csv"
)
helicopter_effort_priors_path <- get_option(
  "--helicopter-effort-priors",
  "data/input/helicopter_effort_priors.csv"
)
operational_cost_priors_path <- get_option(
  "--operational-cost-priors",
  "data/input/operational_cost_priors.csv"
)
operational_rate_priors_path <- get_option(
  "--operational-rate-priors",
  "data/input/operational_rate_priors.csv"
)
constraints_path <- get_option(
  "--control-method-constraints",
  "data/input/control_method_constraints.csv"
)
distribution_path <- get_option(
  "--authoritative-distributions",
  "data/input/authoritative_distribution_scenarios.csv"
)
cost_benchmarks_path <- get_option(
  "--cost-benchmarks",
  "data/input/cost_validation_benchmarks.csv"
)
output_directory <- get_option("--output", "data/output")
draws <- as.integer(get_option("--draws", "10000"))
stages <- as.integer(get_option("--stages", "20"))
seed <- as.integer(get_option("--seed", "20261115"))
target_residual_fraction_option <- get_option(
  "--target-residual-fraction",
  get_option("--target-fraction", NULL)
)

if (is.na(draws) || draws < 1 || is.na(stages) || stages < 1 || is.na(seed)) {
  stop("--draws, --stages, and --seed must be positive integers.", call. = FALSE)
}

set.seed(seed)
scenarios <- read_scenarios(input_path)
if (!is.null(target_residual_fraction_option)) {
  target_residual_fraction <- suppressWarnings(
    as.numeric(target_residual_fraction_option)
  )
  if (
    length(target_residual_fraction) != 1L ||
      !is.finite(target_residual_fraction) ||
      target_residual_fraction < 0 ||
      target_residual_fraction >= 1
  ) {
    stop(
      "--target-residual-fraction must be a finite number >= 0 and < 1.",
      call. = FALSE
    )
  }
  scenarios$target_residual_fraction <- target_residual_fraction
}
taxa <- read.csv(taxa_path, stringsAsFactors = FALSE)
density_parameters <- read.csv(
  density_parameters_path,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
required_taxa_columns <- c("analysis_unit", "scientific_name")
required_density_columns <- c(
  "scientific_name", "density_method",
  "adult_mass_kg", "adult_mass_se_kg",
  "direct_density_low_per_km2", "direct_density_mode_per_km2",
  "direct_density_high_per_km2"
)
required_columns <- function(data, columns, path) {
  missing <- setdiff(columns, names(data))
  if (length(missing) > 0) {
    stop(
      sprintf("%s is missing required columns: %s", path, paste(missing, collapse = ", ")),
      call. = FALSE
    )
  }
}
required_columns(taxa, required_taxa_columns, taxa_path)
required_columns(density_parameters, required_density_columns, density_parameters_path)
if (any(!is.finite(density_parameters$adult_mass_kg)) ||
    any(!is.finite(density_parameters$adult_mass_se_kg)) ||
    any(density_parameters$adult_mass_kg <= 0) ||
    any(density_parameters$adult_mass_se_kg < 0)) {
  stop("Adult masses must be finite and positive, with non-negative standard errors.", call. = FALSE)
}
if (anyDuplicated(density_parameters$scientific_name)) {
  stop("Density parameters must contain one row per scientific_name.", call. = FALSE)
}

density_parameters <- merge(
  taxa,
  density_parameters,
  by = "scientific_name",
  all.x = TRUE,
  sort = FALSE
)
if (anyNA(density_parameters$density_method)) {
  stop("Every configured taxon must have density parameters.", call. = FALSE)
}
adult_mass_priors <- unique(
  density_parameters[
    c("analysis_unit", "adult_mass_kg", "adult_mass_se_kg")
  ]
)
if (anyDuplicated(adult_mass_priors$analysis_unit)) {
  stop(
    "Adult mass priors must be consistent within each analysis unit.",
    call. = FALSE
  )
}
adult_mass_priors$log_sd <- sqrt(
  log(
    1 + (adult_mass_priors$adult_mass_se_kg /
      adult_mass_priors$adult_mass_kg)^2
  )
)
adult_mass_priors$log_mean <- log(adult_mass_priors$adult_mass_kg) -
  0.5 * adult_mass_priors$log_sd^2
adult_mass_prior_rows <- match(
  scenarios$analysis_unit,
  adult_mass_priors$analysis_unit
)
if (anyNA(adult_mass_prior_rows)) {
  stop("Every scenario analysis unit must have adult mass priors.", call. = FALSE)
}
density_parameters$density_low_per_km2 <-
  density_parameters$direct_density_low_per_km2
density_parameters$density_mode_per_km2 <-
  density_parameters$direct_density_mode_per_km2
density_parameters$density_high_per_km2 <-
  density_parameters$direct_density_high_per_km2
validate_triangular_parameters(
  density_parameters,
  c("density_low_per_km2", "density_mode_per_km2", "density_high_per_km2")
)
unit_density <- aggregate(
  density_parameters[
    c("density_low_per_km2", "density_mode_per_km2", "density_high_per_km2")
  ],
  by = list(analysis_unit = density_parameters$analysis_unit),
  FUN = sum
)
scenario_density_rows <- match(scenarios$analysis_unit, unit_density$analysis_unit)
if (anyNA(scenario_density_rows)) {
  stop("Every scenario analysis unit must have density parameters.", call. = FALSE)
}
scenarios[
  c("density_low_per_km2", "density_mode_per_km2", "density_high_per_km2")
] <- unit_density[
  scenario_density_rows,
  c("density_low_per_km2", "density_mode_per_km2", "density_high_per_km2")
]
functional_response_priors <- read.csv(
  functional_response_priors_path,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
required_prior_columns <- c(
  "analysis_unit", "scale_low", "scale_mode", "scale_high",
  "shape_low", "shape_mode", "shape_high"
)
required_columns(
  functional_response_priors,
  required_prior_columns,
  functional_response_priors_path
)
if (anyDuplicated(functional_response_priors$analysis_unit)) {
  stop(
    "Functional-response priors must contain one row per analysis unit.",
    call. = FALSE
  )
}
prior_rows <- match(
  functional_response_priors$analysis_unit,
  scenarios$analysis_unit
)
if (anyNA(prior_rows)) {
  stop(
    "Functional-response priors contain an unknown analysis unit.",
    call. = FALSE
  )
}
validate_triangular_parameters(
  functional_response_priors,
  c("scale_low", "scale_mode", "scale_high")
)
validate_triangular_parameters(
  functional_response_priors,
  c("shape_low", "shape_mode", "shape_high")
)
authoritative_distributions <- read.csv(
  distribution_path,
  stringsAsFactors = FALSE
)
required_distribution_columns <- c(
  "analysis_unit", "area_low_km2", "area_mode_km2", "area_high_km2"
)
missing_distribution_columns <- setdiff(
  required_distribution_columns,
  names(authoritative_distributions)
)
if (length(missing_distribution_columns) > 0) {
  stop(
    sprintf(
      "The authoritative distribution file is missing required columns: %s",
      paste(missing_distribution_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}
if (anyDuplicated(authoritative_distributions$analysis_unit)) {
  stop(
    "The authoritative distribution file must contain one row per analysis unit.",
    call. = FALSE
  )
}
scenario_rows <- match(authoritative_distributions$analysis_unit, scenarios$analysis_unit)
if (anyNA(scenario_rows)) {
  stop(
    "The authoritative distribution file contains analysis units absent from the scenario file.",
    call. = FALSE
  )
}
authoritative_areas <- as.matrix(
  authoritative_distributions[
    c("area_low_km2", "area_mode_km2", "area_high_km2")
  ]
)
if (
  any(!is.finite(authoritative_areas)) ||
  any(authoritative_areas <= 0) ||
  any(authoritative_areas[, 1] > authoritative_areas[, 2]) ||
  any(authoritative_areas[, 2] > authoritative_areas[, 3])
) {
  stop(
    "Authoritative distribution areas must be positive and ordered low, mode, high.",
    call. = FALSE
  )
}
scenarios[scenario_rows, c("area_low_km2", "area_mode_km2", "area_high_km2")] <-
  authoritative_areas
helicopter_configurations <- read.csv(
  helicopter_configurations_path,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
helicopter_taxa <- read.csv(
  helicopter_taxa_path,
  stringsAsFactors = FALSE
)
required_helicopter_configuration_columns <- c(
  "helicopter_configuration",
  "helicopter_hourly_low_2026_aud",
  "helicopter_hourly_mode_2026_aud",
  "helicopter_hourly_high_2026_aud"
)
required_columns(
  helicopter_configurations,
  required_helicopter_configuration_columns,
  helicopter_configurations_path
)
required_columns(
  helicopter_taxa,
  c("analysis_unit", "helicopter_configuration"),
  helicopter_taxa_path
)
if (anyDuplicated(helicopter_configurations$helicopter_configuration) ||
    anyDuplicated(helicopter_taxa$analysis_unit)) {
  stop("Helicopter configurations and taxon mappings must be unique.", call. = FALSE)
}
helicopter_taxa_rows <- match(
  scenarios$analysis_unit,
  helicopter_taxa$analysis_unit
)
if (anyNA(helicopter_taxa_rows)) {
  stop("Every scenario analysis unit must have a helicopter configuration.", call. = FALSE)
}
scenarios$helicopter_configuration <- helicopter_taxa$helicopter_configuration[
  helicopter_taxa_rows
]
helicopter_config_rows <- match(
  scenarios$helicopter_configuration,
  helicopter_configurations$helicopter_configuration
)
if (anyNA(helicopter_config_rows)) {
  stop("Every mapped helicopter configuration must have a configuration row.", call. = FALSE)
}
helicopter_rates <- as.matrix(
  helicopter_configurations[
    c(
      "helicopter_hourly_low_2026_aud",
      "helicopter_hourly_mode_2026_aud",
      "helicopter_hourly_high_2026_aud"
    )
  ]
)
if (
  any(!is.finite(helicopter_rates)) ||
  any(helicopter_rates < 0) ||
  any(helicopter_rates[, 1] > helicopter_rates[, 2]) ||
  any(helicopter_rates[, 2] > helicopter_rates[, 3])
) {
  stop(
    "Helicopter hourly configuration rates must be finite, non-negative, and ordered.",
    call. = FALSE
  )
}
scenarios$helicopter_hourly_aud <- helicopter_configurations[
  helicopter_config_rows,
  "helicopter_hourly_mode_2026_aud"
]
helicopter_effort_priors <- read.csv(
  helicopter_effort_priors_path,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
required_columns(
  helicopter_effort_priors,
  c("analysis_unit", "hours_low", "hours_mode", "hours_high"),
  helicopter_effort_priors_path
)
if (anyDuplicated(helicopter_effort_priors$analysis_unit)) {
  stop("Helicopter effort priors must contain one row per analysis unit.", call. = FALSE)
}
effort_prior_rows <- match(
  scenarios$analysis_unit,
  helicopter_effort_priors$analysis_unit
)
if (anyNA(effort_prior_rows)) {
  stop("Every scenario analysis unit must have helicopter effort priors.", call. = FALSE)
}
effort_rates <- as.matrix(
  helicopter_effort_priors[c("hours_low", "hours_mode", "hours_high")]
)
if (
  any(!is.finite(effort_rates)) ||
  any(effort_rates < 0) ||
  any(effort_rates[, 1] > effort_rates[, 2]) ||
  any(effort_rates[, 2] > effort_rates[, 3])
) {
  stop(
    "Helicopter effort priors must be finite, non-negative, and ordered.",
    call. = FALSE
  )
}
scenarios$helicopter_hours_per_animal <- helicopter_effort_priors[
  effort_prior_rows,
  "hours_mode"
]
operational_cost_priors <- read.csv(
  operational_cost_priors_path,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
required_columns(
  operational_cost_priors,
  c(
    "analysis_unit",
    "vehicle_hours_low", "vehicle_hours_mode", "vehicle_hours_high",
    "labour_hours_low", "labour_hours_mode", "labour_hours_high",
    "consumables_low", "consumables_mode", "consumables_high",
    "processing_low", "processing_mode", "processing_high"
  ),
  operational_cost_priors_path
)
if (anyDuplicated(operational_cost_priors$analysis_unit)) {
  stop("Operational cost priors must contain one row per analysis unit.", call. = FALSE)
}
operational_prior_rows <- match(
  scenarios$analysis_unit,
  operational_cost_priors$analysis_unit
)
if (anyNA(operational_prior_rows)) {
  stop("Every scenario analysis unit must have operational cost priors.", call. = FALSE)
}
validate_triangular_parameters(
  operational_cost_priors,
  c("vehicle_hours_low", "vehicle_hours_mode", "vehicle_hours_high")
)
validate_triangular_parameters(
  operational_cost_priors,
  c("labour_hours_low", "labour_hours_mode", "labour_hours_high")
)
validate_triangular_parameters(
  operational_cost_priors,
  c("consumables_low", "consumables_mode", "consumables_high")
)
validate_triangular_parameters(
  operational_cost_priors,
  c("processing_low", "processing_mode", "processing_high"),
  strictly_positive = FALSE
)
operational_rate_priors <- read.csv(
  operational_rate_priors_path,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)
required_columns(
  operational_rate_priors,
  c("resource", "low", "mode", "high"),
  operational_rate_priors_path
)
if (anyDuplicated(operational_rate_priors$resource)) {
  stop("Operational rate priors must contain one row per resource.", call. = FALSE)
}
if (!all(c("vehicle", "labour") %in% operational_rate_priors$resource)) {
  stop("Operational rate priors must include vehicle and labour rows.", call. = FALSE)
}
validate_triangular_parameters(
  operational_rate_priors,
  c("low", "mode", "high")
)
vehicle_rate_prior <- operational_rate_priors[
  operational_rate_priors$resource == "vehicle",
  ,
  drop = FALSE
]
labour_rate_prior <- operational_rate_priors[
  operational_rate_priors$resource == "labour",
  ,
  drop = FALSE
]
fixed_cost_mobilisation <- draw_mobilisation(
  n = draws,
  seed = seed + 1L
)
fixed_cost_monitoring <- draw_monitoring(
  n = draws,
  seed = seed + 2L
)
control_method_constraints <- read_control_method_constraints(constraints_path)
validate_control_method_constraints(scenarios, control_method_constraints)
simulation_draws <- do.call(
  rbind,
  lapply(seq_len(nrow(scenarios)), function(index) {
    prior_index <- match(
      scenarios$analysis_unit[[index]],
      functional_response_priors$analysis_unit
    )
    simulate_scenario(
      scenarios[index, ],
      draws = draws,
      stages = stages,
      adult_mass_prior = adult_mass_priors[adult_mass_prior_rows[[index]], ],
      functional_response_prior = if (is.na(prior_index)) {
        NULL
      } else {
        functional_response_priors[prior_index, ]
      },
      helicopter_prior = helicopter_configurations[helicopter_config_rows[[index]], ],
      helicopter_effort_prior = helicopter_effort_priors[effort_prior_rows[[index]], ],
      operational_cost_prior = operational_cost_priors[operational_prior_rows[[index]], ],
      vehicle_rate_prior = vehicle_rate_prior,
      labour_rate_prior = labour_rate_prior,
      mobilisation_cost_draw = fixed_cost_mobilisation[
        fixed_cost_mobilisation$analysis_unit == scenarios$analysis_unit[[index]],
        "mobilisation_fixed_aud"
      ][[1]],
      monitoring_cost_draw = fixed_cost_monitoring[
        fixed_cost_monitoring$analysis_unit == scenarios$analysis_unit[[index]],
        "monitoring_fixed_aud"
      ][[1]]
    )
  })
)
simulation_draws$draw_index <- rep(seq_len(draws), times = nrow(scenarios))
summary <- summarise_draws(simulation_draws)
total_cost_by_draw <- rowSums(matrix(
  simulation_draws$total_cost_aud,
  nrow = draws,
  ncol = nrow(scenarios),
  byrow = FALSE
))
total_cost_summary <- data.frame(
  target_residual_fraction = unique(scenarios$target_residual_fraction),
  total_cost_aud_p05 = unname(stats::quantile(
    total_cost_by_draw,
    probs = 0.05,
    names = FALSE
  )),
  total_cost_aud_median = stats::median(total_cost_by_draw),
  total_cost_aud_p95 = unname(stats::quantile(
    total_cost_by_draw,
    probs = 0.95,
    names = FALSE
  )),
  stringsAsFactors = FALSE
)
cost_benchmarks <- read.csv(cost_benchmarks_path, stringsAsFactors = FALSE)
required_benchmark_columns <- c(
  "analysis_unit", "benchmark_name", "programme_area_km2",
  "animals_removed", "programme_cost_aud", "implied_cost_per_animal_aud",
  "source_url", "interpretation"
)
missing_benchmark_columns <- setdiff(
  required_benchmark_columns,
  names(cost_benchmarks)
)
if (length(missing_benchmark_columns) > 0) {
  stop(
    sprintf(
      "The cost benchmark file is missing required columns: %s",
      paste(missing_benchmark_columns, collapse = ", ")
    ),
    call. = FALSE
  )
}
benchmark_rows <- match(cost_benchmarks$analysis_unit, summary$analysis_unit)
if (anyNA(benchmark_rows)) {
  stop(
    "The cost benchmark file contains analysis units absent from the scenario file.",
    call. = FALSE
  )
}
cost_benchmark_comparison <- cost_benchmarks
cost_benchmark_comparison$model_cost_per_animal_removed_aud_median <-
  summary$cost_per_animal_removed_aud_median[benchmark_rows]
cost_benchmark_comparison$model_to_benchmark_cost_per_animal_ratio <-
  cost_benchmark_comparison$model_cost_per_animal_removed_aud_median /
  cost_benchmark_comparison$implied_cost_per_animal_aud

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
write.csv(
  simulation_draws,
  file.path(output_directory, "simulation_draws.csv"),
  row.names = FALSE
)
write.csv(
  summary,
  file.path(output_directory, "scenario_summary.csv"),
  row.names = FALSE
)
write.csv(
  total_cost_summary,
  file.path(output_directory, "total_cost_summary.csv"),
  row.names = FALSE
)
write.csv(
  scenarios,
  file.path(output_directory, "scenario_inputs_used.csv"),
  row.names = FALSE
)
write.csv(
  density_parameters,
  file.path(output_directory, "density_parameters_used.csv"),
  row.names = FALSE
)
write.csv(
  adult_mass_priors,
  file.path(output_directory, "adult_mass_priors_used.csv"),
  row.names = FALSE
)
write.csv(
  functional_response_priors,
  file.path(output_directory, "functional_response_priors_used.csv"),
  row.names = FALSE
)
write.csv(
  helicopter_configurations,
  file.path(output_directory, "helicopter_configurations_used.csv"),
  row.names = FALSE
)
write.csv(
  helicopter_taxa,
  file.path(output_directory, "helicopter_taxon_configurations_used.csv"),
  row.names = FALSE
)
write.csv(
  helicopter_effort_priors,
  file.path(output_directory, "helicopter_effort_priors_used.csv"),
  row.names = FALSE
)
write.csv(
  operational_cost_priors,
  file.path(output_directory, "operational_cost_priors_used.csv"),
  row.names = FALSE
)
write.csv(
  operational_rate_priors,
  file.path(output_directory, "operational_rate_priors_used.csv"),
  row.names = FALSE
)
write.csv(
  authoritative_distributions,
  file.path(output_directory, "authoritative_distribution_scenarios_used.csv"),
  row.names = FALSE
)
write.csv(
  control_method_constraints,
  file.path(output_directory, "control_method_constraints_used.csv"),
  row.names = FALSE
)
write.csv(
  cost_benchmark_comparison,
  file.path(output_directory, "cost_validation_benchmark_comparison.csv"),
  row.names = FALSE
)

message(
  sprintf(
    "wrote %d draws for %d analysis units to %s",
    nrow(simulation_draws),
    nrow(scenarios),
    normalizePath(output_directory)
  )
)
