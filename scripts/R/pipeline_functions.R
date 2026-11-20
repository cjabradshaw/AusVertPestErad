required_scenario_columns <- c(
  "analysis_unit", "area_low_km2", "area_mode_km2", "area_high_km2",
  "density_low_per_km2", "density_mode_per_km2", "density_high_per_km2",
  "mobilisation_fixed_aud", "monitoring_fixed_aud",
  "surveillance_fixed_aud", "verification_fixed_aud",
  "helicopter_hourly_aud", "helicopter_hours_per_animal",
  "vehicle_hourly_aud", "vehicle_hours_per_animal",
  "labour_hourly_aud", "labour_hours_per_animal",
  "consumables_per_animal_aud", "processing_per_animal_aud",
  "functional_response_scale", "functional_response_shape",
  "target_residual_fraction"
)

require_columns <- function(data, columns, path) {
  missing <- setdiff(columns, names(data))
  if (length(missing) > 0) {
    stop(
      sprintf("%s is missing required columns: %s", path, paste(missing, collapse = ", ")),
      call. = FALSE
    )
  }
}

validate_triangular_parameters <- function(
  data,
  columns,
  strictly_positive = TRUE
) {
  values <- as.matrix(data[columns])
  low_invalid <- if (strictly_positive) values[, 1] <= 0 else values[, 1] < 0
  if (any(!is.finite(values)) || any(low_invalid) ||
      any(values[, 1] > values[, 2]) || any(values[, 2] > values[, 3])) {
    stop(
      sprintf(
        "%s must contain finite, positive low/mode/high values in ascending order.",
        paste(columns, collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

apply_functional_response_fallback <- function(scenarios) {
  excluded_units <- c("cane_toads", "cats", "foxes", "rabbits")
  large_vertebrate_rows <- !scenarios$analysis_unit %in% excluded_units

  scale_mean <- mean(
    scenarios$functional_response_scale[
      large_vertebrate_rows &
        is.finite(scenarios$functional_response_scale)
    ],
    na.rm = TRUE
  )
  shape_mean <- mean(
    scenarios$functional_response_shape[
      large_vertebrate_rows &
        is.finite(scenarios$functional_response_shape)
    ],
    na.rm = TRUE
  )
  if (!is.finite(scale_mean) || !is.finite(shape_mean)) {
    stop(
      "At least one large-vertebrate functional-response mean is unavailable.",
      call. = FALSE
    )
  }

  missing_scale <- large_vertebrate_rows &
    !is.finite(scenarios$functional_response_scale)
  missing_shape <- large_vertebrate_rows &
    !is.finite(scenarios$functional_response_shape)
  scenarios$functional_response_scale[missing_scale] <- scale_mean
  scenarios$functional_response_shape[missing_shape] <- shape_mean
  scenarios
}

read_scenarios <- function(path) {
  scenarios <- read.csv(path, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  require_columns(scenarios, required_scenario_columns, path)

  if (anyDuplicated(scenarios$analysis_unit)) {
    stop("analysis_unit values must be unique.", call. = FALSE)
  }
  if (any(!nzchar(scenarios$analysis_unit))) {
    stop("analysis_unit cannot be empty.", call. = FALSE)
  }

  scenarios <- apply_functional_response_fallback(scenarios)

  validate_triangular_parameters(
    scenarios,
    c("area_low_km2", "area_mode_km2", "area_high_km2")
  )
  validate_triangular_parameters(
    scenarios,
    c(
      "density_low_per_km2", "density_mode_per_km2",
      "density_high_per_km2"
    )
  )

  non_negative <- setdiff(required_scenario_columns, c(
    "analysis_unit", "area_low_km2", "area_mode_km2", "area_high_km2",
    "density_low_per_km2", "density_mode_per_km2", "density_high_per_km2"
  ))
  non_negative <- setdiff(non_negative, "target_residual_fraction")
  if (any(!is.finite(as.matrix(scenarios[non_negative]))) ||
      any(as.matrix(scenarios[non_negative]) < 0)) {
    stop("Cost and functional-response inputs must be finite and non-negative.", call. = FALSE)
  }
  if (any(!is.finite(scenarios$target_residual_fraction)) ||
      any(scenarios$target_residual_fraction < 0) ||
      any(scenarios$target_residual_fraction >= 1)) {
    stop("target_residual_fraction must be at least 0 and less than 1.", call. = FALSE)
  }

  scenarios
}

read_control_method_constraints <- function(path) {
  constraints <- read.csv(path, stringsAsFactors = FALSE)
  required_columns <- c("analysis_unit", "method", "viable", "reason")
  require_columns(constraints, required_columns, path)

  if (anyDuplicated(constraints[c("analysis_unit", "method")])) {
    stop(
      "Control method constraints must have one row per analysis_unit and method.",
      call. = FALSE
    )
  }
  if (any(is.na(constraints$viable))) {
    stop("Control method constraint viability values cannot be missing.", call. = FALSE)
  }

  constraints
}

validate_control_method_constraints <- function(scenarios, constraints) {
  prohibited_helicopter_units <- constraints$analysis_unit[
    constraints$method == "helicopter" & !constraints$viable
  ]
  constrained_scenarios <- scenarios[
    scenarios$analysis_unit %in% prohibited_helicopter_units,
  ]
  invalid_units <- constrained_scenarios$analysis_unit[
    constrained_scenarios$helicopter_hourly_aud != 0 |
      constrained_scenarios$helicopter_hours_per_animal != 0
  ]

  if (length(invalid_units) > 0) {
    stop(
      sprintf(
        "Helicopter costs and hours must be zero for: %s",
        paste(invalid_units, collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

triangular_sample <- function(n, low, mode, high) {
  if (low == high) {
    return(rep(low, n))
  }

  probability_at_mode <- (mode - low) / (high - low)
  uniform <- runif(n)
  ifelse(
    uniform <= probability_at_mode,
    low + sqrt(uniform * (high - low) * (mode - low)),
    high - sqrt((1 - uniform) * (high - low) * (high - mode))
  )
}

sample_adult_mass <- function(meanlog, sdlog, n) {
  stats::rlnorm(
    n = n,
    meanlog = meanlog,
    sdlog = sdlog
  )
}

simulate_scenario <- function(
  scenario,
  draws,
  stages,
  adult_mass_prior = NULL,
  functional_response_prior = NULL,
  helicopter_prior = NULL,
  helicopter_effort_prior = NULL,
  operational_cost_prior = NULL,
  vehicle_rate_prior = NULL,
  labour_rate_prior = NULL,
  monitoring_design_prior = NULL,
  monitoring_years = 3,
  mobilisation_unit_cost_priors = NULL,
  mobilisation_taxon_prior = NULL,
  mobilisation_prior = NULL,
  monitoring_prior = NULL,
  mobilisation_cost_draw = NULL,
  monitoring_cost_draw = NULL
) {
  area <- triangular_sample(
    draws,
    scenario[["area_low_km2"]],
    scenario[["area_mode_km2"]],
    scenario[["area_high_km2"]]
  )
  density <- triangular_sample(
    draws,
    scenario[["density_low_per_km2"]],
    scenario[["density_mode_per_km2"]],
    scenario[["density_high_per_km2"]]
  )
  adult_mass_kg <- if (is.null(adult_mass_prior)) {
    rep(NA_real_, draws)
  } else {
    sample_adult_mass(
      adult_mass_prior[["log_mean"]],
      adult_mass_prior[["log_sd"]],
      draws
    )
  }
  functional_response_scale <- rep(
    scenario[["functional_response_scale"]],
    draws
  )
  functional_response_shape <- rep(
    scenario[["functional_response_shape"]],
    draws
  )
  if (!is.null(functional_response_prior)) {
    functional_response_scale <- triangular_sample(
      draws,
      functional_response_prior[["scale_low"]],
      functional_response_prior[["scale_mode"]],
      functional_response_prior[["scale_high"]]
    )
    functional_response_shape <- triangular_sample(
      draws,
      functional_response_prior[["shape_low"]],
      functional_response_prior[["shape_mode"]],
      functional_response_prior[["shape_high"]]
    )
  }
  helicopter_hourly_aud <- rep(scenario[["helicopter_hourly_aud"]], draws)
  if (!is.null(helicopter_prior)) {
    helicopter_hourly_aud <- triangular_sample(
      draws,
      helicopter_prior[["helicopter_hourly_low_2026_aud"]],
      helicopter_prior[["helicopter_hourly_mode_2026_aud"]],
      helicopter_prior[["helicopter_hourly_high_2026_aud"]]
    )
  }
  helicopter_hours_per_animal <- rep(
    scenario[["helicopter_hours_per_animal"]],
    draws
  )
  if (!is.null(helicopter_effort_prior)) {
    helicopter_hours_per_animal <- triangular_sample(
      draws,
      helicopter_effort_prior[["hours_low"]],
      helicopter_effort_prior[["hours_mode"]],
      helicopter_effort_prior[["hours_high"]]
    )
  }
  vehicle_hourly_aud <- rep(scenario[["vehicle_hourly_aud"]], draws)
  labour_hourly_aud <- rep(scenario[["labour_hourly_aud"]], draws)
  vehicle_hours_per_animal <- rep(
    scenario[["vehicle_hours_per_animal"]],
    draws
  )
  labour_hours_per_animal <- rep(
    scenario[["labour_hours_per_animal"]],
    draws
  )
  consumables_per_animal_aud <- rep(
    scenario[["consumables_per_animal_aud"]],
    draws
  )
  processing_per_animal_aud <- rep(
    scenario[["processing_per_animal_aud"]],
    draws
  )
  if (!is.null(vehicle_rate_prior)) {
    vehicle_hourly_aud <- triangular_sample(
      draws,
      vehicle_rate_prior[["low"]],
      vehicle_rate_prior[["mode"]],
      vehicle_rate_prior[["high"]]
    )
  }
  if (!is.null(labour_rate_prior)) {
    labour_hourly_aud <- triangular_sample(
      draws,
      labour_rate_prior[["low"]],
      labour_rate_prior[["mode"]],
      labour_rate_prior[["high"]]
    )
  }
  if (!is.null(operational_cost_prior)) {
    vehicle_hours_per_animal <- triangular_sample(
      draws,
      operational_cost_prior[["vehicle_hours_low"]],
      operational_cost_prior[["vehicle_hours_mode"]],
      operational_cost_prior[["vehicle_hours_high"]]
    )
    labour_hours_per_animal <- triangular_sample(
      draws,
      operational_cost_prior[["labour_hours_low"]],
      operational_cost_prior[["labour_hours_mode"]],
      operational_cost_prior[["labour_hours_high"]]
    )
    consumables_per_animal_aud <- triangular_sample(
      draws,
      operational_cost_prior[["consumables_low"]],
      operational_cost_prior[["consumables_mode"]],
      operational_cost_prior[["consumables_high"]]
    )
    processing_per_animal_aud <- triangular_sample(
      draws,
      operational_cost_prior[["processing_low"]],
      operational_cost_prior[["processing_mode"]],
      operational_cost_prior[["processing_high"]]
    )
  }
  initial_population <- area * density
  animals_removed <- initial_population * (1 - scenario[["target_residual_fraction"]])
  if (!is.null(monitoring_cost_draw)) {
    monitored_blocks <- rep(NA_real_, draws)
    monitoring_cost <- as.numeric(monitoring_cost_draw)
  } else {
    monitoring_block_cost <- triangular_sample(
      draws,
      monitoring_design_prior[["block_cost_low_annual_aud"]],
      monitoring_design_prior[["block_cost_mode_annual_aud"]],
      monitoring_design_prior[["block_cost_high_annual_aud"]]
    )
    monitoring_data_cost <- triangular_sample(
      draws,
      monitoring_design_prior[["data_cost_low_annual_aud"]],
      monitoring_design_prior[["data_cost_mode_annual_aud"]],
      monitoring_design_prior[["data_cost_high_annual_aud"]]
    )
    monitored_blocks <- area / monitoring_design_prior[["block_area_km2"]]
    monitoring_cost <- monitoring_years *
      (monitored_blocks * monitoring_block_cost + monitoring_data_cost)
  }
  if (!is.null(mobilisation_cost_draw)) {
    mobilisation_cost <- as.numeric(mobilisation_cost_draw)
  } else {
    mobilisation_cost <- 0
    mobilisation_components <- list(
      national_setup = 1,
      regional_hub_setup = triangular_sample(
        draws,
        mobilisation_taxon_prior[["hubs_low"]],
        mobilisation_taxon_prior[["hubs_mode"]],
        mobilisation_taxon_prior[["hubs_high"]]
      ),
      ordinary_campaign = triangular_sample(
        draws,
        mobilisation_taxon_prior[["ordinary_campaigns_low"]],
        mobilisation_taxon_prior[["ordinary_campaigns_mode"]],
        mobilisation_taxon_prior[["ordinary_campaigns_high"]]
      ),
      remote_campaign = triangular_sample(
        draws,
        mobilisation_taxon_prior[["remote_campaigns_low"]],
        mobilisation_taxon_prior[["remote_campaigns_mode"]],
        mobilisation_taxon_prior[["remote_campaigns_high"]]
      ),
      specialist_system = triangular_sample(
        draws,
        mobilisation_taxon_prior[["specialist_systems_low"]],
        mobilisation_taxon_prior[["specialist_systems_mode"]],
        mobilisation_taxon_prior[["specialist_systems_high"]]
      )
    )
    for (component in names(mobilisation_components)) {
      unit_cost <- mobilisation_unit_cost_priors[
        mobilisation_unit_cost_priors$component == component,
      ]
      sampled_cost <- triangular_sample(
        draws,
        unit_cost$low_aud,
        unit_cost$mode_aud,
        unit_cost$high_aud
      )
      mobilisation_cost <- mobilisation_cost +
        mobilisation_components[[component]] * sampled_cost
    }
  }
  if (!is.null(mobilisation_prior)) {
    mobilisation_cost <- triangular_sample(
      draws,
      mobilisation_prior[["mob_low"]],
      mobilisation_prior[["mob_mode"]],
      mobilisation_prior[["mob_high"]]
    )
  }
  if (!is.null(monitoring_prior)) {
    monitoring_cost <- triangular_sample(
      draws,
      monitoring_prior[["monitor_low"]],
      monitoring_prior[["monitor_mode"]],
      monitoring_prior[["monitor_high"]]
    )
  }
  base_variable_cost_per_animal <-
    helicopter_hourly_aud * helicopter_hours_per_animal +
    vehicle_hourly_aud * vehicle_hours_per_animal +
    labour_hourly_aud * labour_hours_per_animal +
    consumables_per_animal_aud +
    processing_per_animal_aud

  remaining_fraction <- seq(
    from = 1 - (1 - scenario[["target_residual_fraction"]]) / stages,
    to = scenario[["target_residual_fraction"]],
    length.out = stages
  )
  cost_multiplier <- vapply(
    seq_len(draws),
    function(index) {
      mean(
        1 + functional_response_scale[[index]] *
          (1 - remaining_fraction)^functional_response_shape[[index]]
      )
    },
    numeric(1)
  )
  variable_cost <- animals_removed * base_variable_cost_per_animal *
    cost_multiplier
  fixed_cost <-
    scenario[["surveillance_fixed_aud"]] +
    scenario[["verification_fixed_aud"]]
  total_cost <- fixed_cost + mobilisation_cost + monitoring_cost + variable_cost

  data.frame(
    analysis_unit = scenario[["analysis_unit"]],
    sampled_area_km2 = as.numeric(area),
    sampled_density_per_km2 = as.numeric(density),
    adult_mass_kg = as.numeric(adult_mass_kg),
    helicopter_hourly_aud = as.numeric(helicopter_hourly_aud),
    helicopter_hours_per_animal = as.numeric(helicopter_hours_per_animal),
    vehicle_hourly_aud = as.numeric(vehicle_hourly_aud),
    vehicle_hours_per_animal = as.numeric(vehicle_hours_per_animal),
    labour_hourly_aud = as.numeric(labour_hourly_aud),
    labour_hours_per_animal = as.numeric(labour_hours_per_animal),
    consumables_per_animal_aud = as.numeric(consumables_per_animal_aud),
    processing_per_animal_aud = as.numeric(processing_per_animal_aud),
    monitored_blocks = as.numeric(monitored_blocks),
    monitoring_cost_aud = as.numeric(monitoring_cost),
    mobilisation_cost_aud = as.numeric(mobilisation_cost),
    functional_response_scale = as.numeric(functional_response_scale),
    functional_response_shape = as.numeric(functional_response_shape),
    initial_population = as.numeric(initial_population),
    animals_removed = as.numeric(animals_removed),
    total_cost_aud = as.numeric(total_cost),
    cost_per_animal_removed_aud = as.numeric(total_cost / animals_removed),
    stringsAsFactors = FALSE
  )
}

summarise_draws <- function(draws) {
  metrics <- c(
    "sampled_area_km2", "sampled_density_per_km2", "adult_mass_kg",
    "initial_population",
    "animals_removed", "total_cost_aud", "cost_per_animal_removed_aud"
  )
  summaries <- lapply(metrics, function(metric) {
    aggregate(
      draws[[metric]],
      by = list(analysis_unit = draws$analysis_unit),
      FUN = function(values) {
        quantile(values, probs = c(0.05, 0.5, 0.95), names = FALSE)
      }
    )
  })

  result <- data.frame(analysis_unit = sort(unique(draws$analysis_unit)))
  for (index in seq_along(metrics)) {
    metric <- metrics[[index]]
    values <- summaries[[index]]
    values <- values[match(result$analysis_unit, values$analysis_unit), "x"]
    result[[paste0(metric, "_p05")]] <- values[, 1]
    result[[paste0(metric, "_median")]] <- values[, 2]
    result[[paste0(metric, "_p95")]] <- values[, 3]
  }
  result[order(result$total_cost_aud_median), ]
}
