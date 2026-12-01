get_option <- function(name, default = NULL) {
  arguments <- commandArgs(trailingOnly = TRUE)
  prefix <- paste0(name, "=")
  match <- arguments[startsWith(arguments, prefix)]
  if (length(match) > 0) {
    return(sub(prefix, "", match[[1]], fixed = TRUE))
  }
  position <- match(name, arguments)
  if (!is.na(position) && position < length(arguments)) {
    return(arguments[[position + 1]])
  }
  default
}

triangular_sample <- function(n, low, mode, high) {
  u <- stats::runif(n)
  probability <- (mode - low) / (high - low)
  ifelse(
    u < probability,
    low + sqrt(u * (high - low) * (mode - low)),
    high - sqrt((1 - u) * (high - low) * (high - mode))
  )
}

parse_numeric_list <- function(value, name) {
  parsed <- suppressWarnings(as.numeric(strsplit(value, ",", fixed = TRUE)[[1]]))
  if (
    length(parsed) == 0L ||
      any(!is.finite(parsed)) ||
      any(parsed <= 0)
  ) {
    stop(sprintf("%s must be a comma-separated list of positive numbers.", name), call. = FALSE)
  }
  parsed
}

years_to_target <- function(initial, target_fraction, annual_removal, growth) {
  target <- initial * target_fraction
  population_after_years <- function(years) {
    if (growth == 0) {
      return(max(0, initial - years * annual_removal))
    }
    multiplier <- (1 + growth)^years
    max(0, multiplier * (initial - annual_removal / growth) +
      annual_removal / growth)
  }
  if (growth > 0 && annual_removal / growth <= initial) {
    return(Inf)
  }
  high <- 1L
  while (population_after_years(high) > target && high < 10000L) {
    high <- high * 2L
  }
  if (population_after_years(high) > target) {
    return(Inf)
  }
  low <- 0L
  while (high - low > 1L) {
    middle <- floor((low + high) / 2)
    if (population_after_years(middle) <= target) {
      high <- middle
    } else {
      low <- middle
    }
  }
  before_removal <- population_after_years(low) * (1 + growth)
  after_removal <- population_after_years(high)
  decline <- before_removal - after_removal
  fraction <- if (decline <= 0) 1 else {
    (before_removal - target) / decline
  }
  low + min(1, max(0, fraction))
}

authoritative_scenarios_path <- "data/output/scenario_inputs_used.csv"
scenarios_path <- get_option("--scenarios-used", authoritative_scenarios_path)
growth_priors_path <- get_option(
  "--growth-priors",
  "data/input/temporal_ungulate_growth_priors.csv"
)
removal_priors_path <- get_option(
  "--removal-priors",
  "data/input/temporal_ungulate_removal_priors.csv"
)
cost_draws_path <- get_option(
  "--cost-draws",
  "data/output/simulation_draws.csv"
)
output_directory <- get_option(
  "--output",
  "data/output/temporal_ungulate_reduction"
)
species <- strsplit(
  get_option("--species", "deer,buffalo,horses,donkeys,camels,goats"),
  ",",
  fixed = TRUE
)[[1]]
draws <- as.integer(get_option("--draws", "10000"))
seed <- as.integer(get_option("--seed", "20261201"))
scale_factors <- parse_numeric_list(
  get_option("--scale-factors", "1,2,5,10,25,50,100"),
  "--scale-factors"
)
targets <- parse_numeric_list(
  get_option("--targets", "0.05,0.01,0.001,0.0001,0.00001"),
  "--targets"
)
horizons <- parse_numeric_list(
  get_option("--horizons", "5,10,20,30,40,50"),
  "--horizons"
)
rate_target <- as.numeric(get_option("--rate-target", "0.001"))
baseline_monitoring_years <- as.numeric(
  get_option("--baseline-monitoring-years", "6")
)

if (is.na(draws) || draws < 1 || is.na(seed)) {
  stop("--draws and --seed must be valid integers.", call. = FALSE)
}
if (any(targets >= 1) || !is.finite(rate_target) ||
    rate_target <= 0 || rate_target >= 1) {
  stop("Targets must be finite and between 0 and 1.", call. = FALSE)
}
if (!is.finite(baseline_monitoring_years) || baseline_monitoring_years <= 0) {
  stop("--baseline-monitoring-years must be positive.", call. = FALSE)
}
if (!file.exists(scenarios_path)) {
  stop(sprintf("Missing authoritative scenarios: %s", scenarios_path), call. = FALSE)
}

scenarios <- read.csv(scenarios_path, stringsAsFactors = FALSE)
required_scenario_columns <- c(
  "analysis_unit", "area_low_km2", "area_mode_km2", "area_high_km2",
  "density_low_per_km2", "density_mode_per_km2", "density_high_per_km2"
)
missing <- setdiff(required_scenario_columns, names(scenarios))
if (length(missing) > 0) {
  stop(sprintf("Scenario input missing: %s", paste(missing, collapse = ", ")), call. = FALSE)
}

growth_priors <- read.csv(growth_priors_path, stringsAsFactors = FALSE)
required_growth_columns <- c("analysis_unit", "growth_rate_low",
                             "growth_rate_mode", "growth_rate_high")
missing <- setdiff(required_growth_columns, names(growth_priors))
if (length(missing) > 0) {
  stop(sprintf("Growth prior missing: %s", paste(missing, collapse = ", ")), call. = FALSE)
}

removal_priors <- read.csv(removal_priors_path, stringsAsFactors = FALSE)
required_removal_columns <- c(
  "analysis_unit", "annual_removals_low", "annual_removals_mode",
  "annual_removals_high", "suggested_reference_population"
)
missing <- setdiff(required_removal_columns, names(removal_priors))
if (length(missing) > 0) {
  stop(sprintf("Removal prior missing: %s", paste(missing, collapse = ", ")), call. = FALSE)
}
if (!file.exists(cost_draws_path)) {
  stop(sprintf("Missing cost draws: %s", cost_draws_path), call. = FALSE)
}
cost_draws <- read.csv(cost_draws_path, stringsAsFactors = FALSE)
required_cost_columns <- c(
  "analysis_unit", "mobilisation_cost_aud", "monitoring_cost_aud",
  "total_cost_aud", "animals_removed"
)
missing <- setdiff(required_cost_columns, names(cost_draws))
if (length(missing) > 0) {
  stop(sprintf("Cost draws missing: %s", paste(missing, collapse = ", ")), call. = FALSE)
}

set.seed(seed)
summary_results <- list()
required_rate_results <- list()
horizon_cost_results <- list()
result_index <- 0L
rate_index <- 0L
cost_index <- 0L

for (taxon in species) {
  scenario <- scenarios[scenarios$analysis_unit == taxon, , drop = FALSE]
  growth_prior <- growth_priors[growth_priors$analysis_unit == taxon, , drop = FALSE]
  removal_prior <- removal_priors[
    removal_priors$analysis_unit == taxon, , drop = FALSE
  ]
  if (nrow(scenario) != 1L || nrow(growth_prior) != 1L ||
      nrow(removal_prior) != 1L) {
    stop(sprintf("Missing exactly one input row for %s.", taxon), call. = FALSE)
  }
  reference_population <- removal_prior$suggested_reference_population
  if (!is.finite(reference_population) || reference_population <= 0) {
    stop(sprintf("Invalid reference population for %s.", taxon), call. = FALSE)
  }

  initial_population <- triangular_sample(
    draws, scenario$area_low_km2, scenario$area_mode_km2, scenario$area_high_km2
  ) * triangular_sample(
    draws, scenario$density_low_per_km2,
    scenario$density_mode_per_km2, scenario$density_high_per_km2
  )
  annual_removal_rate <- triangular_sample(
    draws,
    removal_prior$annual_removals_low / reference_population,
    removal_prior$annual_removals_mode / reference_population,
    removal_prior$annual_removals_high / reference_population
  )
  annual_removals <- initial_population * annual_removal_rate
  growth_rate <- triangular_sample(
    draws, growth_prior$growth_rate_low,
    growth_prior$growth_rate_mode, growth_prior$growth_rate_high
  )
  species_cost_draws <- cost_draws[
    cost_draws$analysis_unit == taxon, , drop = FALSE
  ]
  if (nrow(species_cost_draws) == 0L) {
    stop(sprintf("No cost draws found for %s.", taxon), call. = FALSE)
  }
  cost_draw_count <- min(draws, nrow(species_cost_draws))
  cost_draw_index <- seq_len(cost_draw_count)
  fixed_species_cost <- scenario$surveillance_fixed_aud +
    scenario$verification_fixed_aud
  variable_cost_per_animal <- (
    species_cost_draws$total_cost_aud -
      species_cost_draws$mobilisation_cost_aud -
      species_cost_draws$monitoring_cost_aud -
      fixed_species_cost
  ) / species_cost_draws$animals_removed

  for (scale_factor in scale_factors) {
    for (target_fraction in targets) {
      years <- vapply(seq_len(draws), function(index) {
        years_to_target(
          initial_population[[index]], target_fraction,
          annual_removals[[index]] * scale_factor, growth_rate[[index]]
        )
      }, numeric(1))
      finite_years <- years[is.finite(years)]
      result_index <- result_index + 1L
      summary_results[[result_index]] <- data.frame(
        analysis_unit = taxon,
        suggested_reference_population = removal_prior$suggested_reference_population,
        annual_removal_rate_p05 = unname(stats::quantile(annual_removal_rate, 0.05)),
        annual_removal_rate_median = stats::median(annual_removal_rate),
        annual_removal_rate_p95 = unname(stats::quantile(annual_removal_rate, 0.95)),
        coordination_scale_factor = scale_factor,
        target_residual_fraction = target_fraction,
        initial_population_p05 = unname(stats::quantile(initial_population, 0.05)),
        initial_population_median = stats::median(initial_population),
        initial_population_p95 = unname(stats::quantile(initial_population, 0.95)),
        annual_removals_p05 = unname(stats::quantile(annual_removals * scale_factor, 0.05)),
        annual_removals_median = stats::median(annual_removals * scale_factor),
        annual_removals_p95 = unname(stats::quantile(annual_removals * scale_factor, 0.95)),
        growth_rate_p05 = unname(stats::quantile(growth_rate, 0.05)),
        growth_rate_median = stats::median(growth_rate),
        growth_rate_p95 = unname(stats::quantile(growth_rate, 0.95)),
        target_reached_fraction = length(finite_years) / draws,
        years_to_target_p05 = if (length(finite_years) == 0) Inf else unname(stats::quantile(finite_years, 0.05)),
        years_to_target_median = if (length(finite_years) == 0) Inf else stats::median(finite_years),
        years_to_target_p95 = if (length(finite_years) == 0) Inf else unname(stats::quantile(finite_years, 0.95)),
        stringsAsFactors = FALSE
      )
    }
  }

  for (horizon in horizons) {
    growth_sum <- ifelse(
      growth_rate == 0, horizon,
      ((1 + growth_rate)^horizon - 1) / growth_rate
    )
    required_annual_removals <- (
      initial_population * (1 + growth_rate)^horizon -
        initial_population * rate_target
    ) / growth_sum
    required_rate_percent <- 100 * required_annual_removals / initial_population
    rate_index <- rate_index + 1L
    required_rate_results[[rate_index]] <- data.frame(
      analysis_unit = taxon,
      suggested_reference_population = removal_prior$suggested_reference_population,
      horizon_years = horizon,
      target_residual_fraction = rate_target,
      required_annual_removals_p50 = unname(stats::quantile(required_annual_removals, 0.50)),
      required_annual_removals_p90 = unname(stats::quantile(required_annual_removals, 0.90)),
      required_annual_removals_p95 = unname(stats::quantile(required_annual_removals, 0.95)),
      required_cull_rate_percent_n0_p50 = unname(stats::quantile(required_rate_percent, 0.50)),
      required_cull_rate_percent_n0_p90 = unname(stats::quantile(required_rate_percent, 0.90)),
      required_cull_rate_percent_n0_p95 = unname(stats::quantile(required_rate_percent, 0.95)),
      stringsAsFactors = FALSE
    )
    total_removals <- required_annual_removals * horizon
    annual_monitoring_cost <- species_cost_draws$monitoring_cost_aud[
      cost_draw_index
    ] / baseline_monitoring_years
    horizon_cost <- species_cost_draws$mobilisation_cost_aud[
      cost_draw_index
    ] +
      fixed_species_cost +
      horizon * annual_monitoring_cost +
      total_removals[cost_draw_index] *
      variable_cost_per_animal[cost_draw_index]
    cost_index <- cost_index + 1L
    horizon_cost_results[[cost_index]] <- data.frame(
      analysis_unit = taxon,
      horizon_years = horizon,
      target_residual_fraction = rate_target,
      total_removals_p50 = unname(stats::quantile(total_removals, 0.50)),
      total_removals_p90 = unname(stats::quantile(total_removals, 0.90)),
      baseline_cost_aud_median = stats::median(species_cost_draws$total_cost_aud),
      horizon_cost_aud_p05 = unname(stats::quantile(horizon_cost, 0.05)),
      horizon_cost_aud_median = stats::median(horizon_cost),
      horizon_cost_aud_p95 = unname(stats::quantile(horizon_cost, 0.95)),
      stringsAsFactors = FALSE
    )
  }
}

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
write.csv(
  do.call(rbind, summary_results),
  file.path(output_directory, "temporal_ungulate_reduction_summary.csv"),
  row.names = FALSE
)
write.csv(
  do.call(rbind, required_rate_results),
  file.path(output_directory, "temporal_ungulate_required_rates.csv"),
  row.names = FALSE
)
write.csv(
  do.call(rbind, horizon_cost_results),
  file.path(output_directory, "temporal_ungulate_horizon_costs.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(
    species = paste(species, collapse = ","),
    scenarios_path = scenarios_path,
    growth_priors_path = growth_priors_path,
    removal_priors_path = removal_priors_path,
    cost_draws_path = cost_draws_path,
    removal_prior_interpretation = "Species-specific annual-removal priors converted to rates by dividing by the suggested reference population, then applied to each simulated national N0.",
    horizon_cost_interpretation = "Required-removal cost screen; monitoring annualised over baseline_monitoring_years; species-specific removal priors supplied by the user.",
    baseline_monitoring_years = baseline_monitoring_years,
    draws = draws,
    seed = seed,
    stringsAsFactors = FALSE
  ),
  file.path(output_directory, "temporal_ungulate_inputs_used.csv"),
  row.names = FALSE
)
message(sprintf(
  "wrote temporal summaries for %d species to %s",
  length(species), normalizePath(output_directory)
))
