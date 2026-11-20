# mobilisation_monitoring_priors.R
# Structured 2026-AUD priors for mobilisation and monitoring costs
# Generated for the AusVertPestErad pipeline.
#
# Accounting boundaries:
# - mobilisation: one-off programme establishment, hubs, campaign deployments,
#   and specialist-system establishment.
# - monitoring: baseline and repeated monitoring during active control.
# - excludes low-density surveillance and formal verification/proof of freedom.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(purrr)
})

# ---- Helpers -----------------------------------------------------------------

rtri <- function(n, low, mode, high) {
  if (any(!is.finite(c(low, mode, high)))) stop("Triangular parameters must be finite")
  if (low > mode || mode > high) stop("Require low <= mode <= high")
  if (low == high) return(rep(low, n))
  u <- runif(n)
  f <- (mode - low) / (high - low)
  ifelse(
    u < f,
    low + sqrt(u * (high - low) * (mode - low)),
    high - sqrt((1 - u) * (high - low) * (high - mode))
  )
}

sample_tri_cols <- function(data, prefix, n, integer = FALSE) {
  vals <- rtri(n, data[[paste0(prefix, "_low")]],
                 data[[paste0(prefix, "_mode")]],
                 data[[paste0(prefix, "_high")]])
  if (integer) vals <- round(vals)
  vals
}

validate_lmh <- function(x, stems) {
  for (s in stems) {
    z <- x[c(paste0(s, "_low"), paste0(s, "_mode"), paste0(s, "_high"))]
    bad <- which(z[[1]] > z[[2]] | z[[2]] > z[[3]])
    if (length(bad)) stop("Invalid low/mode/high ordering for ", s,
                          " in rows: ", paste(bad, collapse = ", "))
  }
  invisible(x)
}

# ---- Shared unit-cost priors: 2026 AUD ---------------------------------------
# These are structured programme-design priors, not directly observed unit costs.

mobilisation_unit_priors <- tibble(
  component = c("national_setup", "regional_hub_setup",
                "ordinary_campaign", "remote_campaign",
                "specialist_system_setup"),
  low  = c(2.0e6, 0.5e6, 0.05e6, 0.15e6, 0.25e6),
  mode = c(5.0e6, 1.5e6, 0.15e6, 0.50e6, 1.00e6),
  high = c(10.0e6, 4.0e6, 0.40e6, 1.50e6, 4.00e6)
)

monitoring_unit_priors <- tibble(
  component = c(
    "initial_design", "annual_national_coordination", "annual_block_coordination",
    "annual_data_reporting", "camera_conventional_capital",
    "camera_connected_capital", "camera_conventional_annual",
    "camera_connected_annual", "survey_large_herbivore_block",
    "survey_pig_block", "survey_predator_block", "survey_rabbit_block",
    "survey_cane_toad_block", "detector_dog_team_year", "edna_catchment_year"
  ),
  low = c(1e6, 0.5e6, 0.03e6, 0.5e6, 800, 2000, 400, 800,
          0.15e6, 0.25e6, 0.4e6, 0.15e6, 0.2e6, 0.25e6, 0.03e6),
  mode = c(3e6, 1.5e6, 0.10e6, 2e6, 1500, 3500, 1000, 1800,
           0.4e6, 0.75e6, 1.2e6, 0.5e6, 0.75e6, 0.45e6, 0.10e6),
  high = c(8e6, 4e6, 0.30e6, 6e6, 3000, 6000, 2500, 4000,
           1.0e6, 2.0e6, 3.0e6, 1.5e6, 2.0e6, 0.8e6, 0.30e6)
)

# ---- Taxon-specific mobilisation quantities ---------------------------------

mobilisation_quantity_priors <- tribble(
  ~analysis_unit, ~n_hubs_low, ~n_hubs_mode, ~n_hubs_high,
  ~n_ordinary_low, ~n_ordinary_mode, ~n_ordinary_high,
  ~n_remote_low, ~n_remote_mode, ~n_remote_high,
  ~n_specialist_low, ~n_specialist_mode, ~n_specialist_high,
  "goats",      5,7,9,   15,30,60,   5,15,35,   1,3,7,
  "donkeys",    3,5,7,    5,12,25,   8,20,40,   0,2,5,
  "camels",     3,5,7,    3,8,15,   12,30,60,   1,3,6,
  "pigs",       5,8,9,   25,60,120,  8,25,60,   3,8,15,
  "deer",       4,7,9,   20,45,90,   2,8,20,    2,5,10,
  "horses",     4,6,8,   10,25,50,   5,15,30,   1,3,6,
  "buffalo",    1,2,3,    2,5,10,    6,15,30,   1,2,5,
  "banteng",    1,1,2,    0,1,3,     2,4,8,     0,1,3,
  "cats",       6,8,9,   60,150,350,15,50,120,  5,15,30,
  "foxes",      5,7,8,   50,120,280, 5,20,50,   3,10,20,
  "rabbits",    6,8,9,   50,140,320, 5,20,60,   3,10,25,
  "cane_toads", 3,5,7,   20,60,150, 10,35,80,   3,10,25
)

# ---- Taxon-specific monitoring quantities -----------------------------------
# active blocks are monitored per year; they are not the total occupied range.

monitoring_quantity_priors <- tribble(
  ~analysis_unit, ~years_low, ~years_mode, ~years_high,
  ~blocks_low, ~blocks_mode, ~blocks_high,
  ~rounds_low, ~rounds_mode, ~rounds_high,
  ~block_area_km2, ~survey_component, ~device_type,
  ~device_spacing_low_km2, ~device_spacing_mode_km2, ~device_spacing_high_km2,
  ~dog_teams_low, ~dog_teams_mode, ~dog_teams_high,
  ~edna_catchments_low, ~edna_catchments_mode, ~edna_catchments_high,
  "goats",      3,5,8, 20,50,120, 1,2,4, 10000,"survey_large_herbivore_block","none",NA,NA,NA, 0,0,1, 0,0,0,
  "donkeys",    3,5,8, 12,30,70,  1,2,4, 10000,"survey_large_herbivore_block","none",NA,NA,NA, 0,0,1, 0,0,0,
  "camels",     4,6,10,20,50,100, 1,2,4, 10000,"survey_large_herbivore_block","none",NA,NA,NA, 0,0,1, 0,0,0,
  "pigs",       4,7,12,30,80,180, 2,4,8, 10000,"survey_pig_block","connected",50,20,5, 1,3,8, 5,20,60,
  "deer",       4,6,10,25,60,140, 1,2,4, 10000,"survey_large_herbivore_block","conventional",50,20,10, 0,1,3, 0,0,0,
  "horses",     3,5,8, 15,40,90,  1,2,4, 10000,"survey_large_herbivore_block","none",NA,NA,NA, 0,0,1, 0,0,0,
  "buffalo",    3,5,8, 8,20,45,   1,2,4, 10000,"survey_large_herbivore_block","none",NA,NA,NA, 0,0,1, 0,0,0,
  "banteng",    3,5,8, 1,3,6,     2,4,8, 10000,"survey_large_herbivore_block","connected",50,20,10, 0,1,2, 0,0,0,
  "cats",       7,12,20,100,300,800,2,4,8,1000,"survey_predator_block","connected",5,2,1, 2,8,20, 0,0,0,
  "foxes",      6,10,18,80,250,700,2,4,8,1000,"survey_predator_block","conventional",10,4,2, 1,4,12, 0,0,0,
  "rabbits",    5,10,18,50,150,450,2,4,8,10000,"survey_rabbit_block","sentinel",50,20,5, 0,1,3, 0,0,0,
  "cane_toads", 5,10,20,30,100,300,2,4,8,10000,"survey_cane_toad_block","sentinel",100,40,10, 0,0,1, 10,40,120
)

# ---- Draw functions -----------------------------------------------------------

draw_component <- function(tbl, component_name, n) {
  z <- filter(tbl, .data$component == .env$component_name)
  if (nrow(z) != 1) stop("Missing or duplicated component: ", component_name)
  rtri(n, z$low, z$mode, z$high)
}

draw_mobilisation <- function(n = 10000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  validate_lmh(mobilisation_quantity_priors,
               c("n_hubs", "n_ordinary", "n_remote", "n_specialist"))

  map_dfr(seq_len(nrow(mobilisation_quantity_priors)), function(i) {
    z <- mobilisation_quantity_priors[i, ]
    n_hubs <- sample_tri_cols(z, "n_hubs", n, TRUE)
    n_ordinary <- sample_tri_cols(z, "n_ordinary", n, TRUE)
    n_remote <- sample_tri_cols(z, "n_remote", n, TRUE)
    n_specialist <- sample_tri_cols(z, "n_specialist", n, TRUE)

    national_setup <- draw_component(mobilisation_unit_priors, "national_setup", n)
    hub_unit <- draw_component(mobilisation_unit_priors, "regional_hub_setup", n)
    ordinary_unit <- draw_component(mobilisation_unit_priors, "ordinary_campaign", n)
    remote_unit <- draw_component(mobilisation_unit_priors, "remote_campaign", n)
    specialist_unit <- draw_component(mobilisation_unit_priors, "specialist_system_setup", n)

    tibble(
      draw = seq_len(n), analysis_unit = z$analysis_unit,
      national_setup_aud = national_setup,
      regional_hubs_aud = n_hubs * hub_unit,
      ordinary_campaigns_aud = n_ordinary * ordinary_unit,
      remote_campaigns_aud = n_remote * remote_unit,
      specialist_systems_aud = n_specialist * specialist_unit,
      mobilisation_fixed_aud = national_setup_aud + regional_hubs_aud +
        ordinary_campaigns_aud + remote_campaigns_aud + specialist_systems_aud
    )
  })
}

draw_monitoring <- function(n = 10000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  validate_lmh(monitoring_quantity_priors,
               c("years", "blocks", "rounds", "dog_teams", "edna_catchments"))

  map_dfr(seq_len(nrow(monitoring_quantity_priors)), function(i) {
    z <- monitoring_quantity_priors[i, ]
    years <- pmax(1L, sample_tri_cols(z, "years", n, TRUE))
    blocks <- pmax(1L, sample_tri_cols(z, "blocks", n, TRUE))
    rounds <- pmax(1L, sample_tri_cols(z, "rounds", n, TRUE))
    dog_teams <- pmax(0L, sample_tri_cols(z, "dog_teams", n, TRUE))
    edna_catchments <- pmax(0L, sample_tri_cols(z, "edna_catchments", n, TRUE))

    initial_design <- draw_component(monitoring_unit_priors, "initial_design", n)
    annual_coord <- draw_component(monitoring_unit_priors, "annual_national_coordination", n)
    annual_block_coord <- draw_component(monitoring_unit_priors, "annual_block_coordination", n)
    annual_data <- draw_component(monitoring_unit_priors, "annual_data_reporting", n)
    survey_unit <- draw_component(monitoring_unit_priors, z$survey_component, n)
    dog_unit <- draw_component(monitoring_unit_priors, "detector_dog_team_year", n)
    edna_unit <- draw_component(monitoring_unit_priors, "edna_catchment_year", n)

    # Devices are deployed once; annual service/processing is recurrent.
    if (z$device_type == "none") {
      n_devices <- rep(0L, n)
      device_capital_unit <- device_service_unit <- rep(0, n)
    } else {
      spacing <- rtri(n, z$device_spacing_high_km2,
                         z$device_spacing_mode_km2,
                         z$device_spacing_low_km2)
      # Reversed low/high spacing because lower spacing means more devices.
      n_devices <- ceiling(blocks * z$block_area_km2 / spacing)
      if (z$device_type == "connected") {
        device_capital_unit <- draw_component(monitoring_unit_priors, "camera_connected_capital", n)
        device_service_unit <- draw_component(monitoring_unit_priors, "camera_connected_annual", n)
      } else if (z$device_type == "conventional") {
        device_capital_unit <- draw_component(monitoring_unit_priors, "camera_conventional_capital", n)
        device_service_unit <- draw_component(monitoring_unit_priors, "camera_conventional_annual", n)
      } else { # sentinel: costed like conventional field stations
        device_capital_unit <- draw_component(monitoring_unit_priors, "camera_conventional_capital", n)
        device_service_unit <- draw_component(monitoring_unit_priors, "camera_conventional_annual", n)
      }
    }

    survey_aud <- years * blocks * rounds * survey_unit
    coordination_aud <- years * (annual_coord + blocks * annual_block_coord + annual_data)
    device_capital_aud <- n_devices * device_capital_unit
    device_recurrent_aud <- years * n_devices * device_service_unit
    dog_aud <- years * dog_teams * dog_unit
    edna_aud <- years * edna_catchments * edna_unit

    tibble(
      draw = seq_len(n), analysis_unit = z$analysis_unit,
      monitoring_years = years, active_blocks = blocks, survey_rounds_per_year = rounds,
      monitoring_devices = n_devices,
      initial_design_aud = initial_design,
      survey_aud = survey_aud,
      coordination_data_aud = coordination_aud,
      device_capital_aud = device_capital_aud,
      device_recurrent_aud = device_recurrent_aud,
      detector_dog_aud = dog_aud,
      edna_aud = edna_aud,
      monitoring_fixed_aud = initial_design_aud + survey_aud + coordination_data_aud +
        device_capital_aud + device_recurrent_aud + detector_dog_aud + edna_aud
    )
  })
}

summarise_cost_draws <- function(x, value) {
  value <- rlang::ensym(value)
  x %>%
    group_by(analysis_unit) %>%
    summarise(
      low = quantile(!!value, 0.05, na.rm = TRUE),
      median = median(!!value, na.rm = TRUE),
      mean = mean(!!value, na.rm = TRUE),
      high = quantile(!!value, 0.95, na.rm = TRUE),
      .groups = "drop"
    )
}

# ---- Integration with scenario inputs ----------------------------------------

update_scenario_inputs <- function(scenario_inputs,
                                   mobilisation_draws,
                                   monitoring_draws,
                                   draw_id) {
  mob <- mobilisation_draws %>%
    filter(draw == draw_id) %>%
    select(analysis_unit, mobilisation_fixed_aud)
  mon <- monitoring_draws %>%
    filter(draw == draw_id) %>%
    select(analysis_unit, monitoring_fixed_aud)

  scenario_inputs %>%
    select(-any_of(c("mobilisation_fixed_aud", "monitoring_fixed_aud"))) %>%
    left_join(mob, by = "analysis_unit") %>%
    left_join(mon, by = "analysis_unit")
}

# ---- Example pipeline run -----------------------------------------------------

run_fixed_cost_priors <- function(n = 10000, seed = 20261118,
                                  output_dir = "outputs") {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  mob <- draw_mobilisation(n = n, seed = seed)
  mon <- draw_monitoring(n = n, seed = seed + 1L)

  mob_summary <- summarise_cost_draws(mob, mobilisation_fixed_aud)
  mon_summary <- summarise_cost_draws(mon, monitoring_fixed_aud)
  combined_summary <- full_join(
    rename(mob_summary, mob_p05 = low, mob_median = median,
           mob_mean = mean, mob_p95 = high),
    rename(mon_summary, monitoring_p05 = low, monitoring_median = median,
           monitoring_mean = mean, monitoring_p95 = high),
    by = "analysis_unit"
  )

  write_csv(mobilisation_unit_priors, file.path(output_dir, "mobilisation_unit_priors.csv"))
  write_csv(monitoring_unit_priors, file.path(output_dir, "monitoring_unit_priors.csv"))
  write_csv(mobilisation_quantity_priors, file.path(output_dir, "mobilisation_quantity_priors.csv"))
  write_csv(monitoring_quantity_priors, file.path(output_dir, "monitoring_quantity_priors.csv"))
  write_csv(combined_summary, file.path(output_dir, "fixed_cost_prior_summary.csv"))

  invisible(list(
    mobilisation_draws = mob,
    monitoring_draws = mon,
    summary = combined_summary
  ))
}

# Uncomment for a standalone run:
# fixed_cost_results <- run_fixed_cost_priors(n = 10000, seed = 20261118)
