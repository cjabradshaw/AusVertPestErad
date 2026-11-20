# AusVertPestErad fixed-cost prior module

`mobilisation_monitoring_priors.R` replaces unsupported species-level fixed values with component-based triangular priors in 2026 AUD.

## Run

```r
source("mobilisation_monitoring_priors.R")
fixed_cost_results <- run_fixed_cost_priors(n = 10000, seed = 20261118)
```

## Integrate with an existing Monte Carlo draw

```r
scenario_inputs <- readr::read_csv("scenario_inputs_used.csv")

mob <- draw_mobilisation(n = 10000, seed = 20261118)
mon <- draw_monitoring(n = 10000, seed = 20261119)

inputs_draw_1 <- update_scenario_inputs(
  scenario_inputs,
  mobilisation_draws = mob,
  monitoring_draws = mon,
  draw_id = 1
)
```

## Accounting boundary

Monitoring covers baseline and repeated monitoring during active control. It excludes residual surveillance and formal proof of freedom, which should remain in `surveillance_fixed_aud` and `verification_fixed_aud`.

## Important modelling note

Shared regional hubs, equipment, data systems and campaigns should be charged once in a multi-species programme. The current module calculates taxon-specific standalone programmes. Add a programme-level sharing layer before summing costs across species.
