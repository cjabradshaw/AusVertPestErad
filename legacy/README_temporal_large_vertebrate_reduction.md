# Stand-alone temporal reduction screen for ungulates

This local-only analysis applies species-specific triangular recruitment priors
to deer, buffalo, horses, donkeys, camels, and goats. It reads authoritative
area and density inputs from `data/output/scenario_inputs_used.csv`.

The model uses species-specific annual-removal priors in
`data/input/temporal_large_vertebrate_removal_priors.csv`, including the
suggested reference populations supplied for each taxon. Each absolute
low/mode/high harvest prior is divided by its suggested reference population
to form an annual cull-rate prior, which is then applied to each simulated
national N0. These are screening removal-capacity priors, not operational
forecasts. Horizon costs use each species' existing non-temporal cost draws
and are conditional on delivering the required removals.

Run:

```sh
Rscript scripts/temporal_large_vertebrate_reduction.R \
  --scenarios-used=data/output/scenario_inputs_used.csv \
  --scale-factors=1,2,5,10,25,50,100 \
  --targets=0.05,0.01,0.001,0.0001,0.00001 \
  --horizons=5,10,20,30,40,50 \
  --output=data/output/temporal_ungulate_reduction
```

Outputs include target attainment fractions and conditional time quantiles,
plus required annual removals and cull rates for the 0.001N0 target. The
`temporal_large_vertebrate_horizon_costs.csv` output includes mobilisation,
annualised monitoring, fixed surveillance/verification, and variable removal
costs. Monitoring is annualised over six years, matching the deer screen.
Change this assumption with `--baseline-monitoring-years`.
These results are screening calculations and should not be interpreted as
species-specific operational forecasts.
