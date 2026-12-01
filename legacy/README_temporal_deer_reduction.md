# Stand-alone temporal deer reduction screen

This local analysis is independent of the general eradication cost pipeline.
It does not modify `scripts/run_pipeline.R` or its outputs. It reads the
authoritative deer row written by the cost pipeline to
`data/output/scenario_inputs_used.csv`.

Run:

```sh
Rscript scripts/temporal_deer_reduction.R \
  --scenarios-used=data/output/scenario_inputs_used.csv \
  --scale-factors=1,2,5,10,25,50,100 \
  --targets=0.05,0.01,0.001,0.0001,0.00001 \
  --horizons=5,10,20,30,40,50 \
  --output=data/output/temporal_deer_reduction
```

The model samples deer area and density from the authoritative deer scenario
written by the cost pipeline, then samples annual removals from the local prior in
`data/input/deer_temporal_removal_priors.csv`. The prior uses approximately
35,000 South Australian deer removed from the beginning of 2022 to late 2026,
mainly fallow deer, giving a mode of about 7,143 removals per year. The
annual removal prior is divided by the approximately 40,000-deer South
Australian 2022 pre-culling reference population to produce a proportional
annual cull-rate prior. That rate is then applied to each simulated national
N0; the South Australian population is not substituted for the national
starting population.

The older `data/input/scenarios.csv` file is not compatible with the cost
cross-check because it contains pre-authoritative deer area and density
assumptions. The script rejects that file when supplied through `--scenarios`.

Each draw samples an annual recruitment rate from the triangular prior
`(0.08, 0.17, 0.30)`. Recruitment occurs before annual removals. Immigration,
deer-farm escapees, and operational fatigue are ignored. Detection is
represented through the existing density-dependent effort interpretation; no
additional detectability term is applied.

`coordination_scale_factor` multiplies the sampled annual removal capacity and
is intended to represent larger, coordinated cross-jurisdictional programmes.
The output reports the fraction of draws reaching each target and P05, median,
and P95 years conditional on draws that reach it. Unreached draws are reported
as `Inf`.

For the default 0.001N0 target, `deer_temporal_required_rates.csv` reports the
annual removals and annual removal rate as a percentage of national N0 needed
to reach the target within each requested horizon. The P90 columns provide a
screening rate for which approximately 90% of draws meet the horizon under the
sampled population and recruitment uncertainty. Horizons can be changed with
`--horizons` and the target can be changed with `--rate-target`.

Outputs:

- `deer_temporal_reduction_summary.csv`
- `deer_temporal_required_rates.csv`
- `deer_temporal_horizon_costs.csv`
- `deer_temporal_reduction_inputs_used.csv`

The horizon-cost screen uses the existing deer `simulation_draws.csv` as its
variable-cost basis. Mobilisation and surveillance/verification are treated
as one-off costs. The existing monitoring total is annualised over six years
by default and multiplied by the requested horizon; change this with
`--baseline-monitoring-years`. Horizon costs also include the additional
recruitment-driven removals needed to reach the target. These are transparent
screening assumptions, not a revised official cost estimate.

This is a screening calculation, not a forecast of an eradication programme.
