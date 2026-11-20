# Copilot instructions

## Project purpose

This repository develops a demonstrative, order-of-magnitude analysis of the cost and tractability of continent-wide eradication of Australia's main vertebrate pest animals: goats, donkeys, camels, pigs, deer, horses, buffalo, banteng, cats, foxes, rabbits, and cane toads. It is not a predictive estimate of actual eradication budgets. Treat continent-wide eradication as the comparison target even where scenarios show it to be intractable.

## Repository layout

- Store project data in `data/`.
- Store R analysis and utility scripts in `scripts/`; all analysis is performed in R.
- Store downloaded source files locally; retrieve externally available inputs through public APIs in R rather than an MCP server.

## Running the pipeline

- Run a populated scenario file with `Rscript scripts/run_pipeline.R --input=data/input/scenarios.csv --output=data/output`.
- Download post-2000 ALA occurrence records after setting a registered email: `ALA_EMAIL=you@example.org Rscript scripts/download_ala_records.R`.
- Calculate shared 20 km occupied-cell areas and allometric population scenarios with `Rscript scripts/calculate_ala_distribution_density.R`.

## Analytical pipeline

1. Estimate each species' spatial distribution from Atlas of Living Australia records and national occurrence maps, using a documented common spatial support.
2. Derive national abundance scenarios from occupied area and equilibrium-density assumptions. Follow the relevant approach in `cjabradshaw/deermacropodBiomass`: where direct range-wide surveys are unavailable, combine occurrence-cell area with an allometric density estimate and explicit lower and upper density multipliers.
3. Propagate uncertainty from occurrence area, density, and other model inputs through national population estimates. Label scenario bounds as screening estimates, not survey confidence intervals.
4. Model costs separately for mobilisation and fixed costs, operational effort (helicopter, vehicle, and labour hours), consumables or processing costs per removal (ammunition, bait, traps, carcasses), monitoring, and post-removal surveillance and verification.
5. Apply plausible density-dependent functional responses so the cost per animal removed increases as density declines. Keep functional-response assumptions explicit and species-specific where evidence supports this.
6. Produce comparative outputs that rank species by plausible cost structure, implementation tractability, and eradication timeframe.

## Modelling conventions

- Preserve the distinction between reported evidence and assumed parameters. Record each parameter's units, source, applicable species and geography, and whether it is reported or assumed.
- Keep spatial, abundance, cost, and functional-response assumptions as separate inputs so uncertainty scenarios can be recomputed without altering source data.
- For distribution proxies based on occurrence records, document record filters, grid resolution, range-construction method, and any uniform-density assumption.
- Treat the PestSmart/Legge national feral-cat density figure as a non-georeferenced reference map; do not convert it to occupied cells or use it to replace a spatially explicit range input without an appropriate georeferenced source.
- Register external distribution, control, and surveillance evidence in `data/input/source_register.csv`, including its intended pipeline role and whether it has been directly integrated or retained for validation.
- Keep time-stamped published area, density, and population estimates in `data/input/reference_benchmarks.csv`; compare them with current scenarios only after documenting differences in year and spatial support.
- Apply `data/input/authoritative_distribution_scenarios.csv` to pigs, deer, cats, and rabbits before cost simulation. Pig footprint values come from the ABARES/CSIRO 2024 relative-intensity raster and must not be interpreted as absolute pig abundance; retain density inputs as separate assumptions.
- Apply the DCCEEW 2026 European-rabbit MaxEnt-threshold probable-extent polygon to rabbit distribution and cost scenarios. Never use the accompanying rabbit model-extent layer as a distribution, because it identifies only the model-fitting domain.
- Enforce `data/input/control_method_constraints.csv`: helicopter costs and hours must be zero for cats, foxes, rabbits, and cane toads.
