# Australian vertebrate pest eradication scenarios

Implements a demonstrative R pipeline for comparing the order of magnitude, uncertainty, and likely tractability of continent-wide eradication scenarios for Australia's major vertebrate pest animals:

- goats, donkeys, camels, pigs, deer, horses, buffalo, banteng, cats, foxes, rabbits, and cane toads;
- spatial occurrence and occupied area;
- abundance and density scenarios;
- control-cost scenarios with costs increasing as density declines

Outputs are screening scenarios, not predictive eradication budgets or survey-derived national population estimates.

## Requirements

Run commands from the repository root with R 4.6 or later. The spatial workflow requires `terra` and `rnaturalearth`; ALA downloads also require `galah`.

```r
install.packages(c("terra", "rnaturalearth", "galah"))
```

## Version-control and large-data policy

The repository is designed to version the R code, lightweight scenario tables,
provenance registers, and retrieval instructions rather than large downloaded
data products. `.gitignore` excludes the requested `/plots/`, `/data/outputs/`,
`/refs/`, and `/archive/` paths, as well as the active generated
`/data/output/`, downloaded `/data/raw/`, and local
`/data/input/rabbit_DB/` directories. The excluded local analysis data are
available from the author upon request.

Do not commit the large source files simply to make a local checkout
self-contained. Keep the source URLs and interpretation notes in
`data/input/source_register.csv` and
`data/input/national_distribution_source_audit.csv`, and regenerate local
copies as follows:

| local data | preferred source or regeneration method |
| --- | --- |
| `data/raw/ala/` | `ALA_EMAIL=you@example.org Rscript scripts/download_ala_records.R` |
| `data/raw/national_distribution/rabbit_2026_probable_extent.geojson` | `Rscript scripts/download_rabbit_probable_extent.R`; source is the DCCEEW ArcGIS feature service |
| `data/input/rabbit_DB/` | Australian National Rabbit Database supplementary files; source and interpretation are recorded in `data/input/source_register.csv` |
| ABARES/CSIRO pig raster | Source URL and local path are recorded in `data/input/source_register.csv` and `data/input/national_distribution_source_audit.csv` |
| ABARES deer raster | Source URL and local path are recorded in `data/input/source_register.csv` and `data/input/national_distribution_source_audit.csv` |
| State of the Environment camel raster | Source URL and historical-validation status are recorded in the same registers |

For reproducibility, a local data bundle may be compressed as a `.zip` or
`.tar.gz` outside the repository, but compression does not solve GitHub's
large-file limits or preserve provenance by itself. Git LFS is appropriate only
if a versioned binary asset must be distributed with the repository; for these
regenerable public inputs, ignoring the files and documenting their sources is
the preferred approach.

## Pipeline

### 1. Download local ALA occurrence records

`scripts/download_ala_records.R` queries post-2000 ALA observations for the taxa in `data/input/ala_taxa.csv`. ALA requires a registered email address.

```sh
ALA_EMAIL=you@example.org Rscript scripts/download_ala_records.R
```

Downloaded records are written to `data/raw/ala/`, with `download_status.csv` recording successful, existing, and failed taxa. The script is resumable: existing taxon files are not downloaded again.

Download the rabbit distribution layer used for the authoritative rabbit area:

```sh
Rscript scripts/download_rabbit_probable_extent.R
```

This writes the DCCEEW probable-extent GeoJSON to
`data/raw/national_distribution/rabbit_2026_probable_extent.geojson`. The
model-extent layer is deliberately not used as a distribution.

### 2. Derive occupied area and population scenarios

`scripts/calculate_ala_distribution_density.R` projects occurrence records to the Australian Albers equal-area CRS (EPSG:3577), assigns them to a common 20-km grid, and uses union of occupied cells for each analysis unit; a taxon must occupy at least 5 cells; no record-count threshold applied.

```sh
Rscript scripts/calculate_ala_distribution_density.R \
  --output=data/output/ala_distribution_density
```

Script reads:

| input | purpose |
| --- | --- |
| `data/input/ala_taxa.csv` | taxa and their analysis units; deer aggregated from 6 taxa |
| `data/raw/ala/` | locally stored ALA occurrence records |
| `data/input/density_parameters.csv` | allometric or direct density scenarios |
| `data/input/source_register.csv` | external evidence, intended role, & integration status |
| `data/input/reference_benchmarks.csv` | time-stamped published values kept separate from current scenarios |

Writes:

| output | contents |
| --- | --- |
| `taxon_distribution_summary.csv` | ALA records, occupied cells, & occupied area per taxon |
| `analysis_unit_distribution_summary.csv` | unioned occupied-cell area per analysis unit |
| `taxon_density_population_scenarios.csv` | taxon-level density & population low/mode/high scenarios |
| `analysis_unit_density_population_scenarios.csv` | aggregated scenarios, including deer |
| `taxon_occupied_cells.csv` | shared-grid occupied cell IDs for spatial follow-up |
| `source_register_used.csv` | evidence used or retained for validation |
| `reference_benchmarks_used.csv` | historical & regional benchmarks; not merged into current estimates |

### Density methods

`density_parameters.csv` declares provenance and density inputs for every taxon. The pipeline uses the explicit `direct_density_*_per_km2` fields as the authoritative low/mode/high values:

- `direct_density` applies the explicit density fields directly; cats use national bush range of 0.20–0.70 cats km⁻²; foxes use semi-arid range of 0.05–0.75 foxes km⁻²; rabbits use the local Australian National Rabbit Database spotlight observations; cane toads use 1,000–300,000 toads km⁻², converted from supplied terrestrial density envelope

The legacy allometric columns are retained for provenance but are not used by the current population or cost calculations.

The `adult_mass_kg` and `adult_mass_se_kg` fields contain the supplied
analysis-unit adult-mass means and standard errors. For each Monte Carlo draw,
the pipeline converts these to lognormal parameters and samples a strictly
positive adult mass. The deer mean and standard error are applied to each
configured deer taxon. Sampled masses are recorded in `simulation_draws.csv`
and the derived priors in `adult_mass_priors_used.csv`. Mass draws are
currently reported for uncertainty and provenance; they do not override the
direct-density fields used by the current population calculation.

For rabbits, run `scripts/update_rabbit_database_density.R` before the distribution-density calculation. The script converts `RabbitsPerKm` using the recorded transect width, reduces repeated observations to a median per 10-km grid cell, and writes the 10th, 50th, and 90th percentiles as screening low/mode/high density scenarios. The database is a historical, spatially biased monitoring compilation, so these are not survey confidence intervals or a nationally representative abundance estimate. The DCCEEW 2026 probable-extent polygon remains the separate area input.

Published values from a different year, region, habitat, or spatial support retained in `reference_benchmarks.csv` for comparison; must not be combined with ALA occupied-cell areas without reconciling differences

### 3. Create distribution maps

`scripts/create_distribution_maps.R` creates one PNG map per taxon from the local ALA records. Each map shows occurrence records, the same occupied 20-km cells used by the abundance calculation, and an Australia outline. Deer maps overlay the combined ABARES 2026 verified and modelled occurrence raster; the rabbit map uses the union of the DCCEEW 2026 probable-extent polygon and land-clipped ALA occupied cells, including Tasmania. The pig map includes the official ABARES 2024 national relative-abundance map as a reference panel. Cats use a national landmass proxy supported by land-clipped ALA records, including Tasmania; the PestSmart national average-dry and wet-condition density model (Legge *et al.* 2017) remains a non-georeferenced reference panel.

```sh
Rscript scripts/create_distribution_maps.R \
  --output=data/output/distribution_maps
```

Set `--show-points=false` to omit the record layer. In interactive RStudio sessions, maps are also drawn in the Plots pane by default; use `--display=false` to suppress this, or `--display=true` to request plotting on another interactive device. `map_index.csv` records the generated map path, record count, and occupied-cell count for every taxon.

For GIS-ready post-hoc mapping, run:

```sh
Rscript scripts/export_distribution_layers.R \
  --output=data/output/spatial_layers
```

This writes taxon-specific GeoTIFF and GeoPackage layers plus
`spatial_layer_index.csv`. General taxa use ALA records assigned to the
common 20-km Australian Albers grid; pigs use lower-CI, median, and upper-CI
ABARES/CSIRO relative-intensity footprints; deer use the combined ABARES
verified/modelled occurrence layer; rabbits use the DCCEEW probable-extent
polygon unioned with land-clipped ALA occupied cells; and cats use the
Australian landmass supported by land-clipped ALA records as a documented
spatial proxy for the non-georeferenced national cat estimate. Both include
Tasmania. Separate `cats_ala_occupied_cells` and
`rabbits_ala_occupied_cells` layers are exported so the ALA contribution
remains visible even where it is contained within the broader national
footprint.
Pig layers are relative-intensity footprints, not absolute abundance surfaces.
The combined deer layer is shared across configured deer taxa because the
source is not species-specific.

### 4. Simulate eradication costs

`scripts/run_pipeline.R` runs the triangular Monte Carlo cost simulation from
`data/input/scenarios.csv`. It uses the explicit direct-density fields in
`density_parameters.csv` and aggregates taxon values to analysis units,
including the six configured deer taxa. It then applies the authoritative
area scenarios in `data/input/authoritative_distribution_scenarios.csv` for
pigs, deer, cats, and rabbits. The cat simulation therefore uses the national
7.692-million-km² area scenario; the rabbit simulation uses the updated
7.420-million-km² DCCEEW-plus-ALA union area. The spatial cat proxy exported
for mapping is not read by the cost runner. Pig areas are relative-intensity footprints, not
absolute abundance estimates. Rabbit area uses the DCCEEW MaxEnt-threshold probable extent unioned with
land-clipped ALA cells; the model-extent layer is excluded.
The runner enforces `data/input/control_method_constraints.csv`; helicopter
costs and hours remain zero for cats, foxes, rabbits, and cane toads.

For functional responses, missing scale or shape values are filled independently with the mean of the available large-vertebrate estimates. This fallback applies only to goats, donkeys, camels, pigs, deer, horses, buffalo, and banteng; cats, foxes, rabbits, and cane toads are excluded and retain their own required parameters.

Monte Carlo uncertainty for pigs, deer, and goats is specified in `data/input/functional_response_priors.csv`. Each draw samples scale and shape independently from their bounded triangular priors; other taxa retain their scenario point values. The sampled parameters are written to `simulation_draws.csv`, while the applied prior table is written to `functional_response_priors_used.csv`.

Helicopter rates are configuration-level 2026-AUD triangular priors in `data/input/helicopter_configurations.csv`; taxa are mapped to configurations in `data/input/helicopter_taxon_configurations.csv`. The simulation samples one hourly rate per draw from the mapped configuration. The legacy species-level hourly fields in `scenarios.csv` are overwritten by the mapped configuration mode and are retained only for backwards-compatible schema support.

Helicopter hours per animal use the analysis-unit triangular priors in `data/input/helicopter_effort_priors.csv` and are sampled independently per draw. The sampled effort is recorded in `simulation_draws.csv`; the applied prior table is written to `helicopter_effort_priors_used.csv`.

Vehicle hours, labour hours, consumables, and processing costs use analysis-unit triangular priors in `data/input/operational_cost_priors.csv`. Vehicle and labour hourly rates use shared triangular priors in `data/input/operational_rate_priors.csv`. All six operational variables are sampled independently per draw and recorded in `simulation_draws.csv`; the applied prior tables are written to `operational_cost_priors_used.csv` and `operational_rate_priors_used.csv`.

The active Monte Carlo mobilisation and monitoring totals are drawn from the detailed component-based module in `data/input/mobilisation_monitoring_priors.R`, documented in `data/input/README_fixed_cost_priors.md`. Its taxon-specific standalone programme draws include mobilisation setup, hubs, campaigns, specialist systems, monitoring design, surveys, coordination, data/reporting, devices, detector dogs, and eDNA where applicable. These totals are recorded in `simulation_draws.csv`. Monitoring excludes residual surveillance and proof-of-freedom verification, which remain separate cost components.

`data/input/national_distribution_source_audit.csv` records the national distribution-layer audit. Pig and deer have current authoritative geospatial products; camel has an older georeferenced State of the Environment density layer used for historical validation. The pipeline does not substitute historical, regional, or non-equivalent products for current scenario areas.

The camel map additionally overlays the locally stored 2016 State of the Environment 2008 camel-density raster. This is a georeferenced historical validation layer derived from kriged aerial-survey densities, not a current post-management distribution, so it does not replace the current camel scenario area.

`data/input/cost_validation_benchmarks.csv` holds programme benchmarks that validate cost structure without becoming national parameter values. The Kangaroo Island pig programme benchmark is written to `cost_validation_benchmark_comparison.csv` on every run. Its implied cost per pig reflects a small-island eradication and proof-of-freedom programme, and must not be used as a continent-wide unit cost.

```sh
Rscript scripts/run_pipeline.R \
  --input=data/input/scenarios.csv \
  --output=data/output \
  --draws=10000 \
  --stages=20 \
  --seed=20261115
```

To apply one residual target fraction to every taxon without creating a
separate scenario file, add for example:

```sh
Rscript scripts/run_pipeline.R \
  --input=data/input/scenarios.csv \
  --target-residual-fraction=0.0001 \
  --output=data/output/target_0001
```

`--target-fraction` is accepted as an alias. The value must be finite and
between 0 (inclusive) and 1 (exclusive), and the applied value is recorded in
`scenario_inputs_used.csv`.

`total_cost_summary.csv` reports the aggregate cost across all taxa by
Monte Carlo draw. Use its median, P05, and P95 columns for total-cost plots;
do not interpret the sums of the per-taxon quantiles in
`scenario_summary.csv` as aggregate quantiles.

Each scenario specifies low, mode, and high occupied area and density,
surveillance and verification costs, legacy operational fields retained for
schema compatibility, and functional-response parameters. Active operational,
helicopter, mobilisation, and monitoring uncertainty is sampled from the
dedicated prior tables and fixed-cost module. At each removal stage,
cost per animal rises as the remaining fraction declines.

Cost outputs are:

- `simulation_draws.csv`: all simulated abundance and cost draws;
- `scenario_summary.csv`: 5th percentile, median, and 95th percentile summaries;
- `scenario_inputs_used.csv`: scenario values after authoritative area and method mappings;
- `density_parameters_used.csv`, `functional_response_priors_used.csv`,
  `helicopter_configurations_used.csv`, `helicopter_taxon_configurations_used.csv`,
  `helicopter_effort_priors_used.csv`: applied ecological and helicopter inputs;
- `adult_mass_priors_used.csv`: lognormal adult-mass prior parameters used for
  positive mass draws;
- `operational_cost_priors_used.csv`, `operational_rate_priors_used.csv`: applied operational priors;
- `authoritative_distribution_scenarios_used.csv`,
  `control_method_constraints_used.csv`, and
  `cost_validation_benchmark_comparison.csv`: applied distribution, control,
  and validation inputs.

Mobilisation and monitoring draws come from
`data/input/mobilisation_monitoring_priors.R`; they are taxon-specific
standalone programme estimates and do not yet share infrastructure across
species. Monitoring excludes residual surveillance and proof-of-freedom
verification, which remain separate scenario costs.

## Evidence and implementation constraints

`data/input/source_register.csv` records supplied source material & its role; e.g.,

- ALA records for the shared spatial support;
- regional aerial surveys & historical national estimates for abundance validation;
- direct density studies for cats, foxes, & cane toads;
- survey & surveillance methods for monitoring costs & verification;
- management, genetic, disease, & conservation constraints for programme design

Current implementation deliberately keeps following distinctions:

- ALA occupied cells are occurrence proxies, not surveyed range boundaries
- direct density estimates applied only to habitat or scope supported by their source
- rabbit density now uses the local Australian National Rabbit Database screening quantiles; the database-derived values remain subject to spatial bias, historical coverage, and transect-width assumptions
- banteng removal scenarios require separate conservation, genetic-management, & repatriation pathway; cannot be evaluated solely by eradication cost
- disease-model culling rates for buffalo not generic eradication efficacy estimates

Use source register, density parameter notes, and benchmark interpretation fields when updating assumptions. Preserve units, source, geography, time period, & whether a value is reported or assumed.
