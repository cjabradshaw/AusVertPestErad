# Australian vertebrate pest eradication cost scenarios
<img align="right" src="www/vertpestcosticontransp.png" alt="vertebrate pests icon" width="230" style="margin-top: 20px">
<a href="https://doi.org/10.5281/zenodo.24882966"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.24882966.svg" alt="DOI"></a>

Professor <a href="https://globalecologyflinders.com/people/#CJAB">Corey J. A. Bradshaw</a></br>
<a href="https://globalecologyflinders.com">Global Ecology</a> | <em>Partuyarta Ngadluku Wardli Kuu</em></br>
<a href="https://flinders.edu.au">Flinders University</a></br>

Implements a R pipeline for comparing the order of magnitude costs, uncertainty, and likely tractability of continent-wide eradication scenarios for Australia's major vertebrate pest animals:

- goats, donkeys, camels, pigs, deer, horses, buffalo, banteng, cats, foxes, rabbits, and cane toads;
- spatial occurrence and occupied area;
- abundance and density scenarios;
- control-cost scenarios with costs increasing as density declines

Outputs are screening scenarios, not predictive eradication budgets or survey-derived national population estimates.

## accompanying paper
Bradshaw, CJA, J Gough, S Farquhar, C Booth, B Page. Continental-scale management framework for estimating costs and tractability of widespread invasive-vertebrate removal. In preparation.

## requirements

Run commands from repository root with R 4.6 or later. Spatial workflow requires `terra` and `rnaturalearth`; <a href="http://ala.org.au">Atlas of Living Australia</a> (ALA) downloads also require `galah`.

```r
install.packages(c("terra", "rnaturalearth", "galah"))
```

## version-control and large-data policy

Repository designed to version the R code, lightweight scenario tables, provenance registers, and retrieval instructions rather than large downloaded data products. `.gitignore` excludes `/plots/`, `/data/outputs/`, `/refs/`, and `/archive/` paths, as well as active generated `/data/output/`, downloaded `/data/raw/`, and local `/data/input/rabbit_DB/` directories. Excluded local analysis data
available from author upon request.

Do not commit large source files to make a local checkout self-contained. Keep source URLs and interpretation notes in `data/input/source_register.csv` and `data/input/national_distribution_source_audit.csv`, and regenerate local
copies as follows:

| local data | preferred source or regeneration method |
| --- | --- |
| `data/raw/ala/` | `ALA_EMAIL=you@example.org Rscript scripts/download_ala_records.R` |
| `data/raw/national_distribution/rabbit_2026_probable_extent.geojson` | `Rscript scripts/download_rabbit_probable_extent.R`; source is  <a href="https://www.dcceew.gov.au">DCCEEW</a> <a href="https://www.dcceew.gov.au/environment/environment-information-australia/discover-datasets/web-services">ArcGIS feature service</a> |
| `data/input/rabbit_DB/` | <a href="http://doi.org/10.1002/ecy.2750">Australian National Rabbit Database</a> supplementary files; source and interpretation recorded in `data/input/source_register.csv` |
| <a href="https://www.agriculture.gov.au/abares">ABARES</a>/<a href="http://csiro.au">CSIRO</a> pig raster | source URL and local path recorded in `data/input/source_register.csv` and `data/input/national_distribution_source_audit.csv` |
| <a href="https://www.agriculture.gov.au/abares">ABARES</a> deer raster | source URL and local path recorded in `data/input/source_register.csv` and `data/input/national_distribution_source_audit.csv` |
| State of the Environment camel raster | source URL and historical-validation status recorded in same registers |

## pipeline

### 1. download local <a href="http://ala.org.au">Atlas of Living Australia</a> (ALA) occurrence records

`scripts/download_ala_records.R` queries post-2000 <a href="http://ala.org.au">ALA</a> observations for taxa in `data/input/ala_taxa.csv`. <a href="http://ala.org.au">ALA</a> requires registered email address.

```sh
ALA_EMAIL=you@example.org Rscript scripts/download_ala_records.R
```

Downloaded records written to `data/raw/ala/`, with `download_status.csv` recording successful, existing, and failed taxa. Script is resumable: existing taxon files not downloaded again.

Download rabbit distribution layer used for authoritative rabbit area:

```sh
Rscript scripts/download_rabbit_probable_extent.R
```

This writes <a href="https://www.dcceew.gov.au">DCCEEW</a> probable-extent GeoJSON to `data/raw/national_distribution/rabbit_2026_probable_extent.geojson`. Model-extent layer deliberately not used as a distribution.

### 2. derive occupied area and population scenarios

`scripts/calculate_ala_distribution_density.R` projects occurrence records to Australian Albers equal-area CRS (EPSG:3577), assigns them to common 20-km grid, and uses union of occupied cells for each analysis unit; a taxon must occupy ≥ 5 cells; no record-count threshold applied.

```sh
Rscript scripts/calculate_ala_distribution_density.R \
  --output=data/output/ala_distribution_density
```

script reads:

| input | purpose |
| --- | --- |
| `data/input/ala_taxa.csv` | taxa and their analysis units; deer aggregated from 6 taxa |
| `data/raw/ala/` | locally stored <a href="http://ala.org.au">ALA</a> occurrence records |
| `data/input/density_parameters.csv` | allometric or direct density scenarios |
| `data/input/source_register.csv` | external evidence, intended role, & integration status |
| `data/input/reference_benchmarks.csv` | time-stamped published values kept separate from current scenarios |

writes:

| output | contents |
| --- | --- |
| `taxon_distribution_summary.csv` | <a href="http://ala.org.au">ALA</a> records, occupied cells, & occupied area per taxon |
| `analysis_unit_distribution_summary.csv` | unioned occupied-cell area per analysis unit |
| `taxon_density_population_scenarios.csv` | taxon-level density & population low/mode/high scenarios |
| `analysis_unit_density_population_scenarios.csv` | aggregated scenarios, including deer |
| `taxon_occupied_cells.csv` | shared-grid occupied cell IDs for spatial follow-up |
| `source_register_used.csv` | evidence used or retained for validation |
| `reference_benchmarks_used.csv` | historical & regional benchmarks; not merged into current estimates |

### density methods

`density_parameters.csv` declares provenance and density inputs for every taxon. Pipeline uses explicit `direct_density_*_per_km2` fields as authoritative low/mode/high values:

- `direct_density` applies explicit density fields directly; cats use national bush range of 0.20–0.70 cats km⁻²; foxes use semi-arid range of 0.05–0.75 foxes km⁻²; rabbits use local <a href="http://doi.org/10.1002/ecy.2750">Australian National Rabbit Database</a> spotlight observations; cane toads use 1,000–300,000 toads km⁻², converted from terrestrial density envelope

Legacy allometric columns retained for provenance but not used for current population or cost calculations.

`adult_mass_kg` and `adult_mass_se_kg` fields contain supplied analysis-unit adult-mass means and standard errors. For each Monte Carlo draw, pipeline converts these to lognormal parameters and samples a strictly positive adult mass. Deer mean and standard error applied to each configured deer taxon. Sampled masses recorded in `simulation_draws.csv` and derived priors in `adult_mass_priors_used.csv`. Mass draws currently reported for uncertainty and provenance; they do not override  direct-density fields used by current population calculation.

For rabbits, run `scripts/update_rabbit_database_density.R` before distribution-density calculation. Script converts `RabbitsPerKm` using recorded transect width, reduces repeated observations to a median per 10-km grid cell, and writes 10<sup>th</sup>, 50<sup>th</sup>, and 90<sup>th</sup> percentiles as screening low/mode/high density scenarios. Database is a historical, spatially biased monitoring compilation, so these are not survey confidence intervals or a nationally representative abundance estimate. <a href="https://www.dcceew.gov.au">DCCEEW</a> 2026 probable-extent polygon remains separate area input.

Published values from a different year, region, habitat, or spatial support retained in `reference_benchmarks.csv` for comparison; must not be combined with <a href="http://ala.org.au">ALA</a> occupied-cell areas without reconciling differences

### 3. create distribution maps

`scripts/create_distribution_maps.R` creates 1 PNG map per taxon from local <a href="http://ala.org.au">ALA</a> records. Each map shows occurrence records, same occupied 20-km cells used by abundance calculation, and Australia outline. Deer maps overlay combined <a href="https://www.agriculture.gov.au/"></a> 2026 verified and modelled occurrence raster; rabbit map uses union of <a href="https://www.dcceew.gov.au">DCCEEW</a> 2026 probable-extent polygon and land-clipped <a href="http://ala.org.au">ALA</a> occupied cells, including Tasmania. Pig map includes official <a href="https://www.agriculture.gov.au/"></a> 2024 national relative-abundance map as a reference panel. Cats use a national landmass proxy supported by land-clipped <a href="http://ala.org.au">ALA</a> records, including Tasmania; <a href="https://pestsmart.org.au">PestSmart</a> national average-dry and wet-condition density model (<a href="http://doi.org/10.1016/j.biocon.2016.11.032">Legge *et al.* 2017</a>) remains a non-georeferenced reference panel.

```sh
Rscript scripts/create_distribution_maps.R \
  --output=data/output/distribution_maps
```

Set `--show-points=false` to omit record layer. In interactive RStudio sessions, maps are also drawn in Plots pane by default; use `--display=false` to suppress this, or `--display=true` to request plotting on another interactive device. `map_index.csv` records generated map path, record count, and occupied-cell count for every taxon.

For GIS-ready post-hoc mapping, run:

```sh
Rscript scripts/export_distribution_layers.R \
  --output=data/output/spatial_layers
```

This writes taxon-specific GeoTIFF and GeoPackage layers plus `spatial_layer_index.csv`. General taxa use <a href="http://ala.org.au">ALA</a> records assigned to common 20-km Australian Albers grid; pigs use lower-CI, median, and upper-CI <a href="https://www.agriculture.gov.au/"></a>/<a href="http://csiro.au">CSIRO</a> relative-intensity footprints; deer use combined <a href="https://www.agriculture.gov.au/"></a> verified/modelled occurrence layer; rabbits use <a href="https://www.dcceew.gov.au">DCCEEW</a> probable-extent polygon unioned with land-clipped <a href="http://ala.org.au">ALA</a> occupied cells; and cats use Australian landmass supported by land-clipped <a href="http://ala.org.au">ALA</a> records as a documented spatial proxy for non-georeferenced national cat estimate. Both include Tasmania. Separate `cats_ala_occupied_cells` and `rabbits_ala_occupied_cells` layers exported so <a href="http://ala.org.au">ALA</a> contribution remains visible even where it is contained within broader national footprint. Pig layers are relative-intensity footprints, not absolute abundance surfaces. The 2026 integrated-modelling paper documents the same 25-km2 ABARES/CSIRO product and supports retaining it as the authoritative spatial input without treating intensity as absolute abundance. Combined deer layer shared across configured deer taxa because source is not species-specific.

### 4. simulate eradication costs

`scripts/run_pipeline.R` runs triangular Monte Carlo cost simulation from `data/input/scenarios.csv`. It uses explicit direct-density fields in `density_parameters.csv` and aggregates taxon values to analysis units, including 6 configured deer taxa. It then applies authoritative area scenarios in `data/input/authoritative_distribution_scenarios.csv` for pigs, deer, cats, and rabbits. Cat simulation therefore uses national 7.692-million-km² area scenario; rabbit simulation uses updated 7.420-million-km² <a href="https://www.dcceew.gov.au">DCCEEW</a>-plus-<a href="http://ala.org.au">ALA</a> union area. Spatial cat proxy exported for mapping not read by cost runner. Pig areas are relative-intensity footprints, not absolute abundance estimates. Rabbit area uses <a href="https://www.dcceew.gov.au">DCCEEW</a> MaxEnt-threshold probable extent unioned with land-clipped <a href="http://ala.org.au">ALA</a> cells; model-extent layer excluded. Runner enforces `data/input/control_method_constraints.csv`; helicopter costs and hours remain zero for cats, foxes, rabbits, and cane toads.

For functional responses, missing scale or shape values filled independently with mean of available large-vertebrate estimates. This fallback applies only to goats, donkeys, camels, pigs, deer, horses, buffalo, and banteng; cats, foxes, rabbits, and cane toads excluded and retain their own required parameters.

Monte Carlo uncertainty for pigs, deer, and goats specified in `data/input/functional_response_priors.csv`. Each draw samples scale and shape independently from their bounded triangular priors; other taxa retain their scenario point values. Sampled parameters written to `simulation_draws.csv`, and applied prior table written to `functional_response_priors_used.csv`.

Helicopter rates configuration-level 2026-AUD triangular priors in `data/input/helicopter_configurations.csv`; taxa mapped to configurations in `data/input/helicopter_taxon_configurations.csv`. Simulation samples 1 hourly rate per draw from mapped configuration. Legacy species-level hourly fields in `scenarios.csv` are overwritten by mapped configuration mode and retained only for backwards-compatible schema support.

Helicopter hours per animal use analysis-unit triangular priors in `data/input/helicopter_effort_priors.csv` and are sampled independently per draw. Sampled effort recorded in `simulation_draws.csv`; applied prior table written to `helicopter_effort_priors_used.csv`.

Vehicle hours, labour hours, consumables, and processing costs use analysis-unit triangular priors in `data/input/operational_cost_priors.csv`. Vehicle and labour hourly rates use shared triangular priors in `data/input/operational_rate_priors.csv`. All 6 operational variables sampled independently per draw and recorded in `simulation_draws.csv`; applied prior tables written to `operational_cost_priors_used.csv` and `operational_rate_priors_used.csv`.

Active Monte Carlo mobilisation and monitoring totals drawn from detailed component-based module in `data/input/mobilisation_monitoring_priors.R`, documented in `data/input/README_fixed_cost_priors.md`. Its taxon-specific standalone program draws include mobilisation setup, hubs, campaigns, specialist systems, monitoring design, surveys, coordination, data/reporting, devices, detector dogs, and eDNA where applicable. These totals are recorded in `simulation_draws.csv`. Monitoring excludes residual surveillance and proof-of-freedom verification, which remain separate cost components.

`data/input/national_distribution_source_audit.csv` records national distribution-layer audit. Pig and deer have current authoritative geospatial products; camel has an older georeferenced State of the Environment density layer used for historical validation. Pipeline does not substitute historical, regional, or non-equivalent products for current scenario areas.

Camel map additionally overlays locally stored 2016 State of the Environment 2008 camel-density raster. This is georeferenced historical validation layer derived from kriged aerial-survey densities, not a current post-management distribution, so it does not replace current camel scenario area.

`data/input/cost_validation_benchmarks.csv` holds program benchmarks that validate cost structure without becoming national parameter values. Kangaroo Island pig program benchmark written to `cost_validation_benchmark_comparison.csv` on every run. Its implied cost per pig reflects a small-island eradication and proof-of-freedom program, and must not be used as a continent-wide unit cost.

### Flinders Island pig sub-analysis

The standalone `scripts/flinders_island_pig_subanalysis.R` estimates a screening cost for eradicating an assumed 2,500–3,500 resident pigs from Flinders Island using three- and four-section west-east pig-proof fence layouts. It reuses pig operational and functional-response draws from the national cost pipeline, but anchors local mobilisation and monitoring to the Kangaroo Island programme benchmark after subtracting estimated pig-removal operations and proof-of-freedom costs. Fence capital and maintenance costs are added separately. Strzelecki National Park is modelled as the final section; the `fire_reduction` prior applies a 50–90% reduction in pigs remaining after a large fire, while `park_helicopter_hours_fraction_after_fire` represents improved thermal-aerial visibility.

```sh
Rscript scripts/flinders_island_pig_subanalysis.R
```

The national 5-km relative-intensity raster is reported in a separate audit output only. It is not converted into an absolute Flinders Island population because its metadata explicitly excludes local-scale control planning and states that intensity is relative rather than absolute. Screening assumptions are in `data/input/flinders_island_pig_subanalysis.csv`.

```sh
Rscript scripts/run_pipeline.R \
  --input=data/input/scenarios.csv \
  --output=data/output \
  --draws=10000 \
  --stages=20 \
  --seed=20261115
```

to apply one residual target fraction to every taxon without creating a separate scenario file, add for example:

```sh
Rscript scripts/run_pipeline.R \
  --input=data/input/scenarios.csv \
  --target-residual-fraction=0.0001 \
  --output=data/output/target_0001
```

`--target-fraction` is accepted as an alias. Value must be finite and between 0 (inclusive) and 1 (exclusive), and applied value is recorded in `scenario_inputs_used.csv`.

`total_cost_summary.csv` reports aggregate cost across all taxa by Monte Carlo draw. Use its median, P05, and P95 columns for total-cost plots; do not interpret sums of per-taxon quantiles in `scenario_summary.csv` as aggregate quantiles.

Each scenario specifies low, mode, and high occupied area and density, surveillance and verification costs, legacy operational fields retained for schema compatibility, and functional-response parameters. Active operational, helicopter, mobilisation, and monitoring uncertainty sampled from dedicated prior tables and fixed-cost module. At each removal stage, cost per animal rises as remaining fraction declines.

cost outputs:

- `simulation_draws.csv`: all simulated abundance and cost draws;
- `scenario_summary.csv`: 5<sup>th</sup> percentile, median, and 95<sup>th</sup> percentile summaries;
- `scenario_inputs_used.csv`: scenario values after authoritative area and method mappings;
- `density_parameters_used.csv`, `functional_response_priors_used.csv`,
  `helicopter_configurations_used.csv`, `helicopter_taxon_configurations_used.csv`,
  `helicopter_effort_priors_used.csv`: applied ecological and helicopter inputs;
- `adult_mass_priors_used.csv`: lognormal adult-mass prior parameters used for positive mass draws;
- `operational_cost_priors_used.csv`, `operational_rate_priors_used.csv`: applied operational priors;
- `authoritative_distribution_scenarios_used.csv`, `control_method_constraints_used.csv`, and `cost_validation_benchmark_comparison.csv`: applied distribution, control, and validation inputs

mobilisation and monitoring draws come from `data/input/mobilisation_monitoring_priors.R`; they are taxon-specific standalone program estimates and do not yet share infrastructure across species. Monitoring excludes residual surveillance and proof-of-freedom verification, which remain separate scenario costs.

## temporal ungulate reduction screen

Because instantaneous removals are not realistic, adding a temporal component to the implementation of removal programs means that intrinsic population growth will occur during the period of removal. Therefore, the tracked stand-alone temporal analysis in `scripts/temporal_ungulate_reduction.R` estimates the time and screening cost of reducing species with reasonable estimates of population growth rate and some historical data on local removals (deer, buffalo, horses, donkeys, camels, and goats) to specified fractions of national <em>N</em><sub>0</sub>. This section reads authoritative population inputs from `data/output/scenario_inputs_used.csv`, species-specific recruitment priors from `data/input/temporal_ungulate_growth_priors.csv`, and species-specific annual harvest priors from `data/input/temporal_ungulate_removal_priors.csv`.

Harvest priors are converted to annual proportional removal rates by dividing each low/mode/high harvest by its suggested reference population. The sampled rate is then applied to each simulated national <em>N</em><sub>0</sub>. Recruitment is sampled independently from the triangular growth priors. Coordination scale factors, target fractions, and horizons can be changed without modifying the
main cost pipeline.

Run:

```sh
Rscript scripts/temporal_ungulate_reduction.R \
  --scenarios-used=data/output/scenario_inputs_used.csv \
  --scale-factors=1,2,5,10,25,50,100 \
  --targets=0.05,0.01,0.001,0.0001,0.00001 \
  --horizons=5,10,20,30,40,50 \
  --output=data/output/temporal_ungulate_reduction
```

The script writes target-attainment summaries, required annual cull rates, and conditional horizon-cost estimates.

## evidence and implementation constraints

`data/input/source_register.csv` records supplied source material & its role; e.g.,

- <a href="http://ala.org.au">ALA</a> records for shared spatial support;
- regional aerial surveys & historical national estimates for abundance validation;
- direct density studies for cats, foxes, & cane toads;
- survey & surveillance methods for monitoring costs & verification;
- management, genetic, disease, & conservation constraints for program design

current implementation deliberately keeps following distinctions:

- <a href="http://ala.org.au">ALA</a> occupied cells are occurrence proxies, not surveyed range boundaries
- direct density estimates applied only to habitat or scope supported by their source
- rabbit density uses local <a href="http://doi.org/10.1002/ecy.2750">Australian National Rabbit Database</a> screening quantiles; database-derived values remain subject to spatial bias, historical coverage, and transect-width assumptions
- banteng removal scenarios require separate conservation, genetic-management, & repatriation pathway; cannot be evaluated solely by eradication cost
- disease-model culling rates for buffalo not generic eradication efficacy estimates

Use source register, density parameter notes, and benchmark interpretation fields when updating assumptions. Preserve units, source, geography, time period, & whether a value is reported or assumed.
<br>
<br>
<p><a href="https://www.flinders.edu.au"><img align="bottom-left" src="www/Flinders_University_Logo_Stacked_RGB_Master.png" alt="Flinders University" height="80" style="margin-top: 20px"></a> &nbsp; &nbsp; <a href="https://globalecologyflinders.com"><img align="bottom-left" src="www/GEL Logo Kaurna New Transp.png" alt="GEL logo" height="100" style="margin-top: 20px"></a></p>
