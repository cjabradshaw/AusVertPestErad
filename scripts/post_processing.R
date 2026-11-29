## culling summary post-processing

# libraries
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(terra)
library(rnaturalearth)

## import summary data
setwd("~/Documents/GitHub/AusVertPestErad/data/output/")
summ_dat <- read.csv("scenario_summary.csv",
                      header = TRUE,
                      stringsAsFactors = FALSE)
head(summ_dat)
colnames(summ_dat)

## plot total cost X initial population
## costs in A$ billions
cost_in_billions_mod <- 1/1e9
costXpop_plot <- ggplot(summ_dat, aes(x = initial_population_median, y = total_cost_aud_median*cost_in_billions_mod)) +
  geom_point() +
  geom_errorbar(
    aes(ymin = total_cost_aud_p05*cost_in_billions_mod,
        ymax = total_cost_aud_p95*cost_in_billions_mod), width = 0.02
  ) +
  geom_errorbarh(aes(xmin = initial_population_p05, xmax = initial_population_p95),
    height = 0.02
  ) +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_log10(breaks = 10^(-2:5), minor_breaks = c(outer(1:9, 10^(-2:5)))) +
  scale_x_log10(breaks = 10^(4:9), minor_breaks = c(outer(1:9, 10^(4:9)))) +
  labs(x = expression("initial population size ("*italic(N)*")"),
       y = "total cost of removal (A$ billions)") +
  geom_label_repel(aes(label = analysis_unit),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=0.5,
                   max.overlaps = 5) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 16),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))
costXpop_plot

## plot total cost X area treated
costXarea_plot <- ggplot(summ_dat, aes(x = sampled_area_km2_median, y = total_cost_aud_median*cost_in_billions_mod)) +
  geom_point() +
  geom_errorbar(
    aes(ymin = total_cost_aud_p05*cost_in_billions_mod,
        ymax = total_cost_aud_p95*cost_in_billions_mod), width = 0.02
  ) +
  geom_errorbarh(aes(xmin = sampled_area_km2_p05, xmax = sampled_area_km2_p95),
                 height = 0.02
  ) +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_log10(breaks = 10^(-2:5), minor_breaks = c(outer(1:9, 10^(-2:5)))) +
  scale_x_log10(breaks = 10^(-3:7), minor_breaks = c(outer(1:9, 10^(-3:7)))) +
  labs(x = expression("treated area ("*km^2*")"),
       y = "total cost of removal (A$ billions)") +
  geom_label_repel(aes(label = analysis_unit),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=0.5,
                   max.overlaps = 5) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 16),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))
costXarea_plot

## add mean body masses to summary data
setwd("~/Documents/GitHub/AusVertPestErad/data/input/")
dens_params <- read.csv("density_parameters.csv", header = T, stringsAsFactors = FALSE)
head(dens_params)
colnames(dens_params)
dens_params[,c(1,3)]

## average across all deer
deer_taxa <- c("Axis axis", "Axis porcinus", "Cervus elaphus", "Dama dama",
               "Cervus timorensis", "Cervus unicolor")
deer_mean_mass <- mean(dens_params$adult_mass_kg[dens_params$scientific_name %in% deer_taxa])
oth_tax_sub <- !dens_params$scientific_name %in% deer_taxa
other_taxa_mass_dat <- data.frame(scientific_name=dens_params$scientific_name[oth_tax_sub],
                                  adult_mass_kg=dens_params$adult_mass_kg[oth_tax_sub])
other_taxa_mass_dat
  
  
## create scientific name — analysis_unit key
summ_dat$analysis_unit
an_unit_sciname_key <- data.frame(scientific_name=other_taxa_mass_dat$scientific_name,
  analysis_unit = c("goats","donkeys","camels","pigs",
                                                    "horses","buffalo","banteng","cats",
                                                    "foxes","rabbits","cane_toads"))
an_unit_sciname_key
tax_masses <- data.frame(an_unit_sciname_key, adult_mass_kg=other_taxa_mass_dat$adult_mass_kg)
tax_masses <- rbind(tax_masses,c("several", "deer", deer_mean_mass))
tax_masses$adult_mass_kg <- as.numeric(tax_masses$adult_mass_kg)

# merge with summ_dat
summ_dat_mass <- merge(summ_dat, tax_masses, by="analysis_unit")
head(summ_dat_mass)
str(summ_dat_mass)

## plot total cost X average adult mass
## costs in A$ billions
costXmass_plot <- ggplot(summ_dat_mass, aes(x = adult_mass_kg, y = total_cost_aud_median*cost_in_billions_mod)) +
  geom_point() +
  geom_errorbar(
    aes(ymin = total_cost_aud_p05*cost_in_billions_mod,
        ymax = total_cost_aud_p95*cost_in_billions_mod), width = 0.02) +
  geom_smooth(method = "lm", se = T, color = "blue") +
  scale_y_log10(breaks = 10^(-2:5), minor_breaks = c(outer(1:9, 10^(-2:5)))) +
  scale_x_log10(breaks = 10^(-1:3), minor_breaks = c(outer(1:9, 10^(-1:3)))) +
  labs(x = "average adult mass (kg)", y = "total cost of removal (A$ billions)") +
  geom_label_repel(aes(label = analysis_unit),
                   size = 3.5,
                   box.padding   = 0.2, 
                   point.padding = 0.5,
                   segment.color = 'grey50',
                   segment.alpha = 0.9,
                   show.legend = F,
                   alpha=0.5,
                   max.overlaps = 5) +
  theme(# axis labels (titles)
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 16),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 12))
costXmass_plot

## plot together
ggarrange(costXpop_plot, costXarea_plot, costXmass_plot, ncol = 3, nrow = 1, 
          heights = c(1, 1, 1))


## bar plot of total costs (ordered most to least costly)
cost_bar_plt1 <- ggplot(summ_dat,
  aes(x = reorder(analysis_unit, -total_cost_aud_median),
    y = total_cost_aud_median * cost_in_billions_mod)) +
  geom_pointrange(aes(ymin = total_cost_aud_p05 * cost_in_billions_mod,
      ymax = total_cost_aud_p95 * cost_in_billions_mod), col="steelblue") +
  scale_y_log10(breaks = 10^(-2:5),minor_breaks = c(outer(1:9, 10^(-2:5)))) +
  xlab("") +
  ylab("total cost of removal (A$ billions)") +
  theme(# axis labels (titles)
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 16),
      axis.text.x = element_text(size=14, angle = 45, hjust = 1, face = "italic"),
      axis.text.y = element_text(size = 12))
cost_bar_plt1

## export summ_dat
setwd("~/Documents/GitHub/AusVertPestErad/data/output/")
write.csv(summ_dat, "summ_dat.csv", row.names = FALSE)

## total sums
total_summary_path <- "total_cost_summary.csv"
if (file.exists(total_summary_path)) {
  total_summary <- read.csv(total_summary_path, stringsAsFactors = FALSE)
  tot_med_b <- total_summary$total_cost_aud_median[[1]] / 1e9
  tot_lo_b <- total_summary$total_cost_aud_p05[[1]] / 1e9
  tot_up_b <- total_summary$total_cost_aud_p95[[1]] / 1e9
} else {
  tot_med_b <- sum(summ_dat$total_cost_aud_median) / 1e9
  tot_lo_b <- sum(summ_dat$total_cost_aud_p05) / 1e9
  tot_up_b <- sum(summ_dat$total_cost_aud_p95) / 1e9
}
print(paste("total cost = A$", round(tot_med_b,4), " (billion)", sep=""))
print(paste("($", round(tot_lo_b,4), " to $", round(tot_up_b,4), " billion)", sep=""))

## total without cane toads, rabbits, cats, or foxes
intract_spp <- c("cane_toads", "rabbits", "cats", "foxes")
intract_sub <- summ_dat$analysis_unit %in% intract_spp

tot_lgvert_med_b <- sum(summ_dat$total_cost_aud_median[!intract_sub])/1e9
tot_lgvert_lo_b <- sum(summ_dat$total_cost_aud_p05[!intract_sub])/1e9
tot_lgvert_up_b <- sum(summ_dat$total_cost_aud_p95[!intract_sub])/1e9
print(paste("total cost = A$", round(tot_lgvert_med_b,4), " (billion)", sep=""))
print(paste("($", round(tot_lgvert_lo_b,4), " to $", round(tot_lgvert_up_b,4), " billion)", sep=""))


####################
## distribution maps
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

resolution_metres <- as.integer(get_option("--resolution-metres", "20000"))

## Australia in its original longitude-latitude CRS
aus_ll <- terra::vect(rnaturalearth::ne_countries(country = "Australia", returnclass = "sf"))

## reproject  Australian boundary
aus_map <- terra::project(aus_ll, "EPSG:3577")

## create a grid from  projected Australian extent
grid <- terra::rast(terra::ext(aus_map), resolution = resolution_metres, crs = "EPSG:3577")

## optionally align  extent to complete grid cells
grid <- terra::extend(grid, terra::ext(aus_map), snap = "out")

## read the original species rasters
setwd("/Users/brad0317/Documents/GitHub/AusVertPestErad/data/output/spatial_layers/")
banteng_map <- terra::rast("bos_javanicus_ala_occupied_cells.tif")
buffalo_map <- terra::rast("bubalus_bubalis_ala_occupied_cells.tif")
camel_map <- terra::rast("camelus_dromedarius_ala_occupied_cells.tif")
horse_map <- terra::rast("equus_caballus_ala_occupied_cells.tif")
donkey_map <- terra::rast("equus_asinus_ala_occupied_cells.tif")
goat_map <- terra::rast("capra_hircus_ala_occupied_cells.tif")
deer_map <- terra::rast("deer_combined_occurrence.tif")
pig_map <- terra::rast("pigs_median_footprint.tif")
fox_map <- terra::rast("vulpes_vulpes_ala_occupied_cells.tif")
cat_map <- terra::rast("cats_national_landmass_proxy.tif")
rabbit_map <- terra::rast("rabbits_probable_extent.tif")
cane_toad_map <- terra::rast("rhinella_marina_ala_occupied_cells.tif")

## Project and align the goat raster to the EPSG:3577 template.
## "near" is appropriate for occupied/unoccupied categorical cells.
banteng_aligned <- terra::project(banteng_map, grid, method = "near")
buffalo_aligned <- terra::project(buffalo_map, grid, method = "near")
camel_aligned <- terra::project(camel_map, grid, method = "near")
horse_aligned <- terra::project(horse_map, grid, method = "near")
donkey_aligned <- terra::project(donkey_map, grid, method = "near")
goat_aligned <- terra::project(goat_map, grid, method = "near")
deer_aligned <- terra::project(deer_map, grid, method = "near")
pig_aligned <- terra::project(pig_map, grid, method = "near")
fox_aligned <- terra::project(fox_map, grid, method = "near")
cat_aligned <- terra::project(cat_map, grid, method = "near")
rabbit_aligned <- terra::project(rabbit_map, grid, method = "near")
cane_toad_aligned <- terra::project(cane_toad_map, grid, method = "near")

## restrict raster to Australia
banteng_aligned <- terra::crop(banteng_aligned, aus_map, snap = "out")
buffalo_aligned <- terra::crop(buffalo_aligned, aus_map, snap = "out")
camel_aligned <- terra::crop(camel_aligned, aus_map, snap = "out")
horse_aligned <- terra::crop(horse_aligned, aus_map, snap = "out")
donkey_aligned <- terra::crop(donkey_aligned, aus_map, snap = "out")
goat_aligned <- terra::crop(goat_aligned, aus_map, snap = "out")
deer_aligned <- terra::crop(deer_aligned, aus_map, snap = "out")
pig_aligned <- terra::crop(pig_aligned, aus_map, snap = "out")
fox_aligned <- terra::crop(fox_aligned, aus_map, snap = "out")
cat_aligned <- terra::crop(cat_aligned, aus_map, snap = "out")
rabbit_aligned <- terra::crop(rabbit_aligned, aus_map, snap = "out")
cane_toad_aligned <- terra::crop(cane_toad_aligned, aus_map, snap = "out")

banteng_aligned <- terra::mask(banteng_aligned, aus_map)
buffalo_aligned <- terra::mask(buffalo_aligned, aus_map)
camel_aligned <- terra::mask(camel_aligned, aus_map)
horse_aligned <- terra::mask(horse_aligned, aus_map)
donkey_aligned <- terra::mask(donkey_aligned, aus_map)
goat_aligned <- terra::mask(goat_aligned, aus_map)
deer_aligned <- terra::mask(deer_aligned, aus_map)
pig_aligned <- terra::mask(pig_aligned, aus_map)
fox_aligned <- terra::mask(fox_aligned, aus_map)
cat_aligned <- terra::mask(cat_aligned, aus_map)
rabbit_aligned <- terra::mask(rabbit_aligned, aus_map)
cane_toad_aligned <- terra::mask(cane_toad_aligned, aus_map)

## If zero means unoccupied, convert it to NA so only occupied cells plot
banteng_aligned[banteng_aligned == 0] <- NA
buffalo_aligned[buffalo_aligned == 0] <- NA
camel_aligned[camel_aligned == 0] <- NA
horse_aligned[horse_aligned == 0] <- NA
donkey_aligned[donkey_aligned == 0] <- NA
goat_aligned[goat_aligned == 0] <- NA
deer_aligned[deer_aligned == 0] <- NA
pig_aligned[pig_aligned == 0] <- NA
fox_aligned[fox_aligned == 0] <- NA
cat_aligned[cat_aligned == 0] <- NA
rabbit_aligned[rabbit_aligned == 0] <- NA
cane_toad_aligned[cane_toad_aligned == 0] <- NA

## draw both layers in same CRS and plotting extent
# banteng
plot(banteng_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("banteng (", italic("Bos javanicus"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# buffalo
plot(buffalo_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("buffalo (", italic("Bubalus bubalis"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# camel
plot(camel_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("camels (", italic("Camelus dromedarius"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# horse
plot(horse_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("horses (", italic("Equus caballus"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# donkey
plot(donkey_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("donkeys (", italic("Equus asinus"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# goat
plot(goat_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("goats (", italic("Capra hircus"), ")")),
  axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
  ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# deer
plot(deer_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("deer (", italic("Cervidae"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# pigs
plot(pig_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("pigs (", italic("Sus scrofa"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# foxes
plot(fox_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("foxes (", italic("Vulpes vulpes"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# cats
plot(cat_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("cats (", italic("Felis catus"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# rabbits
plot(rabbit_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("rabbits (", italic("Oryctolagus cuniculus"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)

# cane toads
plot(cane_toad_aligned, col = "lightgreen", legend = FALSE, 
     main = expression(paste("cane toads (", italic("Rhinella marina"), ")")),
     axes = FALSE, box = FALSE, xlim = c(xmin(aus_map), xmax(aus_map)),
     ylim = c(ymin(aus_map), ymax(aus_map)))
plot(aus_map, add = TRUE, border = "black", lwd = 1.5)


## 12-panel distribution figure

## store  aligned rasters indesired panel order
taxon_maps <- list(
  goats      = goat_aligned,
  donkeys    = donkey_aligned,
  camels     = camel_aligned,
  pigs       = pig_aligned,
  deer       = deer_aligned,
  horses     = horse_aligned,
  buffalo    = buffalo_aligned,
  banteng    = banteng_aligned,
  cats       = cat_aligned,
  foxes      = fox_aligned,
  rabbits    = rabbit_aligned,
  cane_toads = cane_toad_aligned
)

## Plotmath titles, allowing scientific names to be italicised
taxon_titles <- list(
  expression(paste("goats (", italic("Capra hircus"), ")")),
  expression(paste("donkeys (", italic("Equus asinus"), ")")),
  expression(paste("camels (", italic("Camelus dromedarius"), ")")),
  expression(paste("pigs (", italic("Sus scrofa"), ")")),
  expression(paste("deer (", italic("Cervidae"), ")")),
  expression(paste("horses (", italic("Equus caballus"), ")")),
  expression(paste("buffalo (", italic("Bubalus bubalis"), ")")),
  expression(paste("banteng (", italic("Bos javanicus"), ")")),
  expression(paste("cats (", italic("Felis catus"), ")")),
  expression(paste("foxes (", italic("Vulpes vulpes"), ")")),
  expression(paste("rabbits (", italic("Oryctolagus cuniculus"), ")")),
  expression(paste("cane toads (", italic("Rhinella marina"), ")"))
)

## common plot extent
x_limits <- c(terra::xmin(aus_map), terra::xmax(aus_map))
y_limits <- c(terra::ymin(aus_map), terra::ymax(aus_map))

## Save the current graphical parameters
old_par <- par(no.readonly = TRUE)

## 3 rows X 4 columns
par(
  mfrow = c(3, 4),
  mar = c(0.3, 0.3, 2.1, 0.3),
  oma = c(0.5, 0.5, 1.5, 0.5),
  xaxs = "i",
  yaxs = "i"
)

for (i in seq_along(taxon_maps)) {
  ## draw occupied cells first
  terra::plot(
    taxon_maps[[i]],
    col = "lightgreen",
    legend = FALSE,
    axes = FALSE,
    box = FALSE,
    main = taxon_titles[[i]],
    cex.main = 0.85,
    xlim = x_limits,
    ylim = y_limits,
    colNA = NA
  )
  
  ## draw Australian coastline over the distribution raster
  terra::plot(
    aus_map,
    add = TRUE,
    border = "black",
    lwd = 0.8
  )
}

## restore previous graphical parameters
par(old_par)
