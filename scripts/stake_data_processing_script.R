# Stake data processing script
# Erica Houser, 2026

# summary ----
# This script combines all pre-processed data into stake-level data.
# Stake-level data includes 
# Abiotic variables
# soil moisture
# CWD
# C:N
# light

# Biotic variables
# tree census
# woody and herbaceous seedling surveys
# HTS data

# variables of interest
# Abiotic
# Biotic
# woody stem density, relative EM basal area and stems per m2, woody diversity, canopy mismatch
# herb diversity, percent cover
# fungal diversity, AMF diversity

# load libraries ----
library(tidyverse)

# read in data ----
stakes <- read_csv('./data/stakes/stakes.csv')
soil_moisture_raw <- read_csv('./data/soil_moisture/soil_moisture_2024.csv')
CWD_main_plot <- read_csv('./data/coarse_woody_debris/CWD_main_plot.csv')
CWD_North_plot <- read_csv('./data/coarse_woody_debris/CWD_North_plot.csv')
CN <- read_csv('./data/soil_carbon_nitrogen_ratios/ForestGEO_Soils_CN_Combined.csv')
tree_census <- read_csv('./data/tree_census/first_census.csv')
AMF <- read_csv('./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/18S_AMF_clean.csv')
ITS <- read_csv('./data/soil_sequences/ASV_and_OTU_tables/ITS2/ITS_clean.csv')

# SOIL MOISTURE ----

# define the origin coordinates just in case you need them in the future
#(-95.1688119556, 47.2184254944)

# remove rows with missing VWC%
soil_moisture <- soil_moisture_raw %>%
  filter(!is.na(`VWC%`))

# change column names to snake_case
soil_moisture <- soil_moisture %>%
  rename_with(~ gsub("([a-z])([A-Z])", "\\1_\\2", .), everything()) %>%
  rename_with(~ tolower(.)) %>%
  rename(vwc = `vwc%`) 

# convert date to date type
soil_moisture$date <- as.Date(soil_moisture$date, format = "%m/%d/%Y")

soil_moisture <- soil_moisture %>%
  mutate(
    # Extract the first part of the stake
    col = as.numeric(substr(stake, 1, 2)),
    row = as.numeric(substr(stake, 4, 5)),
    # multiply by 20 for x-coordinate
    x = col * 20,
    y =  row * 20
  )

# export soil moisture data
write_csv(soil_moisture, './data/soil_moisture/soil_moisture_clean.csv')

# pivot soil moisture wider to give one line per stake
soil_moisture_stakes <- soil_moisture %>%
  select(date, vwc, stake) %>%
  pivot_wider(names_from = date,
              names_prefix = 'vwc_',
              values_from = vwc)

# add soil moisture data to overall stake data
stakes <- left_join(stakes, soil_moisture_stakes)

# CWD ----

# C:N ----

# filter to only get stake data
CN_stakes <- CN %>%
  filter(str_detect(Sample_ID, '^\\d{2}_\\d{2}$'))
# add a column for stake
CN_stakes$stake <- gsub('_', '-', CN_stakes$Sample_ID)

# change C to numeric
CN_stakes$Carbon_mg <- as.numeric(CN_stakes$Carbon_mg)
CN_stakes$Carbon_per_cent <- as.numeric(CN_stakes$Carbon_per_cent)

# add a column for C:N
CN_stakes$CN_ratio <- CN_stakes$Carbon_mg/CN_stakes$Nitrogen_mg

# add CN to overall stake data
stakes <- left_join(stakes, CN_stakes %>% select(stake, CN_ratio))

# tree_census ----
# basal_area_cm2_per_m2
# relative EM basal area
# diversity by basal area

# to be added to seedling census
# stems_per_m2
# relative EM stems per m2

# stems per m2 by species

library(spatstat)
library(data.table)

# Setup parameters
radius <- 10
circle_area_m2 <- pi * radius^2  # 314.159 m²
xmin <- 0
xmax <- 400
ymin <- 0
ymax <- 380
grid_spacing <- 20


# Create spatstat objects
study_window <- owin(xrange = c(xmin, xmax), yrange = c(ymin, ymax))

tree_census_ppp <- ppp(x = tree_census$x, y = tree_census$y, window = study_window)
grid_ppp <- ppp(x = stakes$x, y = stakes$y, window = study_window)

# Calculate distance matrix
dist_matrix <- crossdist(grid_ppp, tree_census_ppp)
dist_matrix <- as.matrix(dist_matrix)

# Calculate metrics for each grid point
# Initialize results
tree_census_stakes <- copy(as.data.table(stakes %>% select(x, y)))
tree_census_stakes[, `:=`(
  n_trees = 0,
  stems_per_m2 = 0,
  basal_area_cm2_per_m2 = 0,
  tree_diversity_by_basal_area = 0
)]

# Process each grid point
for(i in 1:nrow(stakes %>% select(x, y))) {
  # Find trees within 10m
  trees_in_plot <- which(dist_matrix[i, ] <= radius)
  
  if(length(trees_in_plot) > 0) {
    # Subset tree data
    plot_trees <- tree_census[trees_in_plot, ]
    
    # Number of trees
    tree_census_stakes$n_trees[i] <- length(trees_in_plot)
    
    # Stem density (stems per m²)
    tree_census_stakes$stems_per_m2[i] <- length(trees_in_plot) / circle_area_m2
    
    # Basal area (m² per m²)
    basal_area_cm2 <- sum(plot_trees$basal_area, na.rm = T)  # in cm²
    tree_census_stakes$basal_area_cm2_per_m2[i] <- basal_area_cm2 / circle_area_m2
    
    # hill number for q=1 by basal area
    basal_by_species <- plot_trees %>%
      group_by(species_code) %>%
      summarise(total_basal = sum(basal_area, na.rm = T))
    basal_props <- basal_by_species$total_basal / sum(basal_by_species$total_basal)
    shannon_basal <- -sum(basal_props * log(basal_props))
    tree_census_stakes$tree_diversity_by_basal_area[i] <- exp(shannon_basal)
  }
}

# add tree_census metrics to overall stake data
stakes <- left_join(stakes, tree_census_stakes)

# fungal community ----
# total reads, richness and diversity

# ITS2
ITS_stakes <- ITS %>%
  # remove rows with read count of 0 - artificially inflates richness values
  filter(read_count != 0) %>%
  group_by(stake) %>%
  summarise(
    ITS_total_reads = sum(read_count, na.rm = T),
    ITS_OTU_richness = n(),
    # Hill Numbers for q = 1
    ITS_OTU_diversity = exp(-sum(read_count/ITS_total_reads*log(read_count/ITS_total_reads), na.rm = T))
  )

stakes <- left_join(stakes, ITS_stakes)

# AMF 
AMF_stakes <- AMF %>%
  # remove rows with read count of 0 - artificially inflates richness values
  filter(read_count != 0) %>%
  group_by(stake) %>%
  summarise(
    AMF_total_reads = sum(read_count, na.rm = T),
    AMF_OTU_richness = n(),
    # Hill Numbers for q = 1
    AMF_OTU_diversity = exp(-sum(read_count/AMF_total_reads*log(read_count/AMF_total_reads), na.rm = T))
  )

stakes <- left_join(stakes, AMF_stakes)

# export all stake-level data ----
view(stakes)
write_csv(stakes, './data/stake_data.csv')
