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
library(spatstat) # for tree census summary statistics

library(knitr) # for kable table
library(kableExtra) # for kable table

library(multcomp)

# read in data ----
stakes <- read_csv('./data/stakes/stakes.csv')

soil_moisture_raw <- read_csv('./data/soil_moisture/soil_moisture_20260701.csv')
CWD_main_plot <- read_csv('./data/coarse_woody_debris/CWD_main_plot.csv')
CWD_North_plot <- read_csv('./data/coarse_woody_debris/CWD_North_plot.csv')
CN <- read_csv('./data/soil_carbon_nitrogen_ratios/ForestGEO_Soils_CN_Combined.csv')
pH <- read_csv('./data/pH/pH.csv')

woody_species_data <- read_csv('./data/woody_species_data.csv')

tree_census <- read_csv('./data/tree_census/first_census.csv')
woody_tallies <- read_csv('./data/woody_tallies/woody_tallies.csv')
herbs <- read_csv('./data/herbs/herbaceous_percent_cover.csv')

load('./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/18S_AMF_and_ITS_clean.RData')


qPCR_raw <- read_csv('./data/MesoFun_ITS_qPCR.csv')

# define the origin coordinates just in case you need them in the future
#(-95.1688119556, 47.2184254944)

# define stand type as an ordered factor ----
stakes$stand_type = factor(stakes$stand_type, levels = c('pine', 'oak', 'maple_oak', 'ash'))

# SOIL MOISTURE ----

# remove rows with missing VWC%
soil_moisture <- soil_moisture_raw %>%
  filter(!is.na(`VWC%`))

# change column names to snake_case
soil_moisture <- soil_moisture %>%
  rename_with(~ gsub("([a-z])([A-Z])", "\\1_\\2", .), everything()) %>%
  rename_with(~ tolower(.)) %>%
  rename(vwc = `vwc%`) 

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

# for campaign - 2026-06-15, filter out stakes with x_rel == 0


# pivot soil moisture wider to give one line per stake
soil_moisture_stakes <- soil_moisture %>%
  # remove test stakes
  filter(!(campaign == '2026-06-15' & x_rel == 0 & col != 20)) %>%
  dplyr::select(campaign, vwc, stake) %>%
  pivot_wider(names_from = campaign,
              names_prefix = 'vwc_',
              values_from = vwc)

# add soil moisture data to overall stake data
stakes <- left_join(stakes, soil_moisture_stakes)

# average 2024 soil moisture values
average_2024_vwc <- soil_moisture %>%
  filter(campaign <= ymd("2025-01-01")) %>%
  group_by(stake) %>%
  summarise(
    VWC = mean(vwc, na.rm = T)
  )

stakes <- left_join(stakes, average_2024_vwc)
# CWD ----

# C:N ----

# filter to only get stake data
CN_stakes <- CN %>%
  filter(str_detect(Sample_ID, '^\\d{2}_\\d{2}$'))
# add a column for stake
CN_stakes$stake <- gsub('_', '-', CN_stakes$Sample_ID)

# change C to numeric
CN_stakes$C_mg <- as.numeric(CN_stakes$Carbon_mg)
CN_stakes$C_percent <- as.numeric(CN_stakes$Carbon_per_cent)

# rename Nitrogen percent
CN_stakes$N_percent <- CN_stakes$Nitrogen_per_cent
CN_stakes$N_mg <- as.numeric(CN_stakes$Nitrogen_mg)

# add a column for C:N
CN_stakes$CN_ratio <- CN_stakes$C_mg/CN_stakes$N_mg

# add CN to overall stake data
stakes <- left_join(stakes, CN_stakes %>% dplyr::select(stake, CN_ratio, N_percent, N_mg, C_percent, C_mg))

# pH ----

pH$stake <- paste(
  str_pad(pH$col, width = 2, side = 'left', pad = '0'), 
  str_pad(pH$row, width = 2, side = 'left', pad = '0'), 
  sep = '-'
  )

stakes <- left_join(stakes, pH %>% dplyr::select(pH, stake))
# woody ----

# total basal area
# diversity by basal area
# relative EM basal area
# basal area by species

# total stem density
# diversity by stem density
# relative EM stem density
# stems density by species

# select for only living and identified trees
tree_census <- tree_census %>%
  filter(state == 'L') %>%
  filter(species_code != 'UNKN')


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

# Calculate distance matrix with 
# rows: stakes
# cols: woody stems from first census
# values: distance of a given tree to a given stake
dist_matrix <- crossdist(grid_ppp, tree_census_ppp)
dist_matrix <- as.matrix(dist_matrix)

# initialize list to store all trees in a 10m radius of a given stake
stake_trees_list <- list()

# assign trees within 10m radius to appropriate stakes
for(i in 1:nrow(stakes %>% dplyr::select(x, y))) {
  # Find trees within 10m
  trees_in_plot <- which(dist_matrix[i, ] <= radius)
  
  # extract the name of the stake we are currently on
  stake_i = stakes$stake[i]
  
  if(length(trees_in_plot) > 0) {
    # Subset tree data
    plot_trees <- tree_census[trees_in_plot, ]
    
    # save the set of trees within a 10m radius of a given stake
    stake_trees_list[[stake_i]] <- plot_trees
  }
}

# combine list data frames into one data frame
stake_trees <- purrr::list_rbind(stake_trees_list, names_to = 'assigned_stake')

# select only needed variables
stake_trees <- stake_trees %>% 
  dplyr::select(species_code, assigned_stake, basal_area, dbh, state, mycorrhizal_type) %>%
  rename(stake = assigned_stake)

# export stake trees - note that this data frame only contains trees within a 10m radius of a given stake
write_csv(stake_trees, './data/tree_census/first_census_stake_trees.csv')

# woody by basal area ----

# total basal area and diversity by basal area
tree_census_basal_area_by_stakes <- stake_trees %>%
  group_by(stake, species_code) %>%
  summarise(
    basal_area_cm2_per_m2 = sum(basal_area, na.rm = T)/circle_area_m2,
    ) %>%
  group_by(stake) %>%
  summarise(
    total_basal_area_cm2_per_m2 = sum(basal_area_cm2_per_m2, na.rm = T),
    tree_diversity_by_basal_area = exp(-sum(basal_area_cm2_per_m2/total_basal_area_cm2_per_m2*log(basal_area_cm2_per_m2/total_basal_area_cm2_per_m2), na.rm = T)),
  )

# percent EM by basal area
tree_census_EM_basal_area_by_stakes <- stake_trees %>%
  group_by(stake, mycorrhizal_type) %>%
  summarise(
    basal_area_cm2_per_m2 = sum(basal_area, na.rm = T)/circle_area_m2,
  ) %>%
  pivot_wider(
    names_from = mycorrhizal_type,
    names_prefix = 'basal_area_cm2_per_m2_',
    values_from = basal_area_cm2_per_m2,
    values_fill = 0
  ) %>%
  mutate(
    total_basal_area = basal_area_cm2_per_m2_EM + basal_area_cm2_per_m2_AM,
    EM_percent_basal_area = basal_area_cm2_per_m2_EM / total_basal_area * 100, 
    AM_percent_basal_area = 100 - EM_percent_basal_area
  ) %>% 
  rename(EM_basal_area_cm2_per_m2 = basal_area_cm2_per_m2_EM,
         AM_basal_area_cm2_per_m2 = basal_area_cm2_per_m2_AM) %>%
  dplyr::select(!c(total_basal_area)) %>%
  ungroup()
  
stakes <- left_join(stakes, tree_census_EM_basal_area_by_stakes)
# Note: Populus species were marked EM here rather than dual. May want to reconsider.

# woody species abundances by basal area
stakes <- left_join(stakes, tree_census_basal_area_by_stakes)

tree_census_basal_area_by_stake_x_species <- stake_trees %>%
  group_by(stake, species_code) %>%
  summarise(
    basal_area_cm2_per_m2 = sum(basal_area, na.rm = T)/circle_area_m2
  ) %>%
  pivot_wider(
    names_from = species_code,
    values_from = basal_area_cm2_per_m2,
    values_fill = 0
  )
stakes <- left_join(stakes, tree_census_basal_area_by_stake_x_species)

# woody by stem density ----

# tree census woody stems per m2 by species and stake
tree_census_stem_density_by_stakes <- stake_trees %>%
  group_by(stake, species_code) %>%
  summarise(
    stems_per_m2 = n()/circle_area_m2
  )

# woody tallies to a stems per m2 by species and stake
woody_tallies_by_stake_x_species <- woody_tallies %>%
  # remove dead and unknown
  filter(`Status (L/D)` == 'L') %>%
  filter(`Species code` != 'UNKN') %>%
  rename(
    stake = `Stake (##-## or N##-##)`,
    species_code = `Species code`
  ) %>%
  group_by(stake, species_code) %>%
  summarise(
    stems_per_m2 = sum(Tally, na.rm = T)
  )

# concatenate tree census and woody tally stem counts by species and stake
woody_by_stakes_x_species <- bind_rows(trees = tree_census_stem_density_by_stakes[,c('stake', 'species_code', 'stems_per_m2'),],
                       woody_tallies = woody_tallies_by_stake_x_species[,c('stake', 'species_code', 'stems_per_m2'),],
                       .id = 'size_class') %>%
  group_by(stake, species_code) %>%
  # add tree census and woody tallies for a total stem count
  summarise(
    stems_per_m2 = sum(stems_per_m2, na.rm = T)
  )

# export the stem count stakes by species
write_csv(woody_by_stakes_x_species, './data/woody_tallies/stem_counts_by_stake_x_species_census_and_tallies.csv')

woody_by_stakes <- woody_by_stakes_x_species %>%
  group_by(stake) %>%
  summarise(
    woody_richness = n(),
    total_stems_per_m2 = sum(stems_per_m2, na.rm = T),
    tree_diversity_by_stem_density = exp(-sum(stems_per_m2/total_stems_per_m2 * log(stems_per_m2/total_stems_per_m2), na.rm = T))
  ) %>%
  ungroup()

stakes <- left_join(stakes, woody_by_stakes)

# percent EM by stem count

# fn. species_code_to_mycorrhizal_type
species_code_to_mycorrhizal_type <- function(species_code) {
  ifelse(species_code %in% woody_species_data$species_code, 
         woody_species_data[which(woody_species_data$species_code == species_code),]$mycorrhizal_type,
         'unknown'
  )
}
# assign mycorrhizal type
woody_by_stakes_x_species$mycorrhizal_type <- unlist(
  unname(
    sapply(woody_by_stakes_x_species$species_code, species_code_to_mycorrhizal_type)
  )
)

# calculate EM percent by stem count
woody_EM_stem_count_by_stakes <- woody_by_stakes_x_species %>%
  group_by(stake, mycorrhizal_type) %>%
  summarise(
    stems_per_m2 = sum(stems_per_m2, na.rm = T),
  ) %>%
  pivot_wider(
    names_from = mycorrhizal_type,
    names_prefix = 'stems_per_m2_',
    values_from = stems_per_m2,
    values_fill = 0
  )  %>%
  ungroup() %>%
  mutate(
    total_stems = stems_per_m2_EM + stems_per_m2_AM,
    EM_percent_stems_per_m2 = stems_per_m2_EM / total_stems * 100,
    AM_percent_stems_per_m2 = 100 - EM_percent_stems_per_m2
  ) %>% 
  rename(AM_stems_per_m2 = stems_per_m2_AM,
         EM_stems_per_m2 = stems_per_m2_EM) %>%
  dplyr::select(!c(total_stems, stems_per_m2_ER))
stakes <- left_join(stakes, woody_EM_stem_count_by_stakes)
# Note: Populus species were marked EM here rather than dual. May want to reconsider.


# woody species abundances by stem count
# good code, but commented out since species envfits were the same whether basal area or stem count was used as abundance metric
# tree_census_stem_density_by_stakes <- stake_trees %>%
#   group_by(stake, species_code) %>%
#   summarise(
#     stems_per_m2 = n()/circle_area_m2
#   ) %>%
#   pivot_wider(
#     names_from = species_code,
#     names_prefix = 'stem_density_',
#     values_from = stems_per_m2,
#     values_fill = 0
#   )
# stakes <- left_join(stakes, tree_census_stem_density_by_stakes)

# NOTE: stem density metrics should really only be used for HTS stakes and odd-odds and even-evens stakes

# herbs ----

herb_species_by_stake <- herbs %>%
  rename(
    cover = `Percent cover`,
    stake = `Stake (##-## or N##-##)`,
    species_code = `Species code`
  ) %>%
  distinct() %>%
  # average the few duplicate stake/species_code combinations
  group_by(stake, species_code) %>%
  summarise(cover = mean(cover, na.rm = T), .groups = "drop") %>%
  pivot_wider(
    names_from = species_code,
    values_from = cover,
    values_fill = 0
  )
stakes <- left_join(stakes, herb_species_by_stake)

herbs_by_stake <- herbs %>%
  rename(
    cover = `Percent cover`,
    stake = `Stake (##-## or N##-##)`,
    species_code = `Species code`
  ) %>%
  dplyr::select(stake, species_code, cover) %>%
  distinct() %>%
  # remove bareground
  filter(!species_code == 'BRGRND') %>%
  # calculate herb richness and diversity for each stake
  group_by(stake) %>%
  summarise(
    total_herb_cover = sum(cover, na.rm = T),
    herb_richness = n(),
    herb_diversity = exp(-sum(cover/total_herb_cover*log(cover/total_herb_cover), na.rm = T)),
  ) 
stakes <- left_join(stakes, herbs_by_stake)

# fungal community ----
# total reads, relative abundance, richness, and diversity

# relative abundance by guild
relative_abundance <- ITS %>%
  # remove rows with read count of 0 - artificially inflates richness values
  filter(read_count != 0) %>%
  group_by(stake, guild) %>%
  summarise(
    read_count = sum(read_count, na.rm = T)
  ) %>%
  pivot_wider(
    names_from = guild,
    values_from = read_count,
    values_fill = 0
  ) %>%
  ungroup() %>%
  mutate(
    total_reads = rowSums(across(-1), na.rm = T)
  ) %>%
  mutate(
    EMF_relative_abundance = Ectomycorrhizal / total_reads * 100,
    plant_pathogen_relative_abundance = `Plant pathogen` / total_reads * 100,
    saprotroph_relative_abundance = `Saprotroph` / total_reads * 100
  ) %>%
  dplyr::select(stake, EMF_relative_abundance, plant_pathogen_relative_abundance, saprotroph_relative_abundance)

stakes <- left_join(stakes, relative_abundance)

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

# EMF diversity
EM_diversity <- ITS[which(ITS$primary_lifestyle == 'ectomycorrhizal'),] %>%
  group_by(stake) %>%
  summarise(
    total_reads = sum(read_count, na.rm = T),
    EMF_OTU_richness = n(),
    # Hill Numbers for q = 1
    EMF_OTU_diversity = exp(-sum(read_count/total_reads*log(read_count/total_reads), na.rm = T))
  ) %>%
  dplyr::select(!total_reads)
stakes <- left_join(stakes, EM_diversity)

# plant pathogen diversity
path_diversity <- ITS[which(ITS$primary_lifestyle == 'plant_pathogen'),] %>%
  group_by(stake) %>%
  summarise(
    total_reads = sum(read_count, na.rm = T),
    plant_pathogen_OTU_richness = n(),
    # Hill Numbers for q = 1
    plant_pathogen_OTU_diversity = exp(-sum(read_count/total_reads*log(read_count/total_reads), na.rm = T))
  ) %>%
  dplyr::select(!total_reads)
stakes <- left_join(stakes, path_diversity)

# saprotroph diversity
sap_diversity <- ITS[which(ITS$guild == 'Saprotroph'),] %>%
  group_by(stake) %>%
  summarise(
    total_reads = sum(read_count, na.rm = T),
    saprotroph_OTU_richness = n(),
    # Hill Numbers for q = 1
    saprotroph_OTU_diversity = exp(-sum(read_count/total_reads*log(read_count/total_reads), na.rm = T))
  ) %>%
  dplyr::select(!total_reads)

stakes <- left_join(stakes, sap_diversity)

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

# ITS qPCR abundance data ----

# align column names and stand type names
qPCR <- qPCR_raw %>%
  rename(stand_type = StandType) %>%
  filter(!(stand_type == 'Ash_Elm')) %>%
  filter(metagenomics == 'yes') %>%
  mutate(stand_type = recode(stand_type,
                             "Oak" = "oak",
                             'Maple_Mixed' = 'maple_oak',
                             'Pine' = 'pine')) %>%
  mutate(stand_type = factor(stand_type, levels = c('pine', 'oak', 'maple_oak')))

qPCR$stake <- paste(
  str_pad(qPCR$Column, width = 2, side = 'left', pad = '0'), 
  str_pad(qPCR$Row, width = 2, side = 'left', pad = '0'), 
  sep = '-'
)

stakes <- left_join(stakes, qPCR %>% dplyr::select(stake, ITS_Copies))

# export all stake-level data ----
saveRDS(stakes, file = './data/stake_data.RData')
view(stakes)

# generate stand types summary table ----
# run one way ANOVA on list of predictors
# extract stand means and standard deviations

# create stake list
stake_list <- stakes[which(stakes$metagenomics == 'yes' & stakes$stand_type %in% c('pine', 'oak', 'maple_oak')),]$stake

variable_list <- c('pH', 'CN_ratio', 'N_percent', 'vwc_2026-06-15', 
                   'EM_basal_area_cm2_per_m2', 'EM_stems_per_m2',
                   'AM_basal_area_cm2_per_m2', 'AM_stems_per_m2', 
                   'herb_richness')

ANOVA_results_df = data.frame(
  Variable = character(),
  Pine = character(),
  Oak = character(),
  `Maple-oak` = character()
)


for (variable in variable_list) {
  my_stakes <- stakes[which(stakes$stake %in% stake_list),]
  stand_type = my_stakes %>% pull(stand_type)
  model <- aov(my_stakes %>% pull(variable) ~ stand_type - 1)
  model_ref <- aov(my_stakes %>% pull(variable) ~ stand_type)
  # compact letter display of general linear hypothesis test,
  # with linear function on multiple comparison procedures for stand type
  tukey_letters <- cld(glht(model, linfct = mcp(stand_type = 'Tukey')))
  ANOVA_results <- character()
  # calculate means and standard deviations for each stand type
  stand_type_mean_and_sd_ag <- aggregate(my_stakes %>% pull(variable) ~ stand_type, 
                                         FUN = function(x) c(mean = mean(x), sd = sd(x)))
  # convert aggregate to a dataframe
  stand_type_mean_and_sd <- as.data.frame(stand_type_mean_and_sd_ag$`my_stakes %>% pull(variable)`)
  # add back stand type
  stand_type_mean_and_sd$stand_type <- stand_type_mean_and_sd_ag$stand_type
  
  for (stand_type_i in c('pine', 'oak', 'maple_oak')) {
    # extract mean and sd
    mean = round(stand_type_mean_and_sd[
      which(stand_type_mean_and_sd$stand_type == stand_type_i),
    ]$mean, 2)
    sd = round(stand_type_mean_and_sd[
      which(stand_type_mean_and_sd$stand_type == stand_type_i),
    ]$sd, 2)
    # extract Tukey letter
    letter = unname(tukey_letters$mcletters$Letters[stand_type_i])
    # concatenate all into a string, bold if significant
    if (summary(model_ref)[[1]]$`Pr(>F)`[1] > 0.05) {
      result <- paste(mean, ' &plusmn; ', sd, '<sup>', letter, '</sup>', sep = '')
    }
    if (summary(model_ref)[[1]]$`Pr(>F)`[1] <= 0.05) {
      result <- paste('<b>', mean, ' &plusmn; ', sd, '<sup>', letter, '</sup></b>', sep = '')
    }
    ANOVA_results[stand_type_i] <- result
  }
  row <- data.frame(
    Variable = variable,
    Pine = ANOVA_results['pine'],
    Oak = ANOVA_results['oak'],
    `Maple-oak` = ANOVA_results['maple_oak']
  )
  ANOVA_results_df <- rbind(ANOVA_results_df, row)
}
rownames(ANOVA_results_df) <- NULL

ANOVA_results_df$Compartment <- c(rep('Soil', 4), rep('Plant', 5))

# make compartment the first column
ANOVA_results_df <- ANOVA_results_df %>% relocate(Compartment)

ANOVA_results_df$Variable <- c('pH', 'C:N ratio', 'Nitrogen (%)', 
                               'Volumetric water content (%)', 
                               'Ectomycorrhizal basal area (cm<sup>2</sup>/m<sup>2</sup>)',
                               'Ectomycorrhizal stem density (stems/m<sup>2</sup> )',
                               'Arbuscular mycorrhizal basal area (cm<sup>2</sup>/m<sup>2</sup>)',
                               'Arbuscular mycorrhizal stem density (stems/m<sup>2</sup> )',
                               'Herb richness'
)
names(ANOVA_results_df) <- c('Compartment', 'Variable', 'Pine', 'Oak', 'Maple-oak')


# kable table
stand_types_summary_table <- ANOVA_results_df %>%
  kable(
    format = 'html',
    escape = F,
    table.attr = 'background-color: white; margin: 0 auto;"',
    html_font = "Arial"
  ) %>%
  kable_paper(html_font = 'Arial') %>%
  row_spec(0:0, color = "black", background = "white") %>%
  row_spec(1:nrow(ANOVA_results_df), color = "black", background = "white")  %>%
  column_spec(column = 3, background = "rgba(221, 204, 119, 0.3)") %>%  # #DDCC77 at 70% opacity
  column_spec(column = 4, background = "rgba(170, 68, 153, 0.3)") %>%   # #AA4499 at 70% opacity
  column_spec(column = 5, background = "rgba(51, 34, 136, 0.3)") %>%    # #332288 at 70% opacity
  collapse_rows(columns = 1, valign = 'middle') %>%
  kable_styling(
    'bordered',  # can add bootstrap_options = c('striped', 'bordered') here if desired
    full_width = T, 
    position = 'center',
    font_size = 12
    )
save_kable(
  stand_types_summary_table, 
  file = './figs/MesoFun potential figures/table_stand_type_summary.png',
  zoom = 3)

# generate fungal diversity/relative abundance by stand type table----

# run one way ANOVA on list of predictors
# extract stand means and 95% confidence intervals
# in table: mean^tukey_letter, 95% CI [lower, upper] 

variable_list <- c('ITS_Copies',
  'saprotroph_OTU_richness', "saprotroph_relative_abundance",
  'plant_pathogen_OTU_richness', "plant_pathogen_relative_abundance",
  'EMF_OTU_richness', "EMF_relative_abundance",
  'AMF_OTU_richness'
  )




ANOVA_results_df = data.frame(
  Variable = character(),
  Pine = character(),
  Oak = character(),
  `Maple-oak` = character()
)

for (variable in variable_list) {
  my_stakes <- stakes[which(stakes$stake %in% stake_list),]
  stand_type = my_stakes %>% pull(stand_type)
  model <- aov(my_stakes %>% pull(variable) ~ stand_type - 1)
  model_ref <- aov(my_stakes %>% pull(variable) ~ stand_type)
  # compact letter display of general linear hypothesis test,
  # with linear function on multiple comparison procedures for stand type
  tukey_letters <- cld(glht(model, linfct = mcp(stand_type = 'Tukey')))
  ANOVA_results <- character()
  # calculate means and standard deviations for each stand type
  stand_type_mean_and_sd_ag <- aggregate(my_stakes %>% pull(variable) ~ stand_type, 
                                      FUN = function(x) c(mean = mean(x), sd = sd(x)))
  # convert aggregate to a dataframe
  
  stand_type_mean_and_sd <- as.data.frame(stand_type_mean_and_sd_ag$`my_stakes %>% pull(variable)`)
  # add back stand type
  stand_type_mean_and_sd$stand_type <- stand_type_mean_and_sd_ag$stand_type
  
  for (stand_type_i in c('pine', 'oak', 'maple_oak')) {
    # extract mean and sd
    mean = round(stand_type_mean_and_sd[
      which(stand_type_mean_and_sd$stand_type == stand_type_i),
      ]$mean, 2)
    sd = round(stand_type_mean_and_sd[
      which(stand_type_mean_and_sd$stand_type == stand_type_i),
      ]$sd, 2)
    # extract Tukey letter
    letter = unname(tukey_letters$mcletters$Letters[stand_type_i])
    # concatenate all into a string, bold if significant
    if (summary(model_ref)[[1]]$`Pr(>F)`[1] > 0.05) {
      result <- paste(mean, ' &plusmn; ', sd, '<sup>', letter, '</sup>', sep = '')
    }
    if (summary(model_ref)[[1]]$`Pr(>F)`[1] <= 0.05) {
      result <- paste('<b>', mean, ' &plusmn; ', sd, '<sup>', letter, '</sup></b>', sep = '')
    }
    ANOVA_results[stand_type_i] <- result
  }
  row <- data.frame(
    Variable = variable,
    Pine = ANOVA_results['pine'],
    Oak = ANOVA_results['oak'],
    `Maple-oak` = ANOVA_results['maple_oak']
  )
  ANOVA_results_df <- rbind(ANOVA_results_df, row)
}
rownames(ANOVA_results_df) <- NULL

ANOVA_results_df$Guild <- c(' ', rep('Saprotroph', 2), 
                            rep('Plant pathogen', 2), rep('Ectomycorrhizal', 2),
                            'Arbuscular mycorrhizal')

# make compartment the first column
ANOVA_results_df <- ANOVA_results_df %>% relocate(Guild)

# fix with desired names later
ANOVA_results_df$Variable <- c(
  'Fungal abundance (ITS2 copies)',
  'OTU richness', "Relative abundance (% ITS reads)",
  'OTU richness', "Relative abundance (% ITS reads)",
  'OTU richness', "Relative abundance (% ITS reads)" ,
  'OTU richness'
  )
names(ANOVA_results_df) <- c('Guild', 'Variable', 'Pine', 'Oak', 'Maple-oak')

# kable table
fungal_summary_table <- ANOVA_results_df %>%
  kable(
    format = 'html',
    escape = F,
    table.attr = 'background-color: white; margin: 0 auto;"',
    html_font = "Arial"
  ) %>%
  kable_paper(html_font = 'Arial') %>%
  row_spec(0:0, color = "black", background = "white") %>%
  row_spec(1:nrow(ANOVA_results_df), color = "black", background = "white")  %>%
  column_spec(column = 3, background = "rgba(221, 204, 119, 0.3)") %>%  # #DDCC77 at 70% opacity
  column_spec(column = 4, background = "rgba(170, 68, 153, 0.3)") %>%   # #AA4499 at 70% opacity
  column_spec(column = 5, background = "rgba(51, 34, 136, 0.3)") %>%    # #332288 at 70% opacity
  collapse_rows(columns = 1, valign = 'middle') %>%
  kable_styling(
    'bordered',  # can add bootstrap_options = c('striped', 'bordered') here if desired
    full_width = T, 
    position = 'center',
    font_size = 12
  ) 

save_kable(
  fungal_summary_table, 
  file = './figs/MesoFun potential figures/table_fungal_diversity_and_relative_abundance.png',
  zoom = 3)

# Investigate ITS copies
model = aov(ITS_Copies ~ stand_type, data = stakes[which(stakes$stake %in% stake_list),])
# Tukey letters
cld(glht(model, linfct = mcp(stand_type = 'Tukey')))
# Pairwise comparisons
summary(glht(model, linfct = mcp(stand_type = 'Tukey')))

# look for good maple stakes

my_stakes <- stakes[which(
  stakes$stand_type %in% c('pine', 'oak', 'maple_oak') &
    stakes$metagenomics == 'yes'),]

# 2026 VWC
summary(aov(`vwc_2026-06-15` ~ stand_type, data = my_stakes))
# EM basal area
summary(aov(EM_basal_area_cm2_per_m2 ~ stand_type, data = my_stakes))
# AM basal area
summary(aov(AM_basal_area_cm2_per_m2 ~ stand_type, data = my_stakes))
# AM stem density
summary(aov(AM_stems_per_m2 ~ stand_type, data = my_stakes))

# plant pathogen OTU richness
summary(aov(plant_pathogen_OTU_richness ~ stand_type, data = my_stakes))
# EMF OTU richness
summary(aov(EMF_OTU_richness ~ stand_type, data = my_stakes))
# AMF OTU richness
summary(aov(AMF_OTU_richness ~ stand_type, data = my_stakes))

# Export minimal stakes metadata for publishing
stakes_for_pub <- stakes[which(
  stakes$metagenomics == 'yes' & 
    stakes$stand_type != 'ash'),] %>%
  dplyr::select(col, row, x, y, stand_type, 
                VWC, CN_ratio, N_percent, C_percent, pH,
                AM_basal_area_cm2_per_m2, EM_basal_area_cm2_per_m2,
                AM_stems_per_m2, EM_stems_per_m2, 
                woody_richness, total_herb_cover, herb_richness, 
                ITS_Copies, ITS_OTU_richness,
                saprotroph_relative_abundance, saprotroph_OTU_richness,
                plant_pathogen_relative_abundance, plant_pathogen_OTU_richness,
                EMF_relative_abundance, EMF_OTU_richness,
                AMF_OTU_richness)
write_csv(stakes_for_pub, './data/published data/MesoFun/stake_data.csv')

