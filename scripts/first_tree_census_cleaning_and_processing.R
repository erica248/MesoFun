# clean and process first census data

# This script cleans census data, adds needed columns,
# and subsets census data for later analyses

# clean and add new columns to census data:
# loads the raw first census data from summer24_fin.csv,
# cleans up missing values and duplicates, corrects species codes,
# adds columns myco_type, latin_name, genus, basal_area, stem_sprout,
# size_class, and forest_type and exports this data as first_census.csv.

# size classes are assigned with
# saplings in <10cm DBH
# adults in >=10cm DBH
# Because Ostrya virginiana is a small tree,
# the adult classification cutoff was lowered to 5cm DBH for this species

# Note that Acer saccharum and Ulmus americana
# had fewer than 20% adults at this cutoff

# this data is used in the tree_census_spatial_analysis script

# subset census data:
# The first census data is subsetted to include only
# living trees with known species ID.
# Pines are also excluded as there are few saplings.

# this data is exported as first_census_subset_data.csv for use in
# Delavaux_per_capita_sapling_density and Delavaux_visualization_and_GAM_models scripts



# load libraries ----
library(readr)
library(tidyverse)
library(ggplot2)
library(gridExtra)
library(purrr)

# read in data ----
census_raw <- read_csv("./data/tree_census/summer24_fin.csv")
woody_species_data <- read_csv('./data/woody_species_data.csv')

# clean data ----

# add species names from comments
species_list <- unique(woody_species_data$species_code)
species_list <- species_list[!is.na(species_list)]
species_list <- species_list[species_list != 'UNKN']
census_raw <- census_raw %>%
  mutate(
    # If the Comment is a valid species name, overwrite species_code
    Species.Name = if_else(Comment %in% species_list, Comment, Species.Name)
  ) %>%
  # correct other species codes
  mutate(
    Species.Name = case_when(
      Species.Name == "ASCA" ~ "ACSA",  # Fix ASCA to ACSA
      Species.Name == "SACA" ~ "ACSA",  # Fix SACA to ACSA
      Species.Name == 'VIAM' ~ 'VIOP', # Viburnum opulis var. americanum is virtually undistinguishable from V. opulis var. opulus
      TRUE ~ Species.Name  # keep everything else unchanged
    ),

  )
# Excel read in stakes as dates, so we remake with row and col values
census_raw$Stake <- paste(
  str_pad(census_raw$col, width = 2, side = 'left', pad = '0'), 
  str_pad(census_raw$row, width = 2, side = 'left', pad = '0'), 
  sep = '-'
)

# more species codes fixes
# Merge CR with CRXX and UNKP with UNKN
census_raw$Species.Name[census_raw$Species.Name == "CR"] <- "CRXX"
census_raw$Species.Name[census_raw$Species.Name == "UNKP"] <- "UNKN"

# RENAME COLS AND DELETE UNECESSARY COLS
census <- census_raw %>%
  dplyr::select(
    stand = Stand.,
    day = Day,
    month = Month,
    year = Year,
    tree_id = Tree.Id,
    species_code = Species.Name,
    dbh = DBH..cm.,
    state = State,
    multi = Multi,
    multi_id = Multi.Id,
    genus = Genus,
    row_raw = row,
    col_raw = col,
    stake_raw = Stake,
    y = ynew,
    x = xnew,
    distance_raw = Distance..cm.,
    note = Comment
  ) %>%
  # remove duplicated rows
  distinct() %>%
  # convert cm to m for coordinates
  mutate(
    x = x/100,
    y = y/100
  )

# REMOVE MISSING VALUES
# observe missing values
colSums(is.na(census))

# inspect missing coordinates
census %>%
  filter(is.na(x) | is.na(y))

# check if distance and azimuth are available for the missing coordinate rows
census_raw %>%
  filter(Tree.Id %in% census$tree_id & (is.na(xnew) | is.na(ynew))) %>%
  dplyr::select(Tree.Id, Species.Name, DBH..cm., Stand., Distance..cm., Azimuth)

# remove missing values
census <- census %>%
  filter(!tree_id %in% c("18-0837", "12-0193", "08-1331"))

# data prep ----

# add col for latin_name ----
# fn. latin_name
# input: species code
# output: latin name
species_code_to_latin_name <- function(species_code) {
    ifelse(species_code %in% woody_species_data$species_code, 
        woody_species_data[which(woody_species_data$species_code == species_code),]$latin_name,
        'unknown'
    )
}
 # apply the function to the species_code column of census
census$latin_name <- unlist(
    unname(
        sapply(census$species_code, species_code_to_latin_name)
)
)

# add a col for genus ----
# using the word function from stringr package to extract the first word
census$genus <- unlist(lapply(census$latin_name, word))

# add col for family ----
# fn. family
# input: species code
# output: family
family <- function(species_code) {
  ifelse(species_code %in% woody_species_data$species_code, 
         woody_species_data[which(woody_species_data$species_code == species_code),]$family,
         'unknown'
  )
}
# apply the function to the species_code column of census
census$family <- unlist(
  unname(
    sapply(census$species_code, family)
  )
)

# add a column to census for mycorrhizal_type:
# create a function that takes
# input: species_code
# output: mycorrhizal_type
species_code_to_mycorrhizal_type <- function(species_code) {
    ifelse(species_code %in% woody_species_data$species_code, 
        woody_species_data[which(woody_species_data$species_code == species_code),]$mycorrhizal_type,
        'unknown'
    )
}
# apply the function to species codes in the census data
census$mycorrhizal_type <- unlist(
    unname(
        sapply(census$species_code, species_code_to_mycorrhizal_type)
)
)

# add a column to census for basal_area ----
# create a function to calculate the basal area of each tree from the DBH
DBH_to_basal_area <- function(DBH) {
    pi*(DBH/2)^2
}
# apply the DBH_to_basal area function to the DBH col of census
census$basal_area <- unlist(lapply(census$dbh, DBH_to_basal_area))

# add a col for forest type ----
# fn. forest_type: takes species and converts it to a more generalized forest type
# input: species_code
# output: forest_type
forest_type <- function(species_code) {
  # define the forest types
  mapping_list <- list(
    `Pinus` = c("PIRE", "PIST"),
    `Quercus` = c("QURU", "QUMA", "QUXX"),
    `Acer or Tilia` = c("ACRU", "ACSA", "ACXX", "TIAM"),
    `Fraxinus or Ulmus` = c("ULAM", "FRXX", "FRNI", "FRPE"),
    `Populus or Betula` = c("POXX", "POGR", "POTR", "BEPA", "BEAL"),
    `shrubs and small trees` = c("ACSP", "ALIN", "CORU", "CRCH", 
                                 "CRXX", "PRSE", "PRVI", "VIAM",
                                 "VIRA", "CACA", "COAL", "COCO", "OSVI")
  )
  for (forest_type in names(mapping_list)) {
    if (species_code %in% mapping_list[[forest_type]]) {
      return(forest_type)
    }
  }
  # if not found in any category, return 'other'
  return('other')
}
# apply the function
census$forest_type <- sapply(census$species_code, forest_type)

# mark stem sprouts ----

# compute max DBH for multistem individuals
max_dbh_multistem <- census %>%
  filter(multi == "YES") %>%
  group_by(tree_id) %>%
  summarise(
    max_dbh = max(dbh, na.rm = TRUE), 
    .groups = "drop"
  )

# add stem_sprout column
census <- census %>%
  # combine both data frames, keeping all rows in census
  left_join(max_dbh_multistem, by = "tree_id") %>%
  mutate(
    stem_sprout = ifelse(multi == "YES" & dbh < max_dbh, TRUE, FALSE)
  ) %>%
  # remove max_dbh column
  dplyr::select(-max_dbh)

# Count stem sprouts by genus
#stem_sprout_counts <- census %>%
#   filter(stem_sprout == TRUE) %>%
#   group_by(genus) %>%
#   summarise(n_sprouts = n(), .groups = "drop")
#view(stem_sprout_counts)

# add size class column ----
census <- mutate(census,
                 size_class = ifelse(
                   latin_name == 'Ostrya virginiana', # since OSVI is a small tree 
                   ifelse(dbh < 5, 'sapling', 'adult'),
                   ifelse(dbh < 10, 'sapling', 'adult')
                 )
)
# add mycorrhizal_type_size_class column ----
census$mycorrhizal_type_size_class <- as.factor(
  str_c(
    census$mycorrhizal_type, census$size_class, sep = '_'
  )
)

# add stake column that assigns tree to the nearest stake ----
# (rather than the stake it was measured from)

# fn. col: given tree x,y-coordinate, returns nearest col
col <- function(x) {
  round(x/20, digits = 0)
}
# fn. row: given tree x,y-coordinate, returns nearest row
row <- function(y) {
  round(y/20, digits = 0)
}

# apply to the data frame
census$col <- sapply(census$x, col)
census$row <- sapply(census$y, row)
census$stake <- paste(
  str_pad(census$col, width = 2, side = 'left', pad = '0'), 
  str_pad(census$row, width = 2, side = 'left', pad = '0'), 
  sep = '-'
)
# add distance to nearest stake
# fn. distance
distance <- function(col, row, x, y) {
  stake_x = col*20
  stake_y = row*20
  x_rel = x - stake_x
  y_rel = y - stake_y
  distance = sqrt(x_rel**2+y_rel**2)
  return(distance)
}

census$distance <- mapply(distance, census$col, census$row, census$x, census$y)

# export final cleaned data frame
write_csv(census, './data/tree_census/first_census.csv')



# final species list ----
# prune 
    # shrubs
    # genus-level identifications
    # prune pines as there are very few saplings
    # unknowns
final_species_list <- c("Acer rubrum", "Acer saccharum", "Betula papyrifera",
    "Fraxinus nigra", "Fraxinus pennsylvanica", "Ostrya virginiana", 
    "Populus grandidentata", "Populus tremuloides",
    "Quercus macrocarpa", "Quercus rubra", "Tilia americana", "Ulmus americana")
final_species_code_list <- c("ACRU", "ACSA", "BEPA",
    "FRNI", "FRPE", "OSVI", "POGR", "POTR",
    "QUMA", "QURU", "TIAM", "ULAM")

# calculate percent removed from final species list
#final_species_census <- census[
#    which(census$latin_name %in% final_species_list),
#    ]
#(dim(census)[1] - dim(final_species_census)[1])/dim(census)[1]*100

# exclude dead stems, calculate % stems removed
#live_census <- census[which(census$state == 'L'),]
#(dim(census)[1] - dim(live_census)[1])/dim(census)[1]*100

# calculate percent removed after final species selection AND
# removal of dead species
subset_census <- census[which(
    (census$latin_name %in% final_species_list & census$state == 'L')
    ),]
#(dim(census)[1] - dim(subset_census)[1])/dim(census)[1]*100

# create a function that takes
# input: species
# output: percent 'adult' conspecific with 10cm DBH cutoff
species_to_percent_adult_conspecific <- function(my_species) {
    dim(subset_census[which(subset_census$latin_name == my_species &
    subset_census$size_class == 'adult'),])[1]/
    dim(subset_census[which(subset_census$latin_name == my_species),])[1]*100
}
# apply the function to the final list of species
species_percent_adult_conspecific_list <- sapply(final_species_list, species_to_percent_adult_conspecific)
#view(sort(species_percent_adult_conspecific_list))

final_census <- census[which(
    (census$latin_name %in% final_species_list & census$state == 'L')
    ),]
# export final census
write_csv(final_census, './data/tree_census/first_census_subset_data.csv')

view(final_census[,c('x', 'y', 'col_raw', 'row_raw', 'stake_raw', 'col', 'row', 'stake')])
