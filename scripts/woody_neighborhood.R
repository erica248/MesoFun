# woody neighborhood script

# load libraries
library(tidyverse)

#load data
census <- read_csv('./data/first_census.csv')
stakes <- read_csv('./data/stakes.csv')

# calculate woody neighborhood variables ----

# fn. forest_type_CI
# input: stake, forest_type
# output: crowding index for a given forest type
# i.e. sum (basal_area/distance) of each tree in radius 10m
forest_type_CI <- function(stake, forest_type) {
  # collect trees in a 10m radius using raw distance data
  stake_trees = census[which(
    census$stake == stake & 
      census$distance <= 10,
    census$forest_type == forest_type
  ),]
  score = 0
  if (dim(stake_trees)[1] > 0) {
    # sum (basal_area/distance) of each tree
    for (i in 1:dim(stake_trees)[1]) {
      score = score + stake_trees$basal_area[[i]]/stake_trees$distance[[i]]
    }
  }
  return(score)
}

# apply the function to get crowding scores for oak
stakes$oak_crowding_index <- sapply(stakes$stake, forest_type_CI, forest_type = 'relictual oak')

# fn. forest_type_percent_basal_area
# input: stake, forest_type
# output: percent basal area for given forest type 10m around stake
forest_type_percent_basal_area <- function(stake, forest_type) {
  # collect trees in a 10m radius using raw distance data
  stake_trees = census[which(
    census$stake == stake & 
      census$distance <= 10,
  ),]
  stake_forest_type_trees = stake_trees[which(stake_trees$forest_type == forest_type),]
  percent = sum(stake_forest_type_trees$basal_area)/sum(stake_trees$basal_area)
  return(percent)
}
stakes$oak_percent_basal_area <- sapply(stakes$stake, forest_type_percent_basal_area, forest_type = 'relictual oak')

# export the updated stakes csv as stakes_with_crowding_indices
write_csv(stakes, './data/stakes_with_crowding_indices.csv')
