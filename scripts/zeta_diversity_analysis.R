# load libraries ----
library(zetadiv)
library(ggplot2)
library(tidyverse)
#library(simba) # distance decay diffslope2 function
library(gridExtra) # for plotting ggplot facets

# load data ----

# load first census data
raw_first_census_df <- read_csv('./data/first_census.csv')

# load mycorrhizal type data
myco_type <- read_csv('./data/speciesList2023_ed.csv')

# subset data ----

# subset for only live trees
first_census_df <- raw_first_census_df[which(raw_first_census_df$state == 'L'),]
# change all Crataegus spp. to Crategus chrysocarpa to keep them in the dataset
first_census_df$latin_name[which(first_census_df$latin_name == 'Crataegus spp.')] <- 'Crataegus chrysocarpa'
# prune unknown species and genera-level assignments
latin_names = sort(unique(first_census_df$latin_name))
latin_names = latin_names[! latin_names %in% c('unknown', 'Populus spp.', 'Acer spp.', 'Quercus spp.', 'Fraxinus spp.')]
first_census_df <- first_census_df[which(first_census_df$latin_name %in% latin_names),]
# remove dead trees
first_census_df <- first_census_df[which(first_census_df$state == 'L'),]
# see which species are present in the dataset
unique(first_census_df$latin_name)

# modify data ----
# generate presence absence data frame ----

# define the grid size and the number of quadrats
plot_size_x = 400
plot_size_y = 400
quadrant_size <- 20
grid_size_x <- plot_size_x / quadrant_size  # Number of quadrats along x-axis
grid_size_y <- plot_size_y / quadrant_size  # Number of quadrats along y-axis

# create a matrix to store species presence (0 for absence, 1 for presence)
presence_absence_matrix <- matrix(0, nrow = grid_size_x * grid_size_y, ncol = length(latin_names))

# assign trees to quadrats using modulus operations
for (i in 1:nrow(first_census_df)) {
  tree <- first_census_df[i, ]
  
  # find the quadrat indices based on x and y coordinates using modulus (integer division)
  quadrat_index_x <- floor(tree$x / quadrant_size) + 1
  quadrat_index_y <- floor(tree$y / quadrant_size) + 1
  
  # find the index of the quadrat in the grid
  quadrat_index <- (quadrat_index_x - 1) * grid_size_y + quadrat_index_y
  
  # mark the species presence in the matrix (set to 1 for this species in this quadrat)
  latin_name_column_index <- which(latin_names == tree$latin_name)
  if (quadrat_index %in% 1:400) {
    presence_absence_matrix[quadrat_index, latin_name_column_index] <- 1
  }
}

# convert the presence-absence matrix to a data frame with quadrat coordinates
# create quadrat center coordinates data frame
quadrat_centers <- expand.grid(
    y = seq(10, 390, by = quadrant_size),
    x = seq(10, 390, by = quadrant_size)
)

# combine the quadrat centers with the species presence data
coordinate_presence_absence_df <- data.frame(quadrat_centers$x, quadrat_centers$y, presence_absence_matrix)
# add column names for coordinates and species names
colnames(coordinate_presence_absence_df) <- c("x", "y", latin_names)

# extract data for zetadiv functions ----

# extract the coordinates of the plots
coordinate_df <- coordinate_presence_absence_df[,c('x', 'y')]
# extract a species presence absence matrix
presence_absence_df <- coordinate_presence_absence_df[,latin_names]


# zeta diversity decline ----

# ensure the same random data is generated each time
set.seed(1)

# calculate expected value of zeta diversity
# set sd.correct = F since data is on a continuous grid
zeta_decline_ex <- Zeta.decline.ex(presence_absence_df, 
                                        orders = 1:50, sd.correct = F)
# object of class lm
zeta_decline_exponential_model <- zeta_decline_ex$zeta.exp

# Zeta.decline.mc: Computes zeta diversity
# for a range of orders (number of assemblages or sites), 
# using combinations of sampled sites, 
# and fits the decline to an exponential and a power law relationship

# NON = number of species in common only counted for nearest neighbors
# FPO = vector with coordinates of fixed point origin
    # zeta_1 is number of species in closest site to FPO
    # zeta_2 is number of species in 2 closest sites to FPO
# DIR = T/F zeta diversity computed with directed nearest neighbors from FPO
# sam = how many samples should be used to compute the expected
# zeta diversity 
# Normalised zeta is useful for comparing communities with large differences 
# in richness, or where richness-independent patterns of turnover are of
# interest

# since data is from a continuous grid, set sd.correct to F and 
# use nearest neighbors scheme to calculate zeta diversity of order i
# for the i-1 nearest quadrats (rather than random quadrats)
zeta_diversity_decline_NON <- Zeta.decline.mc(
    presence_absence_df, coordinate_df, orders = 1:50, 
    sam = 1000, sd.correct = F, NON = T, DIR = F, FPO = NULL
    )
# Interpretation: zeta decline following a nearest neighbor (quadrat) scheme
# closely follows a power law relationship (zeta_i = c*i^{-d})
# and the retention rate/zeta component ratio increases with zeta order
# indicating niche differentiation processes are at play, or the community
# is competitively structured

# check assumptions of the power law model
plot(zeta_diversity_decline_NON$zeta.pl)
# check assumptions of the exponential model
plot(zeta_diversity_decline_NON$zeta.exp)


zeta_diversity_decline_ALL <- Zeta.decline.mc(
    presence_absence_df, coordinate_df, orders = 1:50, 
    sam = 1000, sd.correct = F, NON = F, DIR = F, FPO = NULL
    )
# Interpretation: zeta decline following a random sampling (quadrat combination) scheme
# does not exhibit the clear power law relationship of the nearest neighbor scheme
# the zeta component ratio/retention rate is still not quite constant
# exponential zeta diversity decline (zeta_i = a*e^{-b*i}) 
# and constant zeta component ratio
# indicate stochastic/random community assembly (null model)

# check assumptions of the power law model
plot(zeta_diversity_decline_ALL$zeta.pl)
# check assumptions of the exponential model
plot(zeta_diversity_decline_ALL$zeta.exp)


tree_zeta_decline_df <- data.frame(
    zeta_order = 1:50,
    expected_zeta = zeta_decline_ex$zeta.val,
    average_zeta_NON = zeta_diversity_decline_NON$zeta.val,
    average_zeta_ALL = zeta_diversity_decline_ALL$zeta.val,
    retention_rate_NON = c(NA, zeta_diversity_decline_NON$ratio),
    retention_rate_ALL = c(NA, zeta_diversity_decline_ALL$ratio)
)

ggplot(tree_zeta_decline_df) +
    geom_point(aes(zeta_order, expected_zeta)) +
    geom_point(aes(zeta_order, average_zeta_NON), color = '#4a4aea') +
    geom_point(aes(zeta_order, average_zeta_ALL), color = '#e636d8')
# Interpretation: 

ggplot(tree_zeta_decline_df) +
  geom_point(aes(zeta_order, retention_rate_NON), color = '#4a4aea') +
  geom_point(aes(zeta_order, retention_rate_ALL), color = '#e636d8')
# Interpretation: the retention rate is the ratio ζi/ ζi-1,
# which quantifies the proportion of species that
# are retained in additional samples
# our elbow is at about zeta order 5, after which most species are retained
# much earlier than for the birds
# - probably more interesting if we had comparison forestGEO plots


# zeta diversity decline by mycorrhizal type
AM_species <- intersect(myco_type$latin_name[which(myco_type$mycorrhizal_type == 'AM')], latin_names)
EM_species <- intersect(myco_type$latin_name[which(myco_type$mycorrhizal_type == 'EM')],latin_names)

AM_presence_absence_df <- presence_absence_df[,AM_species]
EM_presence_absence_df <- presence_absence_df[,EM_species]

EM_zeta_diversity_decline_NON <- Zeta.decline.mc(
  EM_presence_absence_df, coordinate_df, orders = 1:50, 
  sam = 1000, sd.correct = F, NON = T, DIR = F, FPO = NULL
)
EM_zeta_diversity_decline_ALL <- Zeta.decline.mc(
  EM_presence_absence_df, coordinate_df, orders = 1:50, 
  sam = 1000, sd.correct = F, NON = F, DIR = F, FPO = NULL
)
AM_zeta_diversity_decline_NON <- Zeta.decline.mc(
  AM_presence_absence_df, coordinate_df, orders = 1:50, 
  sam = 1000, sd.correct = F, NON = T, DIR = F, FPO = NULL
)
AM_zeta_diversity_decline_ALL <- Zeta.decline.mc(
  AM_presence_absence_df, coordinate_df, orders = 1:50, 
  sam = 1000, sd.correct = F, NON = F, DIR = F, FPO = NULL
)

mycorrhizal_type_tree_zeta_decline_df <- data.frame(
  zeta_order = 1:50,
  EM_zeta_NON = EM_zeta_diversity_decline_NON$zeta.val,
  EM_zeta_ALL = EM_zeta_diversity_decline_ALL$zeta.val,
  AM_zeta_NON = AM_zeta_diversity_decline_NON$zeta.val,
  AM_zeta_ALL = AM_zeta_diversity_decline_ALL$zeta.val,
  EM_retention_rate_NON = c(NA, EM_zeta_diversity_decline_NON$ratio),
  AM_retention_rate_NON = c(NA, AM_zeta_diversity_decline_NON$ratio)
)

ggplot(mycorrhizal_type_tree_zeta_decline_df) +
  geom_point(aes(zeta_order, EM_zeta_NON), color = '#00441B') +
  geom_point(aes(zeta_order, EM_zeta_ALL), color = '#B5DE2B') +
  geom_point(aes(zeta_order, AM_zeta_NON), color = '#08306B') +
  geom_point(aes(zeta_order, AM_zeta_ALL), color = '#6BAED6') + 
  theme_minimal()

ggplot(mycorrhizal_type_tree_zeta_decline_df) +
  geom_point(aes(zeta_order, EM_retention_rate_NON), color = 'red') +
  geom_point(aes(zeta_order, AM_retention_rate_NON), color = 'blue')

