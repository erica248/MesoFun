# B Itasca ForestGEO conspecific and conmycorrhizal density dependence analysis

# call libraries ----
library(tidyverse)
library(mgcv) # for GAM
library(ggplot2)
library(purrr)
library(spatstat) # for spatial statistics

# load data ----
# load Itasca ForestGEO census data
census_raw <- read_csv('summer24_fin.csv')

# load mycorrhizal type data from Talia
myco_type <- read_csv('speciesList2023_ed.csv')

# data prep ----

# extract species code, the x-coordinate, the y-coordinate, 
# the DBH, and status (alive or dead), from Itasca ForestGEO census
# remove NAs
census_vars <- c('Species.Name', 'DBH..cm.', 'State', 'xnew', 'ynew')
census <- census_raw[-which(census_raw$xnew %in% c(NA, NaN)),census_vars]

# create a new column in census with latin names - latin_name:
# create a function with
# input: species code
# output: latin name
species_code_to_latin_name <- function(species_code) {
    ifelse(species_code %in% myco_type$Species.Name, 
        myco_type[which(myco_type$Species.Name == species_code),]$Binomial,
        'unknown'
    )
}
 # apply the function to the Species.Name column of census
census$latin_name <- unlist(
    unname(
        sapply(census$Species.Name, species_code_to_latin_name)
)
)

# add a column to census for genus from the latin names:
# using the word function from stringr package to extract the first word
census$genus <- unlist(lapply(census$latin_name, word))

# add a column to census for mycorrhizal_type:
# create a function that takes
# input: species_code
# output: mycorrhizal_type
species_code_to_mycorrhizal_type <- function(species_code) {
    ifelse(species_code %in% myco_type$Species.Name, 
        myco_type[which(myco_type$Species.Name == species_code),]$mycoType,
        'unknown'
    )
}
# apply the function to species codes in the census data
census$mycorrhizal_type <- unlist(
    unname(
        sapply(census$Species.Name, species_code_to_mycorrhizal_type)
)
)

# add a column to census for basal_area:
# create a function to calculate the basal area of each tree from the DBH
DBH_to_basal_area <- function(DBH) {
    pi*(DBH/2)^2
}
# apply the DBH_to_basal area function to the DBH col of census
census$basal_area <- unlist(lapply(census$DBH..cm., DBH_to_basal_area))

#export census for use in updates
write_csv(census, 'first_census.csv')

# exclude dead stems, calculate % stems removed
live_census <- census[which(census$State == 'L'),]
#(dim(census)[1] - dim(live_census)[1])/dim(census)[1]*100

# DETERMINE FINAL SPECIES LIST ----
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
final_species_census <- census[
    which(census$latin_name %in% final_species_list),
    ]
#(dim(census)[1] - dim(final_species_census)[1])/dim(census)[1]*100

# calculate percent removed after final species selection AND
# removal of dead species
final_census <- census[which(
    (census$latin_name %in% final_species_list & census$State == 'L')
    ),]
#(dim(census)[1] - dim(final_census)[1])/dim(census)[1]*100

# CREATE SIZE CLASSES ----
# classify saplings as stems < 10 cm DBH and all other stems as adults:
# if < 20% of stems of a species are classified as adults,
# lower the cutoff to 5cm DBH

# add a size_class column to final_census
# saplings < 10cm DBH
# adults > 10cm DBH
final_census <- mutate(final_census,
    size_class = ifelse(DBH..cm. < 10, 'sapling', 'adult')
)

# determine which species do not meet 20% adult cutoff
# create a function that takes
# input: species
# output: percent 'adult' conspecific with 10cm DBH cutoff
species_to_percent_adult_conspecific <- function(my_species) {
    dim(final_census[which(final_census$latin_name == my_species &
    final_census$size_class == 'adult'),])[1]/
    dim(final_census[which(final_census$latin_name == my_species),])[1]*100
}
# apply the function to the list of species
species_percent_adult_conspecific_list <- sapply(final_species_list, species_to_percent_adult_conspecific)

# determine which species have insufficient abundances of adult conspecifics 
# with the 10cm DBH cutoff
species_with_lower_cutoff <- names(which(species_percent_adult_conspecific_list<20))
# move Acer saccharum, Ostrya virginiana, and Ulmus americana cutoff to 5cm DBH
final_census <- mutate(final_census,
    size_class = ifelse(
        latin_name %in% species_with_lower_cutoff, 
        ifelse(DBH..cm. < 5, 'sapling', 'adult'),
        ifelse(DBH..cm. < 10, 'sapling', 'adult')
    )
)
# recreate the function with the new final_census size_classes
species_to_percent_adult_conspecific <- function(my_species) {
    dim(final_census[which(final_census$latin_name == my_species &
    final_census$size_class == 'adult'),])[1]/
    dim(final_census[which(final_census$latin_name == my_species),])[1]*100
}
# apply the function to the final list of species
species_percent_adult_conspecific_list <- sapply(final_species_list, species_to_percent_adult_conspecific)
#view(sort(species_percent_adult_conspecific_list))

# CALCULATE PER CAPITA SAPLING AND ADULT DENSITY ----

# try doing the same thing with summarise
# need to get adult and sapling in separate columns - long
per_capita_sapling_density_df2 <- final_census %>%
    group_by(species, quadrat, size_class) %>%
    summarise(
        stem_density = n()
    )
# create sapling density function
# input: x_bounds, y_bounds, species code
# output: number of saplings in quadrat
sapling_density_function <- function(x_1, x_2, y_1, y_2, species_i) {
    # determine number of saplings of species_i in defined quadrat
    sapling_quadrat <- final_census %>%
        filter(
            size_class == 'sapling',
            Species.Name == species_i,
            between(xnew, x_1, x_2) &
            between(ynew, y_1, y_2)
            )
    return(
        dim(sapling_quadrat)[1]
        )
}

# create conspecific adult density function
# input: x_bounds, y_bounds, species code
# output: number of conspecific adults in quadrat
conspecific_adult_density_function <- function(x_1, x_2, y_1, y_2, species_i) {
    # determine number of adults of species_i in defined quadrat
    adult_quadrat <- final_census %>%
    filter(
        size_class == 'adult',
        Species.Name == species_i,
        between(xnew, x_1, x_2) &
        between(ynew, y_1, y_2) 
        )
    return(dim(adult_quadrat)[1])
}

# create heterospecific adult density function
# input: x_bounds, y_bounds, species code
# output: number of heterospecific adults in quadrat
heterospecific_adult_density_function <- function(x_1, x_2, y_1, y_2, species_i) {
    # determine number of NON-species_i adults in defined quadrat
    adult_quadrat <- final_census %>%
        filter(
            size_class == 'adult',
            Species.Name != species_i,
            between(xnew, x_1, x_2) &
                between(ynew, y_1, y_2) 
        )
    return(dim(adult_quadrat)[1])
}

# create conmycorrhizal adult density function
# input: x_bounds, y_bounds, species code
# output: number of conmycorrhizal adults in quadrat
conmycorrhizal_adult_density_function <- function(x_1, x_2, y_1, y_2, species_i) {
    # determine species mycorrhizal type
    mycorrhizal_type_i = species_code_to_mycorrhizal_type(species_i)
    # determine adult density of species_i in defined quadrat
    conmycorrhizal_adult_quadrat <- final_census %>%
    filter(
        size_class == 'adult',
        mycorrhizal_type == mycorrhizal_type_i,
        between(xnew, x_1, x_2) &
        between(ynew, y_1, y_2) 
        )
    return(dim(conmycorrhizal_adult_quadrat)[1])
    }

# create conmycorrhizal heterospecific adult density function
# input: x_bounds, y_bounds, species code
# output: number of conmycorrhizal heterospecific adults in quadrat
conmycorrhizal_heterospecific_adult_density_function <- function(x_1, x_2, y_1, y_2, species_i) {
    # determine species mycorrhizal type
    mycorrhizal_type_i = species_code_to_mycorrhizal_type(species_i)
    # determine adult density of species_i in defined quadrat
    conmycorrhizal__heterospecific_adult_quadrat <- final_census %>%
    filter(
        size_class == 'adult',
        mycorrhizal_type == mycorrhizal_type_i,
        Species.Name != species_i,
        between(xnew, x_1, x_2) &
        between(ynew, y_1, y_2) 
        )
    return(dim(conmycorrhizal__heterospecific_adult_quadrat)[1])
    }

# generate a dataframe with all combinations of quadrat bounds and species
x_1 = seq(0,38000,2000)
y_1 = seq(0,38000,2000)
per_capita_sapling_density_df <- expand.grid(x_1 = x_1, y_1 = y_1, species_code = final_species_code_list)
per_capita_sapling_density_df$x_2 <- per_capita_sapling_density_df$x_1 + 2000
per_capita_sapling_density_df$y_2 <- per_capita_sapling_density_df$y_1 + 2000
# add mycorrhizal type column
per_capita_sapling_density_df$mycorrhizal_type <- sapply(
    per_capita_sapling_density_df$species_code,
    species_code_to_mycorrhizal_type
    )
# apply sapling_density_function
per_capita_sapling_density_df$sapling_density <- mapply(
    sapling_density_function,
    per_capita_sapling_density_df$x_1,
    per_capita_sapling_density_df$x_2,
    per_capita_sapling_density_df$y_1,
    per_capita_sapling_density_df$y_2,
    per_capita_sapling_density_df$species_code
    )
# apply conspecific_adult_density_function
per_capita_sapling_density_df$conspecific_adult_density <- mapply(
    conspecific_adult_density_function,
    per_capita_sapling_density_df$x_1,
    per_capita_sapling_density_df$x_2,
    per_capita_sapling_density_df$y_1,
    per_capita_sapling_density_df$y_2,
    per_capita_sapling_density_df$species_code
    )
# apply heterospecific_adult_density_function
per_capita_sapling_density_df$heterospecific_adult_density <- mapply(
    heterospecific_adult_density_function,
    per_capita_sapling_density_df$x_1,
    per_capita_sapling_density_df$x_2,
    per_capita_sapling_density_df$y_1,
    per_capita_sapling_density_df$y_2,
    per_capita_sapling_density_df$species_code
)
# apply conmycorrhizal_adult_stem_density_function
per_capita_sapling_density_df$conmycorrhizal_adult_density <- mapply(
    conmycorrhizal_adult_density_function,
    per_capita_sapling_density_df$x_1,
    per_capita_sapling_density_df$x_2,
    per_capita_sapling_density_df$y_1,
    per_capita_sapling_density_df$y_2,
    per_capita_sapling_density_df$species_code
    )
# apply conmycorrhizal_heterospecific_adult_stem_density_function
per_capita_sapling_density_df$conmycorrhizal_heterospecific_adult_density <- mapply(
    conmycorrhizal_heterospecific_adult_density_function,
    per_capita_sapling_density_df$x_1,
    per_capita_sapling_density_df$x_2,
    per_capita_sapling_density_df$y_1,
    per_capita_sapling_density_df$y_2,
    per_capita_sapling_density_df$species_code
)

# calculate per_capita sapling densities
per_capita_sapling_density_df <- per_capita_sapling_density_df %>%
    mutate(
        conspecific_per_capita_sapling_density = sapling_density/conspecific_adult_density,
        conmycorrhizal_per_capita_sapling_density = sapling_density/conmycorrhizal_adult_density,
        conmycorrhizal_heterospecific_per_capita_sapling_density = sapling_density/conmycorrhizal_heterospecific_adult_density,
    ) %>%
    # remove plots with saplings but no adults and adults but no saplings
    # adults - all species
    # saplings - focal species
    filter(
        conspecific_per_capita_sapling_density != 'Inf',
        conspecific_per_capita_sapling_density != 0,
        conmycorrhizal_per_capita_sapling_density != 'Inf',
        conmycorrhizal_per_capita_sapling_density != 0,
        conmycorrhizal_heterospecific_per_capita_sapling_density != 'Inf',
        conmycorrhizal_heterospecific_per_capita_sapling_density != 0
    )

# Remove species for which saplings and adults co-occur
# in fewer than 10 quadrats (out of 400 quadrats)

# create species_sample_size_function
# input: species_code
# output: how many quadrats saplings and adults of species co-occur
species_sample_size_function <- function(species_code_i) {
    df = per_capita_sapling_density_df[which(per_capita_sapling_density_df$species_code == species_code_i),]
    dim(df)[1]
}
# apply to species code list
species_sample_size_list <- sapply(final_species_code_list, species_sample_size_function)

# create list of species with adults and saplings co-occurring in > 10 plots
co_occurring_species <- names(species_sample_size_list[which(species_sample_size_list>10)])

per_capita_sapling_density_df <- per_capita_sapling_density_df[
    which(per_capita_sapling_density_df$species_code %in% co_occurring_species),
    ]

# export data
write_csv(per_capita_sapling_density_df, 'per_capita_sapling_density_data.csv')

# PLOT ----
# per capita sapling density by conspecific adult density
# by species
ggplot(per_capita_sapling_density_df) + 
aes(conspecific_adult_density, log(conspecific_per_capita_sapling_density), 
    col = species_code) +
geom_jitter(alpha = 0.25) +
geom_smooth(method = 'lm', se = F)

# per capita sapling density by conspecific adult density
# by mycorrhizal type
ggplot(per_capita_sapling_density_df) + 
aes(conspecific_adult_density, log(conspecific_per_capita_sapling_density), 
col = mycorrhizal_type) +
geom_jitter(alpha = 0.25) +
geom_smooth(method = 'lm', se = F)

# per capita sapling density by conmycorrhizal adult density
# by species
ggplot(per_capita_sapling_density_df) + 
aes(conmycorrhizal_adult_density, log(conmycorrhizal_per_capita_sapling_density),
col = species_code) +
geom_jitter(alpha = 0.25) +
geom_smooth(method = 'lm', se = F)

# per capita sapling density by conmycorrhizal adult density
# by mycorrhizal type
ggplot(per_capita_sapling_density_df) + 
aes(conmycorrhizal_adult_density, log(conmycorrhizal_per_capita_sapling_density),
col = mycorrhizal_type) +
geom_jitter(alpha = 0.25) +
geom_smooth(method = 'lm', se = F)

# per capita sapling density by conmycorrhizal heterospecific adult density
# by species
ggplot(per_capita_sapling_density_df) + 
    aes(conmycorrhizal_heterospecific_adult_density, 
        log(conmycorrhizal_heterospecific_per_capita_sapling_density), 
        col = species_code) +
    geom_jitter(alpha = 0.25) +
    geom_smooth(method = 'lm', se = F)

# per capita sapling density by conmycorrhizal adult density
# by mycorrhizal type
ggplot(per_capita_sapling_density_df) + 
    aes(conmycorrhizal_heterospecific_adult_density, 
        log(conmycorrhizal_heterospecific_per_capita_sapling_density), 
        col = mycorrhizal_type) +
    geom_jitter(alpha = 0.25) +
    geom_smooth(method = 'lm', se = F)

# per capita sapling density by conmycorrhizal adult density
# by mycorrhizal type
ggplot(per_capita_sapling_density_df[which(per_capita_sapling_density_df$mycorrhizal_type == 'AM'),]) + 
    geom_jitter(aes(conmycorrhizal_heterospecific_adult_density, 
                        log(conmycorrhizal_heterospecific_per_capita_sapling_density)),
                col = 'blue', alpha = 0.25) +
    geom_smooth(
        aes(conmycorrhizal_heterospecific_adult_density, 
            log(conmycorrhizal_heterospecific_per_capita_sapling_density)),
        col = 'blue', method = 'lm', se = F) +
    geom_jitter(aes(conmycorrhizal_adult_density, 
                    log(conmycorrhizal_per_capita_sapling_density)), 
                col = 'red', alpha = 0.25) +
    geom_smooth(
        aes(conmycorrhizal_adult_density, 
            log(conmycorrhizal_per_capita_sapling_density)),
        col = 'red', method = 'lm', se = F) +
    geom_jitter(aes(conspecific_adult_density, 
                    log(conspecific_per_capita_sapling_density)), 
                col = 'green', alpha = 0.25) +
    geom_smooth(
        aes(conspecific_adult_density, 
            log(conspecific_per_capita_sapling_density)),
        col = 'green', method = 'lm', se = F)

ggplot(per_capita_sapling_density_df[which(per_capita_sapling_density_df$mycorrhizal_type == 'EM'),]) + 
    geom_jitter(aes(conmycorrhizal_heterospecific_adult_density, 
                    log(conmycorrhizal_heterospecific_per_capita_sapling_density)),
                col = 'blue', alpha = 0.25) +
    geom_smooth(
        aes(conmycorrhizal_heterospecific_adult_density, 
            log(conmycorrhizal_heterospecific_per_capita_sapling_density)),
        col = 'blue', method = 'lm', se = F) +
    geom_jitter(aes(conmycorrhizal_adult_density, 
                    log(conmycorrhizal_per_capita_sapling_density)), 
                col = 'red', alpha = 0.25) +
    geom_smooth(
        aes(conmycorrhizal_adult_density, 
            log(conmycorrhizal_per_capita_sapling_density)),
        col = 'red', method = 'lm', se = F) +
    geom_jitter(aes(conspecific_adult_density, 
                    log(conspecific_per_capita_sapling_density)), 
                col = 'green', alpha = 0.25) +
    geom_smooth(
        aes(conspecific_adult_density, 
            log(conspecific_per_capita_sapling_density)),
        col = 'green', method = 'lm', se = F)

# Anna's note: normalize within species variation
# e.g. within species standard deviation from consp. adult density and per capita sapling density







# generalized additive models GAM: species-by-site conspecific density dependence ----
# Delavaux:
# fit a GAM version of the Ricker function
# predict per-capita sapling density from adult density

# S = Ae^{r+cA+dH}
# (~ S = r+cA+dH)
# Where S is sapling density within a quadrat
# A is conspecific adult density (distance-weighted adult density)
# r is the sapling density in areas with no conspecific adults
# c is the effect of increasing conspecific adult density on S
# H is heterospecific adult density
# d is the effect of increasing heterospecific adult density on S
# set model family to negative binomial with a log link

#basic GAM:
# gam_model <- gam(y ~ s(x, k = no_basis_vectors), data = data)
# gam_model$sp = lambda, the penalty on 'wiggliness'

# choose a species to test the model on
tbl <- per_capita_sapling_density_df[which(per_capita_sapling_density_df$species_code == 'ACRU'),]

mod <- gam(sapling_density ~ 
               s(conspecific_adult_density,k=3) + s(heterospecific_adult_density,k=3), 
           offset = (log(conspecific_adult_density)), 
           family = nb(link = "log"), data = tbl)
summary(mod)
# low p-value for s(conspecific_adult_density) indicates there is a relationship
# edf indicates how many degrees of freedom were required
plot(mod, scheme=1)
par(mfrow=c(2,2))
gam.check(mod)
# Ideally residuals should form a normal distribution

# species by site conmycorrhizal density dependence GAM models ----
EM <- per_capita_sapling_density_df[which(per_capita_sapling_density_df$mycorrhizal_type == 'EM'),]

mod <- gam(sapling_density ~ 
               s(conspecific_adult_density,k=3) + s(conmycorrhizal_heterospecific_adult_density,k=3), 
           offset = (log(conspecific_adult_density)), 
           family = nb(link = "log"), data = EM)
summary(mod)
# low p-value for s(conspecific_adult_density) indicates there is a relationship
# edf indicates how many degrees of freedom were required
par(mfrow=c(1,2))
plot(mod, scheme=1)
par(mfrow=c(2,2))
gam.check(mod)

# spatstat analysis ----
# ensure final census has the correct format - make a new version called ppp_census
# convert size_class to factor
# combine size class and mycorrhizal type into one col by underscore
ppp_census <- final_census
ppp_census$size_class <- as.factor(ppp_census$size_class)
ppp_census$mycorrhizal_type_size_class <- str_c(ppp_census$mycorrhizal_type, ppp_census$size_class, sep = '_')
# subset data with combinations
# EM_adult to EM_sapling
# EM_adult to AM_sapling
# AM_adult to AM_sapling
# AM_adult to EM_sapling

EM_sapling_to_EM_adult <- ppp_census[which(ppp_census$mycorrhizal_type_size_class %in% c('EM_adult', 'EM_sapling')),]
AM_sapling_to_EM_adult <- ppp_census[which(ppp_census$mycorrhizal_type_size_class %in% c('EM_adult', 'AM_sapling')),]
AM_sapling_to_AM_adult <- ppp_census[which(ppp_census$mycorrhizal_type_size_class %in% c('AM_adult', 'AM_sapling')),]
EM_sapling_to_AM_adult <- ppp_census[which(ppp_census$mycorrhizal_type_size_class %in% c('AM_adult', 'EM_sapling')),]

# convert mycorrhizal_type_size_class to factor
EM_sapling_to_EM_adult$mycorrhizal_type_size_class <- as.factor(EM_sapling_to_EM_adult$mycorrhizal_type_size_class)
AM_sapling_to_EM_adult$mycorrhizal_type_size_class <- as.factor(AM_sapling_to_EM_adult$mycorrhizal_type_size_class)
AM_sapling_to_AM_adult$mycorrhizal_type_size_class <- as.factor(AM_sapling_to_AM_adult$mycorrhizal_type_size_class)
EM_sapling_to_AM_adult$mycorrhizal_type_size_class <- as.factor(EM_sapling_to_AM_adult$mycorrhizal_type_size_class)

# create point pattern for each combination of mycorrhizal type and size class in spatstat
EM_sapling_to_EM_adult_ppp <- ppp(EM_sapling_to_EM_adult$xnew, EM_sapling_to_EM_adult$ynew, c(0,40000), c(0,38000))
AM_sapling_to_EM_adult_ppp <- ppp(AM_sapling_to_EM_adult$xnew, AM_sapling_to_EM_adult$ynew, c(0,40000), c(0,38000))
AM_sapling_to_AM_adult_ppp <- ppp(AM_sapling_to_AM_adult$xnew, AM_sapling_to_AM_adult$ynew, c(0,40000), c(0,38000))
EM_sapling_to_AM_adult_ppp <- ppp(EM_sapling_to_AM_adult$xnew, EM_sapling_to_AM_adult$ynew, c(0,40000), c(0,38000))

# add marks with mycorrhizal type and size class to all point patterns (ppp's)
marks(EM_sapling_to_EM_adult_ppp) <- EM_sapling_to_EM_adult$mycorrhizal_type_size_class
marks(AM_sapling_to_EM_adult_ppp) <- AM_sapling_to_EM_adult$mycorrhizal_type_size_class
marks(AM_sapling_to_AM_adult_ppp) <- AM_sapling_to_AM_adult$mycorrhizal_type_size_class
marks(EM_sapling_to_AM_adult_ppp) <- EM_sapling_to_AM_adult$mycorrhizal_type_size_class

par(mfrow=c(2,2))
plot(Gcross(EM_sapling_to_EM_adult_ppp, 'EM_sapling', 'EM_adult'), xlim = c(0,1500))
plot(Gcross(AM_sapling_to_EM_adult_ppp, 'AM_sapling', 'EM_adult'), xlim = c(0,1500))
plot(Gcross(EM_sapling_to_AM_adult_ppp, 'EM_sapling', 'AM_adult'), xlim = c(0,1500))
plot(Gcross(AM_sapling_to_AM_adult_ppp, 'AM_sapling', 'AM_adult'), xlim = c(0,1500))# calculate relevant metrics ----
# calculate proportion of EM and AM tree species
#dim(final_census[which(final_census$mycorrhizal_type == 'AM'),])[1]/dim(final_census)[1]
#dim(final_census[which(final_census$mycorrhizal_type == 'EM'),])[1]/dim(final_census)[1]

# calculate proportion of total basal area comprised of EM trees
# sum the basal area of EM trees and divide by total basal area 
#sum(final_census[which(final_census$mycorrhizal_type == 'EM'),]$basal_area)/sum(final_census$basal_area)*100
# calculate percent AM by basal area
#sum(final_census[which(final_census$mycorrhizal_type == 'AM'),]$basal_area)/sum(final_census$basal_area)*100

# RELATIVE ABUNDANCE OF TREE SPECIES BY STEM AND BASAL AREA
# create a function that takes
# input: latin_name
# output: relative percent abundance of stems in final_census
species_relative_abundance_in_census <- function(my_species) {
    dim(final_census[which(final_census$latin_name == my_species),])[1]/dim(final_census)[1]*100
}
# apply the function to our list of species
species_relative_abundances_list <- sort(
    sapply(final_species_list, species_relative_abundance_in_census),
    decreasing = T
    )
view(species_relative_abundances_list)

# create a function that takes 
# input: latin_name
# output: percent basal area in final_census
species_percent_basal_area_in_census <- function(my_species) {
    sum(final_census[which(final_census$latin_name == my_species),]$basal_area)/sum(final_census$basal_area)*100
}
# apply the function to our list of species
species_percent_basal_area_list <- sort(
    sapply(final_species_list, species_percent_basal_area_in_census),
    decreasing = T
)
#view(species_percent_basal_area_list)