# C spatial analysis

# Description: 

# load libraries ----
library(tidyverse)
library(spatstat)
library(ggplot2)
library(gridExtra)

# load data ----
census <- read_csv('./data/first_census.csv')
subset_census <- read_csv('./data/first_census_subset_data.csv')
soil_moisture <- read_csv('./data/soil_moisture_clean.csv')

# ensure censuses have the correct format for spatstat analyses ----

# convert size_class to factor
subset_census$size_class <- as.factor(subset_census$size_class)
census$size_class <- as.factor(census$size_class)

# combine size class and mycorrhizal type into one col by underscore
# and convert to factor
subset_census$mycorrhizal_type_size_class <- as.factor(
  str_c(
    subset_census$mycorrhizal_type, subset_census$size_class, sep = '_'
    )
)
census$mycorrhizal_type_size_class <- as.factor(
  str_c(
    census$mycorrhizal_type, census$size_class, sep = '_'
  )
)
# convert latin_name to factor
subset_census$latin_name <- as.factor(subset_census$latin_name)
census$latin_name <- as.factor(census$latin_name)

# add genus and size class as combined factor
subset_census$genus_size_class = paste(subset_census$genus, subset_census$size_class, sep = '_')
census$genus_size_class = paste(census$genus, census$size_class, sep = '_')

# Define the spatial window using the range of x and y coordinates
study_window <- owin(
  xrange = range(subset_census$x, na.rm = TRUE),
  yrange = range(subset_census$y, na.rm = TRUE)
)
ppp_subset_census <- ppp(
  x = subset_census$x,
  y = subset_census$y,
  window = study_window,
  marks = data.frame(
    mycorrhizal_type_size_class = subset_census$mycorrhizal_type_size_class
  )
)


# remove stem sprouts from subset_census and census
subset_census <- subset_census[which(subset_census$stem_sprout == F),]
census <- census[which(census$stem_sprout == F),]


# prune genera from full census with fewer than 100 points
sample_sizes <- census %>%
  group_by(genus) %>%
  summarise(
    n = n(), 
    # .groups = "drop" produces a regular tibble, not a grouped tibble
    .groups = "drop"
  )
genera <- sample_sizes$genus[which(sample_sizes$n >= 100 & sample_sizes$genus != 'unknown')]
census <- census[
  which(census$genus %in% genera),
  ]

# get lists of em and am genera
em_genera <- unique(census[which(census$mycorrhizal_type == "EM"),]$genus)
am_genera <- unique(census[which(census$mycorrhizal_type == "AM"),]$genus)

em_subset_genera <- c('Quercus', 'Ostrya', 'Tilia', 'Populus')
am_subset_genera <- unique(subset_census[which(subset_census$mycorrhizal_type == "AM"),]$genus)

# Get list of subset_genera
subset_genera <- c(em_subset_genera, am_subset_genera)

# get species list
latin_name_list <- unique(subset_census$latin_name)

# get em and am latin name lists
em_latin_name_list <- unique(subset_census[which(subset_census$mycorrhizal_type == "EM"),]$latin_name)
am_latin_name_list <- unique(subset_census[which(subset_census$mycorrhizal_type == "AM"),]$latin_name)

# create ppp objects with stem sprouts removed
ppp_subset_census <- ppp(
  x = subset_census$x,
  y = subset_census$y,
  window = study_window,
  marks = subset_census$mycorrhizal_type_size_class  # Only use this mark
)
ppp_census <- ppp(
  x = census$x,
  y = census$y,
  window = study_window,
  marks = census$mycorrhizal_type
)

# Define distance range for exploratory analyses (Kcross, markcorr)
r_vals <- seq(0, 20, by = 1)

# Define number of Monte Carlo simulations
num_sim <- 99 

# Define sapling-adult pairs to test
sapling_adult_pairs <- list(
  c("EM_sapling", "EM_adult"),
  c("AM_sapling", "AM_adult"),
  c("EM_sapling", "AM_adult"),
  c("AM_sapling", "EM_adult")
)


# get lists of em and am genera
em_subset_genera <- c('Quercus', 'Ostrya', 'Tilia', 'Populus')
am_subset_genera <- unique(subset_census[which(subset_census$mycorrhizal_type == "AM"),]$genus)

em_genera <- c('Quercus', 'Ostrya', 'Tilia', 'Pinus', 'Populus', 'Corylus', 'Alnus')

# Get list of subset_genera
subset_genera <- c(em_subset_genera, am_subset_genera)

# get species list
latin_name_list <- unique(subset_census$latin_name)

# get em and am latin name lists
em_latin_name_list <- unique(subset_census[which(subset_census$mycorrhizal_type == "EM"),]$latin_name)
am_latin_name_list <- unique(subset_census[which(subset_census$mycorrhizal_type == "AM"),]$latin_name)

# ppps for Thomas cluster 

# get adults only subset_census
adult_subset_census <- subset_census[which(subset_census$size_class == 'adult'),]

# Create a list of ppp objects, one for each genus
genus_list <- split(adult_subset_census, adult_subset_census$genus)

# generate point patterns for each genus
genus_ppps <- lapply(genus_list, function(adult_subset_census) {
  ppp(x = adult_subset_census$x,
      y = adult_subset_census$y,
      window = owin(xrange = c(0, 400), yrange = c(0, 400)))
})

# Create a list of ppp objects, one for each species
species_list <- split(adult_subset_census, adult_subset_census$latin_name)

# generate point patterns for each genus
species_ppps <- lapply(species_list, function(adult_subset_census) {
  ppp(x = adult_subset_census$x,
      y = adult_subset_census$y,
      window = owin(xrange = c(0, 400), yrange = c(0, 400)))
})

# get interpolated soil moisture data for may
soil_moisture_may <- soil_moisture[which(soil_moisture$date == '2024-05-17'),]


soil_moisture_ppp <- ppp(x = soil_moisture_may$x_stake,
                y = soil_moisture_may$y_stake,
                marks = soil_moisture_may$vwc,
                window = study_window)
# interpolate soil moisture

# try Guassian Kernel smoothing method
soil_moisture_smooth <- with(soil_moisture_ppp, Smooth(soil_moisture_ppp, sigma = bw.diggle))

# visualize interpolated soil moisture ----
plot(soil_moisture_smooth)
# note: sigma = 20 for soil moisture

# check assumptions ----

# Plot intensity maps

# density calculates isotropic Gaussian kernel w standard deviation sigma for each point in X
# intensity value at point u is
# $$\hat{\lambda}(u) = e(u)\sum_ik(x_i-u)w_i$$
# where k is the gaussian smoothing kernel
# $$k(u) = \frac{1}{\sqrt{2\pi}\exp(-\frac{u^2}{2})
# e is an edge correction factor
# w_i are weights

# by mycorrhizal_type_size_class
# see if weighting by dbh makes a difference
plot(density(split(ppp_subset_census, 
                   f = ppp_subset_census$marks$mycorrhizal_type_size_class
                   ),
             # here could also define a sigma (standard deviation) value for the gaussian kernel
             weights = split(subset_census$dbh, f = subset_census$mycorrhizal_type_size_class)
             ))
plot(density(split(ppp_subset_census, 
                   f = ppp_subset_census$marks$mycorrhizal_type_size_class
                   )))

# testing sigma values ----
sigma_list = c(5,10, 20, 50)
density_list = list()
for (sigma_i in sigma_list){
  density = density(
    ppp_subset_census, 
    sigma = sigma_i,
    weights = subset_census$dbh
  )
  density_list[[paste('sigma', sigma_i, sep = ' ')]] = density
}
par(mfrow = c(2,2))
for (density in density_list) {
  plot(
    density,
    main = paste('sigma:', attr(density, 'sigma'), sep = ' ')
    )
}

# testing computing pcfcross with different sigma values ----
temp_subset_census <- subset_census
temp_subset_census[which(temp_subset_census$genus_size_class == genus_i_sapling), 'marks'] <- paste(genus_i, "sapling", sep = "_")
temp_subset_census[which(temp_subset_census$genus_size_class == genus_i_adult), 'marks'] <- paste(genus_i, "adult", sep = "_")
temp_subset_census <- temp_subset_census %>% drop_na(marks)
temp_subset_census$marks <- as.factor(temp_subset_census$marks)

# Create a new ppp object for congenerics
ppp_congeneric <- ppp(
  x = temp_subset_census$x,
  y = temp_subset_census$y,
  window = study_window,
  marks = temp_subset_census$marks
)

# Compute intensity with default bandwidth
lambda_default <- density(ppp_congeneric)  # Uses bw.diggle() internally

# Retrieve the default sigma
sigma_default <- attr(lambda_default, "sigma")
print(sigma_default)

# Split the point pattern by marks
ppp_split <- split(ppp_congeneric)

# Check available marks
i = names(ppp_split)[1]
j = names(ppp_split)[2]

# Now compute intensity estimates using only relevant points
lambda_i <- density(ppp_split[[i]], sigma = 5, at = "points", leaveoneout = TRUE)
lambda_j <- density(ppp_split[[j]], sigma = 5, at = "points", leaveoneout = TRUE)

pcfcross.inhom(ppp_congeneric, i = i, j = j, 
               lambdaI = lambda_i, lambdaJ = lambda_j, r = r_vals)


# correlation-stationary assumption ----

# bronze6 <- quantess(bro, "x", 6)
# b63 <- nestsplit(bro, bronze6, ny=3)
# b63$inten <- factor(as.integer(b63$f1) <= 3, labels=c("Hi","Lo"))
# locTest <- studpermu.test(b63, pts ~
#                             inten, summaryfunction=Kscaled,
#                           rinterval=c(0, 1.5))
# corrTest <- studpermu.test(b63, pts ~
#                                inten, summaryfunction=Kinhom,
#                              lambda=bronzelambda, rinterval = c(0, 0.7))


# Kcross ----

# Empirical K function
# $$\hat{K}(r) = \frac{|W|}{n(n-1)}\sum_{i=1}^n\sum_{j=1}^n1\{d_{ij}\le r\}e_{ij}(r)$$
  
#  * $|W|$ is the area of the observation window
# * $n$ is the number of data points
#* $d_{ij}$ is the distance between points i and j
#* $e_{ij}(r) is an edge correction weight

#the empirical K-function $\hat{K}(r)$ is the cumulative average number of data points
#lying within a distance r of a typical data point, corrected for edge effects, and standardised by
#dividing by the intensity

#Assumptions
#* homogeneous intensity

#$$K_{pois} = \pi r^2$$
  
#  Compare the empirical K with the poisson K to determine whether there is under or overdispersion.

# Create an empty list to store results
K_envelopes <- list()
# Loop through each sapling-adult pair
for (pair in sapling_adult_pairs) {
  sapling <- pair[1]
  adult <- pair[2]
  
  # Compute Monte Carlo envelope
  K_envelopes[[paste0(sapling, "_", adult)]] <- envelope(
    ppp_subset_census, 
    Kcross, 
    i = sapling, 
    j = adult, 
    nsim = num_sim, 
    r = r_vals, 
    simulate = expression(rlabel(ppp_subset_census))
  )
}
# Set up a 2x2 plotting grid
par(mfrow = c(2, 2))

# Loop through stored results and plot them
lapply(names(K_envelopes), function(name) {
  plot(
    K_envelopes[[name]], 
    main = paste("K-cross:", gsub("_", " ", name)))
}
)
# note that all points above zero are significantly different for all plots
# K hat is the empirical/observed K cross values
# K bar is the homogeneous poisson values


# look at difference between monte carlo and observed/empirically derived K
# Create an empty list to store residuals
Kcross_differences <- list()

# Compute the difference for each sapling-adult pair
for (pair in sapling_adult_pairs) {
  sapling <- pair[1]
  adult <- pair[2]
  
  # Extract Monte Carlo envelope results
  K_envelope <- K_envelopes[[paste0(sapling, "_", adult)]]
  
  # Compute Observed - MC Mean
  Kcross_differences[[paste0(sapling, "_", adult)]] <- data.frame(
    r = K_envelope$r,
    difference = K_envelope$obs - K_envelope$mmean
  )
}

# plot example of K cross for presentations
plot(
  K_envelopes[['EM_sapling_EM_adult']], 
  main = F, ylab = 'K cross', 
  legend = F
)
# Function to plot
plot_K_diff <- function(diff_df, title) {
  ggplot(diff_df, aes(x = r, y = difference)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +  # CSR baseline
    geom_line(color = "black", size = 1) +
    theme_minimal() +
    labs(x = "r (m)", y = "K(obs) - K(MC mean)", title = title) +
    ylim(-400,400)
}

# Apply function to all sapling-adult pairs
plots <- lapply(names(Kcross_differences), function(name) {
  plot_K_diff(Kcross_differences[[name]], paste(gsub("_", " ", name)))
})

# Arrange plots in a grid
grid.arrange(grobs = plots, ncol = 2)


# Kcross.inhom ----
# Create an empty list to store results
K_inhom_envelopes <- list()
# Loop through each sapling-adult pair
for (pair in sapling_adult_pairs) {
  sapling <- pair[1]
  adult <- pair[2]

  # Compute Monte Carlo envelope
  K_inhom_envelopes[[paste0(sapling, "_", adult)]] <- envelope(
    ppp_subset_census,
    Kcross.inhom,
    i = sapling,
    j = adult,
    nsim = num_sim,
    r = r_vals,
    simulate = expression(rlabel(ppp_subset_census))
  )
}

# export the results for plotting
save(K_inhom_envelopes, file = './output/K_inhom_mc_envelopes.RData')

# Set up a 2x2 plotting grid
par(mfrow = c(2, 2))

# Loop through stored results and plot them
lapply(names(K_inhom_envelopes), function(name) {
  plot(
    K_inhom_envelopes[[name]], 
    main = paste("inhomogeneous K-cross:", gsub("_", " ", name)),
    xlim = c(0,1400)
    )
}
)
# note that all points above zero are significantly different for all plots
# K hat is the empirical/observed K cross values
# K bar is the homogeneous poisson values

# look at difference between monte carlo and observed/empirically derived K
# Create an empty list to store residuals
Kcross_inhom_differences <- list()

# Compute the difference for each sapling-adult pair
for (pair in sapling_adult_pairs) {
  sapling <- pair[1]
  adult <- pair[2]
  
  # Extract Monte Carlo envelope results
  K_inhom_envelope <- K_inhom_envelopes[[paste0(sapling, "_", adult)]]
  
  # Compute Observed - MC Mean
  Kcross_inhom_differences[[paste0(sapling, "_", adult)]] <- data.frame(
    r = K_inhom_envelope$r,
    difference = K_inhom_envelope$obs - K_inhom_envelope$mmean
  )
}
# Function to plot differences in MC and empirical K
plot_K_diff <- function(diff_df, title) {
  ggplot(diff_df, aes(x = r, y = difference)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +  # CSR baseline
    geom_line(color = "black", size = 1) +
    theme_minimal() +
    labs(x = "r (m)", y = "K_inhom(obs) - K_inhom(MC mean)", title = title) +
    ylim(-400, 400)
}

# Apply function to all sapling-adult pairs
plots <- lapply(names(Kcross_inhom_differences), function(name) {
  plot_K_diff(Kcross_inhom_differences[[name]], paste(gsub("_", " ", name)))
})

# export plot
jpeg('inhomogeneous_k_cross_plot.jpg')

# Arrange plots in a grid
grid.arrange(grobs = plots, ncol = 2)

dev.off()


# Lcross----
# The L-function is a commonly used transformation of the K function

# $$L(r) = \sqrt{\frac{K(r)}{\pi}}$$

# which transforms the theoretical Poisson K-function $K_{pois} = \pi r^2$ to
# the straight line $L_{pois}(r) = r$, making visual assessment of the graph much easier.

# Create an empty list to store Lcross results
Lcross_results <- list()
# Compute Lcross for each pair
for (pair in sapling_adult_pairs) {
  sapling <- pair[1]
  adult <- pair[2]
  
  # Compute Lcross function
  Lcross_results[[paste0(sapling, "_", adult)]] <- Lcross(
    ppp_subset_census, 
    i = sapling, 
    j = adult, 
    r = r_vals
  )
}

# Set up a 2x2 plotting grid
par(mfrow = c(2, 2))

# Loop through stored results and plot them
lapply(names(Lcross_results), function(name) {
  plot(Lcross_results[[name]], main = paste("L-Function:", gsub("_", " & ", name)), xlim = c(0,15))
})

# Monte carlo
# Create an empty list to store results
mc_envelopes <- list()
for (pair in sapling_adult_pairs) {
  sapling <- pair[1]
  adult <- pair[2]
  
  # Compute Monte Carlo envelope
  mc_envelopes[[paste0(sapling, "_", adult)]] <- envelope(
    ppp_subset_census, 
    Lcross, 
    i = sapling, 
    j = adult, 
    nsim = num_sim, 
    r = r_vals, 
    simulate = expression(rlabel(ppp_subset_census))
  )
}

# Set up a 2x2 plotting grid
par(mfrow = c(2, 2))

# Loop through stored results and plot them
lapply(names(mc_envelopes), function(name) {
  plot(
    mc_envelopes[[name]], 
    main = paste("K-cross:", gsub("_", " ", name)), xlim = c(0,15))
}
)

# inhomogeneous pair correlation function: mycorrhizal type and size class, stem sprouts removed ----

# Create an empty list for storing Monte Carlo envelopes
pcfcross_inhom_stem_sprouts_rm_envelopes <- list()

# Compute Monte Carlo envelopes for each sapling-adult pair
for (pair in sapling_adult_pairs) {
  sapling <- pair[1]
  adult <- pair[2]
  
  # Compute Monte Carlo envelope for inhomogeneous pair correlation function
  pcfcross_inhom_stem_sprouts_rm_envelopes[[paste0(adult, "_", sapling)]] <- envelope(
    ppp_subset_census, 
    pcfcross.inhom, 
    i = adult, 
    j = sapling,  
    nsim = num_sim, 
    r = r_vals,
    simulate = expression(rlabel(ppp_subset_census))
  )
}
# note: the results of this function are the exact same whether we consider i or j first

# export the results for plotting
save(pcfcross_inhom_stem_sprouts_rm_envelopes, file = './output/pcfcross_inhom_stem_sprouts_rm_envelopes_Acer_cutoff_10.Rdata')

load('./output/pcfcross_inhom_stem_sprouts_rm_envelopes_Acer_cutoff_10.Rdata')
# save the mycorrhizal type + size class inhom pcf plot with MC
png('./figs/inhomogeneous_pcf_cross_by_mycorrhizal_type_size_class_stem_sprouts_removed_Acer_cutoff_10.png', width = 500, height = 500)
par(mfrow = c(2, 2))

lapply(names(pcfcross_inhom_stem_sprouts_rm_envelopes), function(name) {
  plot(
    pcfcross_inhom_stem_sprouts_rm_envelopes[[name]], 
    main = gsub("_", " ", name),
    xlim = c(0,15), xlab = 'radius (m)',
    ylim = c(0.6, 1.3), ylab = 'pcf cross',
    legend = F
  )
  # add null expectation
  abline(h = 1, col = "darkseagreen", lty = 2)
}
)
dev.off()
str(pcfcross_inhom_stem_sprouts_rm_envelopes)
plot(
  pcfcross_inhom_stem_sprouts_rm_envelopes[['EM_adult_EM_sapling']], 
  main = 'hi',
  xlim = c(0,15),
  ylim = c(0.6, 1.3), ylab = 'pcf cross',
  legend = F
)
# add null expectation
abline(h = 1, col = "darkseagreen", lty = 2)

# create insets of stacked bar charts showing the contribution of each
# genus to each mycorrhizal type + size class category

# compute total number of individuals per mycorrhizal type + size class
total_counts <- subset_census %>%
  group_by(mycorrhizal_type, size_class) %>%
  summarise(
    total_n = n(), 
    # .groups = "drop" produces a regular tibble, not a grouped tibble
    .groups = "drop"
  )

# compute genus-specific counts and merge with total counts to compute 
# proportion genera for each mycorrhizal type + size class category
sample_sizes_with_proportion <- subset_census %>%
  group_by(genus, mycorrhizal_type, size_class) %>%
  summarise(n = n(), .groups = "drop") %>%
  left_join(total_counts, by = c("mycorrhizal_type", "size_class")) %>%
  mutate(
    proportion = (n / total_n)
  ) %>%
  arrange(mycorrhizal_type, size_class, desc(proportion))

sample_sizes_with_proportion$size_class = as.factor(sample_sizes_with_proportion$size_class)

# Stacked bar chart (proportion)
png('./figs/proportion_genus_by_mycorrhizal_type_size_class_stem_sprouts_removed_Acer_cutoff_10.png', width = 700, height = 500)
ggplot(sample_sizes_with_proportion, aes(x = size_class, y = proportion, fill = genus)) +  
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~ mycorrhizal_type, scales = "fixed") +
  labs(y = 'genus proportion', x = "", fill = "genus") +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 30),      # Increase axis text size
    axis.title = element_text(size = 30),     # Increase axis title size
    strip.text = element_text(size = 30),     # Increase facet labels size
    legend.text = element_text(size = 30),    # Increase legend text size
    legend.title = element_text(size = 30)    # Increase legend title size
  )
dev.off()

# Stacked bar chart (counts)
png('./figs/number_genus_by_mycorrhizal_type_size_class_stem_sprouts_removed_Acer_cutoff_10.png', width = 700, height = 500)
ggplot(sample_sizes_with_proportion, aes(x = size_class, y = n, fill = genus)) +
  geom_bar(stat = "identity", position = "stack") +
  # scales = 'fixed' ensures x and y axes are the same across all plots
  facet_wrap(~ mycorrhizal_type, scales = "fixed") +
  labs(y = "count", x = "", fill = "Genus") +
  theme_minimal()+
  theme(
    axis.text = element_text(size = 30),      # Increase axis text size
    axis.title = element_text(size = 30),     # Increase axis title size
    strip.text = element_text(size = 30),     # Increase facet labels size
    legend.text = element_text(size = 30),    # Increase legend text size
    legend.title = element_text(size = 30)    # Increase legend title size
  )
dev.off()

# plot difference between monte carlo and observed/empirically derived pcf:

load('./output/pcfcross_inhom_stem_sprouts_rm_envelopes_Acer_cutoff_10.Rdata')

# Create an empty list to store residuals
pcf_inhom_differences <- list()

# Compute the difference for each sapling-adult pair
for (pair in sapling_adult_pairs) {
  sapling <- pair[1]
  adult <- pair[2]
  
  # Extract Monte Carlo envelope results
  pcf_inhom_envelope <- pcfcross_inhom_stem_sprouts_rm_envelopes[[paste0(adult, "_", sapling)]]
  
  # Compute Observed - MC Mean
  pcf_inhom_differences[[paste0(adult, "_", sapling)]] <- data.frame(
    r = pcf_inhom_envelope$r,
    difference = pcf_inhom_envelope$obs - pcf_inhom_envelope$mmean
  )
}


# Function to plot differences in MC and empirical pcf
plot_pcf_diff <- function(diff_df, title) {
  ggplot(diff_df, aes(x = r, y = difference)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") + 
    geom_line(color = "black", size = 1) +
    theme_minimal() +
    labs(x = "r (m)", y = "pcf_inhom (obs) - pcf_inhom (MC mean)", title = title) +
    ylim(-0.4, 0.4)
}

# Apply function to all sapling-adult pairs
plots <- lapply(names(pcf_inhom_differences), function(name) {
  plot_pcf_diff(pcf_inhom_differences[[name]], paste(gsub("_", " ", name)))
})

# export plot
png('./figs/inhomogeneous_pcf_differences_stem_sprouts_removed_Acer_cutoff_10.png')

# Arrange plots in a grid
grid.arrange(grobs = plots, ncol = 2)

dev.off()

# adult/sapling inhomogeneous pcf: congeneric ----

# Create lists to store Monte Carlo envelopes
pcfcross_inhom_congeneric_envelopes_stem_sprouts_removed <- list()

# Loop through each EM genus
for (genus_i in subset_genera) {
  # Define the mark for saplings of genus i
  genus_i_sapling <- paste(genus_i, "sapling", sep = "_")
  
  # define mark for EM adults of genus i
  genus_i_adult <- paste(genus_i, 'adult', sep = '_')

  # Create a new point pattern object with genus_i_sapling and congeneric EM adults
  temp_subset_census <- subset_census
  temp_subset_census[which(temp_subset_census$genus_size_class == genus_i_sapling), 'marks'] <- paste(genus_i, "sapling", sep = "_")
  temp_subset_census[which(temp_subset_census$genus_size_class == genus_i_adult), 'marks'] <- paste(genus_i, "adult", sep = "_")
  temp_subset_census <- temp_subset_census %>% drop_na(marks)
  temp_subset_census$marks <- as.factor(temp_subset_census$marks)
  
  # Create a new ppp object for congenerics
  ppp_congeneric <- ppp(
    x = temp_subset_census$x,
    y = temp_subset_census$y,
    window = study_window,
    marks = temp_subset_census$marks
  )
  # Compute Monte Carlo envelope for congenerics
  pcfcross_inhom_congeneric_envelopes_stem_sprouts_removed[[paste('congeneric', genus_i, sep = '_')]] <- envelope(
    ppp_congeneric, 
    pcfcross.inhom, 
    i = paste(genus_i, "sapling", sep = "_"), 
    j = paste(genus_i, "adult", sep = "_"), 
    nsim = num_sim, 
    r = r_vals,
    simulate = expression(rlabel(ppp_congeneric))
  )
}

# save the results
save(pcfcross_inhom_congeneric_envelopes_stem_sprouts_removed,
     file = './output/pcfcross_inhom_congeneric_envelopes_stem_sprouts_removed.RData')

# adult/sapling inhomogeneous pcf: heterogeneric ----
# Create lists to store Monte Carlo envelopes
pcfcross_inhom_heterogeneric_envelopes_stem_sprouts_removed <- list()

# Loop through each EM genus
for (genus_i in subset_genera) {
  # Define the mark for saplings of genus i
  genus_i_sapling <- paste(genus_i, "sapling", sep = "_")
  
  # define mark for EM adults of genus i
  genus_i_adult <- paste(genus_i, 'adult', sep = '_')
  
  # Create a new point pattern object with genus_i_sapling and heterogeneric adults
  temp_subset_census <- subset_census
  temp_subset_census[which(temp_subset_census$genus_size_class == genus_i_sapling), 
              'marks'] <- genus_i_sapling
  temp_subset_census[which(temp_subset_census$genus != genus_i & temp_subset_census$size_class == 'adult'), 
              'marks'] <- 'heterogeneric_adult'
  temp_subset_census <- temp_subset_census %>% drop_na(marks)
  temp_subset_census$marks <- as.factor(temp_subset_census$marks)
  
  # Create a new ppp object
  ppp_heterogeneric <- ppp(
    x = temp_subset_census$x,
    y = temp_subset_census$y,
    window = study_window,
    marks = temp_subset_census$marks
  )
  
  # Compute Monte Carlo envelope
  pcfcross_inhom_heterogeneric_envelopes_stem_sprouts_removed[[
    paste('heterogeneric', genus_i, sep = '_')
  ]] <- envelope(
    ppp_heterogeneric, 
    pcfcross.inhom, 
    i = genus_i_sapling, 
    j = 'heterogeneric_adult', 
    nsim = num_sim, 
    r = r_vals,
    simulate = expression(rlabel(ppp_heterogeneric))
  )
}

# save the results
save(pcfcross_inhom_heterogeneric_envelopes_stem_sprouts_removed,
     file = './output/pcfcross_inhom_heterogeneric_envelopes_stem_sprouts_removed.RData')

# adult/sapling inhomogeneous pcf:conmycorrhizal heterogeneric ----


# Create lists to store Monte Carlo envelopes
pcfcross_inhom_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed <- list()

# Loop through each EM genus
for (genus_i in subset_genera) {
  # Define the mark for saplings of genus i
  genus_i_sapling <- paste(genus_i, "sapling", sep = "_")
  
  # define mark for EM adults of genus i
  genus_i_adult <- paste(genus_i, 'adult', sep = '_')
  
  # define mycorrhizal type of genus i
  mycorrhizal_type_i <- ifelse(genus_i %in% em_subset_genera, 'EM', 'AM')
  
  # Identify all conmycorrhizal adults except genus i (conmycorrhizal_heterogeneric adults)
  conmycorrhizal_heterogeneric_adults <- if (mycorrhizal_type_i == 'EM') {
    paste0(em_subset_genera[em_genera != genus_i], '_adult', sep = '')
  } else {
    paste0(am_subset_genera[am_genera != genus_i], '_adult', sep = '')
  }
 
  # Create a new point pattern object with genus_i_sapling and conmycorrhizal_heterogeneric EM adults
  temp_subset_census <- subset_census
  temp_subset_census[which(temp_subset_census$genus_size_class == genus_i_sapling), 
              'marks'] <- paste(genus_i, "sapling", sep = "_")
  temp_subset_census[which(temp_subset_census$genus_size_class %in% conmycorrhizal_heterogeneric_adults), 
              'marks'] <- paste('non', genus_i, "conmycorrhizal_adult", sep = "_")
  temp_subset_census <- temp_subset_census %>% drop_na(marks)
  temp_subset_census$marks <- as.factor(temp_subset_census$marks)
  
  # Create a new ppp object
  ppp_conmycorrhizal_heterogeneric <- ppp(
    x = temp_subset_census$x,
    y = temp_subset_census$y,
    window = study_window,
    marks = temp_subset_census$marks
  )
  
  # Compute Monte Carlo envelope
  pcfcross_inhom_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed[[paste('conmycorrhizal_heterogeneric', genus_i, sep = '_')]] <- envelope(
    ppp_conmycorrhizal_heterogeneric, 
    pcfcross.inhom, 
    i = paste(genus_i, "sapling", sep = "_"), 
    j = paste('non', genus_i, "conmycorrhizal_adult", sep = "_"), 
    nsim = num_sim, 
    r = r_vals,
    simulate = expression(rlabel(ppp_conmycorrhizal_heterogeneric))  # random label permutation
  )
}
# save the results
save(pcfcross_inhom_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed,
     file = './output/pcfcross_inhom_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed.RData')

# adult/sapling inhomogeneous pcf: conmycorrhizal ----
# Create lists to store Monte Carlo envelopes
pcfcross_inhom_conmycorrhizal_envelopes_stem_sprouts_removed <- list()

# Loop through each EM genus
for (genus_i in subset_genera) {
  # Define the mark for saplings of genus i
  genus_i_sapling <- paste(genus_i, "sapling", sep = "_")
  
  # define mark for EM adults of genus i
  genus_i_adult <- paste(genus_i, 'adult', sep = '_')
  
  # define mycorrhizal type of genus i
  mycorrhizal_type_i <- ifelse(genus_i %in% em_subset_genera, 'EM', 'AM')
  
  # Identify all conmycorrhizal adults
  conmycorrhizal_adults <- ifelse(mycorrhizal_type_i == 'EM',
                                  paste(em_subset_genera, 'adult', sep = '_'),
                                  paste(am_subset_genera, 'adult', sep = '_')
  )
  
  # Create a new point pattern object with genus_i_sapling and conmycorrhizal adults
  temp_subset_census <- subset_census
  temp_subset_census[which(temp_subset_census$genus_size_class == genus_i_sapling), 
              'marks'] <- genus_i_sapling
  temp_subset_census[which(temp_subset_census$genus_size_class %in% conmycorrhizal_adults), 
              'marks'] <- "conmycorrhizal_adult"
  temp_subset_census <- temp_subset_census %>% drop_na(marks)
  temp_subset_census$marks <- as.factor(temp_subset_census$marks)
  
  # Create a new ppp object
  ppp_conmycorrhizal <- ppp(
    x = temp_subset_census$x,
    y = temp_subset_census$y,
    window = study_window,
    marks = temp_subset_census$marks
  )
  
  # Compute Monte Carlo envelope
  pcfcross_inhom_conmycorrhizal_envelopes_stem_sprouts_removed[[paste('conmycorrhizal', genus_i, sep = '_')]] <- envelope(
    ppp_conmycorrhizal, 
    pcfcross.inhom, 
    i = genus_i_sapling,
    j = "conmycorrhizal_adult", 
    nsim = num_sim, 
    r = r_vals,
    simulate = expression(rlabel(ppp_conmycorrhizal))  # random label permutation
  )
}

# save the results
save(pcfcross_inhom_conmycorrhizal_envelopes_stem_sprouts_removed,
     file = './output/pcfcross_inhom_conmycorrhizal_envelopes_stem_sprouts_removed.RData')


# adult/sapling inhomogeneous pcf: heteromycorrhizal ----
# Create list to store Monte Carlo envelopes
pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed <- list()

# Loop through each EM genus
for (genus_i in subset_genera) {
  # Define the mark for saplings of genus i
  genus_i_sapling <- paste(genus_i, "sapling", sep = "_")
  
  # define mark for EM adults of genus i
  genus_i_adult <- paste(genus_i, 'adult', sep = '_')
  
  # define mycorrhizal type of genus i
  mycorrhizal_type_i <- ifelse(genus_i %in% em_subset_genera, 'EM', 'AM')
  
  # Identify all heteromycorrhizal adults of genus i (heteromycorrhizal adults)
  heteromycorrhizal_adults <- ifelse(mycorrhizal_type_i == 'EM',
                                     paste(am_subset_genera, 'adult', sep = '_'),
                                     paste(em_subset_genera, 'adult', sep = '_')
  )
  
 
  # Create a new point pattern object with genus_i_sapling and heteromycorrhizal adults
  temp_subset_census <- subset_census
  temp_subset_census[which(temp_subset_census$genus_size_class == genus_i_sapling), 
              'marks'] <- genus_i_sapling
  temp_subset_census[which(temp_subset_census$genus_size_class %in% heteromycorrhizal_adults), 
              'marks'] <- 'heteromycorrhizal_adult'
  temp_subset_census <- temp_subset_census %>% drop_na(marks)
  temp_subset_census$marks <- as.factor(temp_subset_census$marks)
  
  # Create a new ppp object
  ppp_heteromycorrhizal <- ppp(
    x = temp_subset_census$x,
    y = temp_subset_census$y,
    window = study_window,
    marks = temp_subset_census$marks
  )
  
  # Compute Monte Carlo envelope
  pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed[[
    paste('heteromycorrhizal', genus_i, sep = '_')
  ]] <- envelope(
    ppp_heteromycorrhizal, 
    pcfcross.inhom, 
    i = genus_i_sapling, 
    j = 'heteromycorrhizal_adult', 
    nsim = num_sim, 
    r = r_vals,
    simulate = expression(rlabel(ppp_heteromycorrhizal))
  )
}

# save the results
save(pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed,
     file = './output/pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed.RData')

# adult/sapling inhomogeneous pcf plots ----

# load data
load('./output/pcfcross_inhom_congeneric_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_heterogeneric_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_conmycorrhizal_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed.RData')


# save em figure
png('./figs/inhomogeneous_pcf_cross_by_genus_EM_stem_sprouts_removed.png', width = 750, height = 750)
par(mfrow = c(4, 5))
for (genus_i in em_subset_genera) {
  plot(
    pcfcross_inhom_congeneric_envelopes_stem_sprouts_removed[[paste('congeneric', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with', genus_i, 'adults', sep = ' '),
    ylim = c(0, 6),  ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_heterogeneric_envelopes_stem_sprouts_removed[[paste('heterogeneric', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with heterogeneric adults', sep = ' '),
    ylim = c(0, 6), ylab = 'pcf cross',
    xlab = 'radius (m)',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed[[paste('conmycorrhizal_heterogeneric', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with heterogeneric EM adults', sep = ' '),
    ylim = c(0, 6), ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_conmycorrhizal_envelopes_stem_sprouts_removed[[paste('conmycorrhizal', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with EM adults', sep = ' '),
    ylim = c(0, 6),  ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed[[paste('heteromycorrhizal', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with AM adults', sep = ' '),
    ylim = c(0, 6),  ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
}

dev.off()

# save am figure
png('./figs/inhomogeneous_pcf_cross_by_genus_AM_stem_sprouts_removed.png', width = 750, height = 500)
par(mfrow = c(3, 5))
for (genus_i in am_subset_genera) {
  plot(
    pcfcross_inhom_congeneric_envelopes_stem_sprouts_removed[[paste('congeneric', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with', genus_i, 'adults', sep = ' '),
    ylim = c(0, 6),  ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_heterogeneric_envelopes_stem_sprouts_removed[[paste('heterogeneric', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with heterogeneric adults', sep = ' '),
    ylim = c(0, 6), ylab = 'pcf cross',
    xlab = 'radius (m)',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed[[paste('conmycorrhizal_heterogeneric', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with heterogeneric AM adults', sep = ' '),
    ylim = c(0, 6), ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_conmycorrhizal_envelopes_stem_sprouts_removed[[paste('conmycorrhizal', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with AM adults', sep = ' '),
    ylim = c(0, 6),  ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed[[paste('heteromycorrhizal', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with EM adults', sep = ' '),
    ylim = c(0, 6),  ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
}

dev.off()

# save figure with select differences 

# load data
load('./output/pcfcross_inhom_congeneric_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed.RData')

relationship_list <- c('congeneric', 'conmycorrhizal_heterogeneric', 'heteromycorrhizal')

# Create an empty list to store residuals
pcf_inhom_genera_differences <- data.frame()
# Compute the difference for each sapling-adult pair
for (genus_i in subset_genera) {
  for (relationship in relationship_list) {
    # Extract Monte Carlo envelope results
    
    if (relationship == 'congeneric') {
      pcf_inhom_envelope <- pcfcross_inhom_congeneric_envelopes_stem_sprouts_removed[[
        paste(relationship, genus_i, sep = '_')
      ]]
    }
    else if (relationship == 'conmycorrhizal_heterogeneric') {
      pcf_inhom_envelope <- pcfcross_inhom_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed[[
        paste(relationship, genus_i, sep = '_')
      ]]
    }
    else if (relationship == 'heteromycorrhizal') {
      pcf_inhom_envelope <- pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed[[
        paste(relationship, genus_i, sep = '_')
      ]]
    }
    
    # Compute Observed - MC Mean
    df <- data.frame()
    df[1:(length(pcf_inhom_envelope$r)), 'genus'] = genus_i
    df[1:(length(pcf_inhom_envelope$r)), 'relationship'] = relationship
    df[1:(length(pcf_inhom_envelope$r)), 'r'] = pcf_inhom_envelope$r
    df[1:(length(pcf_inhom_envelope$hi)), 'hi'] = pcf_inhom_envelope$hi
    df[1:(length(pcf_inhom_envelope$lo)), 'lo'] = pcf_inhom_envelope$lo
    df[1:(length(pcf_inhom_envelope$obs)), 'obs'] = pcf_inhom_envelope$obs
    df[1:(length(pcf_inhom_envelope$r)), 'difference'] = pcf_inhom_envelope$obs - pcf_inhom_envelope$mmean
    pcf_inhom_genera_differences <- rbind(pcf_inhom_genera_differences, df)
  }
}

# make significance another column variable
# if obs > hi OR obs < lo, then significant, i.e. outside MC confidence envelope
pcf_inhom_genera_differences <- pcf_inhom_genera_differences %>%
  mutate(
    significant = ifelse( (obs > hi | obs < lo) , T, F)
  )

# convert genus to factor so it orders properly
pcf_inhom_genera_differences$genus <- factor(pcf_inhom_genera_differences$genus, levels = subset_genera)



# plot differences in MC and empirical pcf
png('./figs/inhomogeneous_pcf_differences_stem_sprouts_removed_Acer_cutoff_10.png', width = 1200, height = 600)
ggplot(pcf_inhom_genera_differences) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "darkseagreen") + 
  geom_point(aes(x = r, y = difference, color = relationship, shape = significant), size = 4) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1)) +
  facet_wrap(. ~ genus, ncol = 4) +
  theme_minimal() +
  labs(x = "r (m)", y = "pcf_inhom (obs) - pcf_inhom (MC mean)") +
  ylim(-4, 2) +
  scale_color_manual(values = c(
    "congeneric" = "#1F78B4", 
    "conmycorrhizal_heterogeneric" = "#33A02C", 
    "heteromycorrhizal" = "#6A3D9A"
  )) +
  theme(
    axis.text = element_text(size = 20),         # Axis tick labels
    axis.title = element_text(size = 22),        # Axis titles
    strip.text = element_text(size = 22),        # Facet labels
    legend.text = element_text(size = 20),       # Legend labels
    legend.title = element_text(size = 22)       # Legend title
  )
dev.off()


# all genera: inhomogeneous pcf: congeneric ----

# Create lists to store Monte Carlo envelopes
pcf_inhom_congeneric_envelopes_stem_sprouts_removed <- list()

# Loop through each genus
for (genus_i in genera) {
  # Create a new point pattern object with genus_i_sapling and congeneric EM adults
  temp_census <- census[which(census$genus == genus_i),]

  # Create a new ppp object for congenerics
  ppp_congeneric <- ppp(
    x = temp_census$x,
    y = temp_census$y,
    window = study_window,
  )
  # Compute Monte Carlo envelope for congenerics
  pcf_inhom_congeneric_envelopes_stem_sprouts_removed[[paste('congeneric', genus_i, sep = '_')]] <- envelope(
    ppp_congeneric, 
    pcfinhom, 
    nsim = num_sim, 
    r = r_vals
  )
}

# save the results
save(pcf_inhom_congeneric_envelopes_stem_sprouts_removed,
     file = './output/pcf_inhom_congeneric_envelopes_stem_sprouts_removed.RData')

# all genera: inhomogeneous pcf: heterogeneric ----
# Create lists to store Monte Carlo envelopes
pcfcross_inhom_all_heterogeneric_envelopes_stem_sprouts_removed <- list()

# Loop through each EM genus
for (genus_i in genera) {
  # Define the mark for saplings of genus i

  # Create a new point pattern object with genus_i_sapling and heterogeneric adults
  temp_census <- census
  temp_census[which(temp_census$genus == genus_i), 'marks'] <- genus_i
  temp_census[which(temp_census$genus != genus_i), 'marks'] <- 'heterogeneric'
  temp_census <- temp_census %>% drop_na(marks)
  temp_census$marks <- as.factor(temp_census$marks)
  
  # Create a new ppp object
  ppp_heterogeneric <- ppp(
    x = temp_census$x,
    y = temp_census$y,
    window = study_window,
    marks = temp_census$marks
  )
  
  # Compute Monte Carlo envelope
  pcfcross_inhom_all_heterogeneric_envelopes_stem_sprouts_removed[[
    paste('heterogeneric', genus_i, sep = '_')
  ]] <- envelope(
    ppp_heterogeneric, 
    pcfcross.inhom, 
    i = genus_i, 
    j = 'heterogeneric', 
    nsim = num_sim, 
    r = r_vals,
    # rlabel: each simulated pattern is generated by evaluating rlabel(ppp) and 
    # consists of a randomly-relabeled version of the ppp
    simulate = expression(rlabel(ppp_heterogeneric))
  )
}

# save the results
save(pcfcross_inhom_all_heterogeneric_envelopes_stem_sprouts_removed,
     file = './output/pcfcross_inhom_all_heterogeneric_envelopes_stem_sprouts_removed.RData')

# all genera: inhomogeneous pcf:conmycorrhizal heterogeneric ----


# Create lists to store Monte Carlo envelopes
pcfcross_inhom_all_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed <- list()
# Loop through each EM genus
for (genus_i in genera) {
  # define mycorrhizal type of genus i
  mycorrhizal_type_i <- ifelse(genus_i %in% em_genera, 'EM', 'AM')
  
  # Identify all conmycorrhizal adults except genus i (conmycorrhizal_heterogeneric adults)
  conmycorrhizal_heterogeneric_genera <- if (mycorrhizal_type_i == 'EM') {
    em_genera[em_genera != genus_i]
  } else {
    am_genera[am_genera != genus_i]
  }
  
  # Create a new point pattern object with genus_i_sapling and conmycorrhizal_heterogeneric EM adults
  temp_census <- census
  temp_census[which(temp_census$genus == genus_i), 
              'marks'] <- genus_i
  temp_census[which(temp_census$genus %in% conmycorrhizal_heterogeneric_genera), 
              'marks'] <- paste('non', genus_i, "conmycorrhizal_stem", sep = "_")
  temp_census <- temp_census %>% drop_na(marks)
  temp_census$marks <- as.factor(temp_census$marks)
  
  # Create a new ppp object
  ppp_conmycorrhizal_heterogeneric <- ppp(
    x = temp_census$x,
    y = temp_census$y,
    window = study_window,
    marks = temp_census$marks
  )
  
  # Compute Monte Carlo envelope
  pcfcross_inhom_all_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed[[paste('conmycorrhizal_heterogeneric', genus_i, sep = '_')]] <- envelope(
    ppp_conmycorrhizal_heterogeneric, 
    pcfcross.inhom, 
    i = genus_i, 
    j = paste('non', genus_i, "conmycorrhizal_stem", sep = "_"), 
    nsim = num_sim, 
    r = r_vals,
    simulate = expression(rlabel(ppp_conmycorrhizal_heterogeneric))  # random label permutation
  )
}

# save the results
save(pcfcross_inhom_all_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed,
     file = './output/pcfcross_inhom_all_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed.RData')


# all genera: inhomogeneous pcf: heteromycorrhizal ----
# Create list to store Monte Carlo envelopes
pcfcross_inhom_all_heteromycorrhizal_envelopes_stem_sprouts_removed <- list()
# Loop through each EM genus
for (genus_i in genera) {
  # define mycorrhizal type of genus i
  mycorrhizal_type_i <- ifelse(genus_i %in% em_genera, 'EM', 'AM')
  
  # Identify all heteromycorrhizal adults of genus i (heteromycorrhizal adults)
  heteromycorrhizal_genera <- if (mycorrhizal_type_i == 'EM') {
    am_genera
  } else {
    em_genera
  }
                      
  # Create a new point pattern object with genus_i_sapling and heteromycorrhizal adults
  temp_census <- census
  temp_census[which(temp_census$genus == genus_i), 
              'marks'] <- genus_i
  temp_census[which(temp_census$genus %in% heteromycorrhizal_genera), 
              'marks'] <- 'heteromycorrhizal_stem'
  temp_census <- temp_census %>% drop_na(marks)
  temp_census$marks <- as.factor(temp_census$marks)
  
  # Create a new ppp object
  ppp_heteromycorrhizal <- ppp(
    x = temp_census$x,
    y = temp_census$y,
    window = study_window,
    marks = temp_census$marks
  )
  
  # Compute Monte Carlo envelope
  pcfcross_inhom_all_heteromycorrhizal_envelopes_stem_sprouts_removed[[
    paste('heteromycorrhizal', genus_i, sep = '_')
  ]] <- envelope(
    ppp_heteromycorrhizal, 
    pcfcross.inhom, 
    i = genus_i, 
    j = 'heteromycorrhizal_stem', 
    nsim = num_sim, 
    r = r_vals,
    simulate = expression(rlabel(ppp_heteromycorrhizal))
  )
}

# save the results
save(pcfcross_inhom_all_heteromycorrhizal_envelopes_stem_sprouts_removed,
     file = './output/pcfcross_inhom_all_heteromycorrhizal_envelopes_stem_sprouts_removed.RData')

# all genera: inhomogeneous pcf plots ----

# load data
load('./output/pcf_inhom_congeneric_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_all_heterogeneric_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_all_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_all_heteromycorrhizal_envelopes_stem_sprouts_removed.RData')

# save em figure
png('./figs/inhomogeneous_pcf_by_genus_EM_stem_sprouts_removed.png', width = 1500, height = 1500)
par(mfrow = c(7, 4))
for (genus_i in em_genera) {
  plot(
    pcf_inhom_congeneric_envelopes_stem_sprouts_removed[[paste('congeneric', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with', genus_i, sep = ' '),
    ylim = c(0, 6),  ylab = 'pcf',
    xlim = c(0,20), xlab = 'radius (m)',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
   plot(
     pcfcross_inhom_all_heterogeneric_envelopes_stem_sprouts_removed[[paste('heterogeneric', genus_i, sep = '_')]], 
     main = paste(genus_i, 'with heterogeneric stems', sep = ' '),
     ylim = c(0, 6), ylab = 'pcf cross',
     xlim = c(0,20), xlab = 'radius (m)',
     legend = F
   )
   abline(h = 1, col = "darkseagreen", lty = 2)
   plot(
     pcfcross_inhom_all_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed[[paste('conmycorrhizal_heterogeneric', genus_i, sep = '_')]], 
     main = paste(genus_i, 'with heterogeneric EM stems', sep = ' '),
     ylim = c(0, 6), ylab = 'pcf cross',
     xlim = c(0,20), xlab = 'radius (m)',
     legend = F
   )
   abline(h = 1, col = "darkseagreen", lty = 2)
   plot(
     pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed[[paste('heteromycorrhizal', genus_i, sep = '_')]], 
     main = paste(genus_i, 'with AM stems', sep = ' '),
     ylim = c(0, 6),  ylab = 'pcf cross',
     xlim = c(0,20), xlab = 'radius (m)',
     legend = F
   )
   abline(h = 1, col = "darkseagreen", lty = 2)
}
dev.off()

# save am figure
png('./figs/inhomogeneous_pcf_cross_by_genus_AM_stem_sprouts_removed.png', width = 750, height = 500)
par(mfrow = c(3, 5))
for (genus_i in am_genera) {
  plot(
    pcf_inhom_congeneric_envelopes_stem_sprouts_removed[[paste('congeneric', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with', genus_i, 'adults', sep = ' '),
    ylim = c(0, 6),  ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_all_heterogeneric_envelopes_stem_sprouts_removed[[paste('heterogeneric', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with heterogeneric adults', sep = ' '),
    ylim = c(0, 6), ylab = 'pcf cross',
    xlab = 'radius (m)',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_all_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed[[paste('conmycorrhizal_heterogeneric', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with heterogeneric AM adults', sep = ' '),
    ylim = c(0, 6), ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
  plot(
    pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed[[paste('heteromycorrhizal', genus_i, sep = '_')]], 
    main = paste(genus_i, 'with EM adults', sep = ' '),
    ylim = c(0, 6),  ylab = 'pcf cross',
    legend = F
  )
  abline(h = 1, col = "darkseagreen", lty = 2)
}
dev.off()

# save figure with select differences 

# load data
load('./output/pcf_inhom_congeneric_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_all_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed.RData')
load('./output/pcfcross_inhom_all_heteromycorrhizal_envelopes_stem_sprouts_removed.RData')

relationship_list <- c('congeneric', 'conmycorrhizal_heterogeneric', 'heteromycorrhizal')

# Create an empty list to store residuals
pcf_inhom_genera_differences <- data.frame()
# Compute the difference for each sapling-adult pair
for (genus_i in genera) {
  for (relationship in relationship_list) {
    # Extract Monte Carlo envelope results
    
    if (relationship == 'congeneric') {
      pcf_inhom_envelope <- pcfcross_inhom_congeneric_envelopes_stem_sprouts_removed[[
        paste(relationship, genus_i, sep = '_')
      ]]
    }
    else if (relationship == 'conmycorrhizal_heterogeneric') {
      pcf_inhom_envelope <- pcfcross_inhom_heterogeneric_conmycorrhizal_envelopes_stem_sprouts_removed[[
        paste(relationship, genus_i, sep = '_')
      ]]
    }
    else if (relationship == 'heteromycorrhizal') {
      pcf_inhom_envelope <- pcfcross_inhom_heteromycorrhizal_envelopes_stem_sprouts_removed[[
        paste(relationship, genus_i, sep = '_')
      ]]
    }
    
    # Compute Observed - MC Mean
    df <- data.frame()
    df[1:(length(pcf_inhom_envelope$r)), 'genus'] = genus_i
    df[1:(length(pcf_inhom_envelope$r)), 'relationship'] = relationship
    df[1:(length(pcf_inhom_envelope$r)), 'r'] = pcf_inhom_envelope$r
    df[1:(length(pcf_inhom_envelope$hi)), 'hi'] = pcf_inhom_envelope$hi
    df[1:(length(pcf_inhom_envelope$lo)), 'lo'] = pcf_inhom_envelope$lo
    df[1:(length(pcf_inhom_envelope$obs)), 'obs'] = pcf_inhom_envelope$obs
    df[1:(length(pcf_inhom_envelope$r)), 'difference'] = pcf_inhom_envelope$obs - pcf_inhom_envelope$mmean
    pcf_inhom_genera_differences <- rbind(pcf_inhom_genera_differences, df)
  }
}

# make significance another column variable
# if obs > hi OR obs < lo, then significant, i.e. outside MC confidence envelope
pcf_inhom_genera_differences <- pcf_inhom_genera_differences %>%
  mutate(
    significant = ifelse( (obs > hi | obs < lo) , T, F)
  )

# convert genus to factor so it orders properly
pcf_inhom_genera_differences$genus <- factor(pcf_inhom_genera_differences$genus, levels = genera)



# plot differences in MC and empirical pcf
png('./figs/inhomogeneous_pcf_differences_stem_sprouts_removed_Acer_cutoff_10.png', width = 1200, height = 600)
ggplot(pcf_inhom_genera_differences) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "darkseagreen") + 
  geom_point(aes(x = r, y = difference, color = relationship, shape = significant), size = 4) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1)) +
  facet_wrap(. ~ genus, ncol = 4) +
  theme_minimal() +
  labs(x = "r (m)", y = "pcf_inhom (obs) - pcf_inhom (MC mean)") +
  ylim(-4, 2) +
  scale_color_manual(values = c(
    "congeneric" = "#1F78B4", 
    "conmycorrhizal_heterogeneric" = "#33A02C", 
    "heteromycorrhizal" = "#6A3D9A"
  )) +
  theme(
    axis.text = element_text(size = 20),         # Axis tick labels
    axis.title = element_text(size = 22),        # Axis titles
    strip.text = element_text(size = 22),        # Facet labels
    legend.text = element_text(size = 20),       # Legend labels
    legend.title = element_text(size = 22)       # Legend title
  )
dev.off()
# Gcross ----


#$G_{ij}(r)$ gives the cumulative probability that the nearest neighbor of type j
# is within a radius of size r from a tree/sapling of type i. So for example, 
# if i is EM saplings, j is EM adults, then $G_{ij}(6)$ is the probability that 
# an EM sapling has encountered the nearest EM adult within a radius of 6m. 

# The cool thing about this distribution is that we can compare it to a random
# chance distribution. So using our example, we can compare the probability that
# an EM sapling has encountered a the nearest EM adult within a given radius for
# our data, and compare that to what we would expect if EM adults and EM 
# saplings were randomly distributed. 

# The only thing we need to know to calculate the random distribution is how 
# dense trees of type i and j are within our point pattern. This is because if 
# trees of type i are more densely distributed in the plot, we are more likely 
# to encounter them by random chance.

# The form of the random distribution is 

# $$G_{ij}(r) = 1-e^{-\lambda_j\pi r^2}$$

Gcross_results <- list()

# Compute Gcross for each sapling-adult pair
for (pair in sapling_adult_pairs) {
  sapling <- pair[1]
  adult <- pair[2]
  
  # Compute Gcross function
  Gcross_results[[paste0(adult, "_", sapling)]] <- Gcross(
    ppp_subset_census,  
    i = adult, 
    j = sapling
  )
}

# export for plotting
save(Gcross_results, file = './output/Gcross_results.RData')

# Plot results
par(mfrow = c(2, 2))
lapply(names(Gcross_results), function(name) {
  plot(Gcross_results[[name]], main = paste("G-cross:", gsub("_", " ", name)), xlim = c(0,15))
})

# Create an empty list to store MC envelopes
Gcross_envelopes <- list()

# Compute MC envelopes for each sapling-adult pair
for (pair in sapling_adult_pairs) {
  sapling <- pair[1]
  adult <- pair[2]
  
  # Compute Monte Carlo envelope for Gcross
  Gcross_envelopes[[paste0(adult, "_", sapling)]] <- envelope(
    ppp_subset_census, 
    Gcross, 
    i = adult, 
    j = sapling, 
    nsim = num_sim, 
    r = r_vals,
    simulate = expression(rlabel(ppp_subset_census))
  )
}

# export the results for plotting
save(Gcross_envelopes, file = './output/Gcross_envelopes.RData')

lapply(names(Gcross_envelopes), function(name) {
  plot(
    Gcross_envelopes[[name]], 
    main = gsub("_", " ", name),
    xlim = c(0,15),
    ylim = c(0, 1)
  )
}
)

# Mark correlation ----
# Compute Mark Correlation Function for Mycorrhizal Type & Size Class
mcf_mycorrhizal <- markcorr(ppp_subset_census, r = r_vals)

# Plot results
plot(mcf_mycorrhizal, 
     main = "Mark Correlation Function for Mycorrhizal Type & Size Class",
     xlim = c(0,15))
# mushroom dance mushroom dance


# Compute Monte Carlo envelope for Mark Correlation Function
mcf_mycorrhizal_env <- envelope(
  ppp_subset_census, 
  markcorr, 
  nsim = num_sim, 
  r = r_vals, 
  simulate = expression(rlabel(ppp_subset_census))
)

# Plot results with Monte Carlo envelope
plot(mcf_mycorrhizal_env, 
     main = "Monte Carlo Envelope for Mycorrhizal Type & Size Class MCF",
     xlim = c(0,15)
     )

# Thomas cluster models by genus ----

# generate Thomas cluster models for each genus
# method = 'mincon', model will be fitted by minimum contrast estimation:
# searches for the parameters sigma, mu, and kappa that minimize the squared 
# difference between observed and theoretical K over a range of distances:
# argmin_\theta\in_{r_min}^{r_max}[\hat{K}(r)-K_{model}(r;\sigma, \mu, \kappa)]^2w(r)dr
# where w is a weighting function, often w(r) = r^q, with q = 0.25 or q = 2
genus_thomas_models <- lapply(genus_ppps, function(ppp) {
  kppm(ppp ~ 1, clusters = "Thomas", method = 'clik2')
})

genus_thomas_models_with_soil_moisture <- lapply(genus_ppps, function(ppp) {
  kppm(ppp ~ soil_moisture, clusters = "Thomas", 
       data = list(soil_moisture = soil_moisture_smooth),
       method = 'clik2')
})
# save the genus thomas models with soil moisture
save(genus_thomas_models_with_soil_moisture, file = './output/genus_thomas_models_with_soil_moisture.Rdata')

# Initialize comparison table
aic_table <- tibble()

# calculate difference in AIC when including soil moisture in the thomas cluster model
for (genus in genera) {
  hom_model <- genus_thomas_models[[genus]]
  inhom_model <- genus_thomas_models_with_soil_moisture[[genus]]
  # Compute AICs
  aic_hom <- AIC(hom_model)
  aic_inhom <- AIC(inhom_model)
  delta_aic <- aic_hom - aic_inhom
  aic_table <- bind_rows(aic_table, tibble(
    genus = genus,
    aic_hom = aic_hom,
    aic_inhom = aic_inhom,
    delta_aic = delta_aic
  ))
}

# view result
aic_table

thomas_parameters <- tibble()

for (genus in genera) {
  model <- genus_thomas_models_with_soil_moisture[[genus]]
  kappa <- model$modelpar["kappa"]
  sigma <- model$modelpar["sigma"]
  # Use mean fitted intensity
  lambda_mean <- mean(model$lambda)
  mu_est <- lambda_mean / kappa
  thomas_parameters <- bind_rows(thomas_parameters, tibble(
    genus = genus,
    sigma = sigma,
    kappa = kappa,
    lambda = lambda_mean,
    mu_est = mu_est
  ))
}

# sigma is the dispersal range, 1 standard deviation of seed shadow
# mu is the average number of offpsring per parent 
# kappa is the density of parent points (i.e. effective reproductive adults per m^2)

# homogeneous pcf envelopes
Thomas_cluster_hom_pcf_envelopes <- list()
for (i in 1:(length(genera)+1)) {
  genus <- names(genus_thomas_models[i])
  pcf_envelope <- envelope(genus_thomas_models[[i]],
                           fun = pcf,
                           nsim = 99,
                           simulate = expression(simulate(genus_thomas_models[[i]])[[1]]),
                           global = TRUE, 
                           correction = 'isotropic')
  Thomas_cluster_inhom_pcf_envelopes[[genus]] <- pcf_envelope
  
}
save(Thomas_cluster_hom_pcf_envelopes, file = './output/Thomas_cluster_hom_pcf_envelopes.Rdata')

load('./output/Thomas_cluster_hom_pcf_envelopes.Rdata')
par(mfrow = c(4,2))
for (genus in genera) {
  plot(Thomas_cluster_hom_pcf_envelopes[[genus]], main = genus, xlim = c(0,20), ylim = c(-5,5))
  # add null expectation
  abline(h = 1, col = "darkseagreen", lty = 2)
}
dev.off()

# INHOMOGENEOUS ENVELOPES ----
# plot method = mincon 
load('./output/Thomas_cluster_inhom_pcf_envelopes.Rdata')
par(mfrow = c(4,2))
for (genus in genera) {
  plot(Thomas_cluster_inhom_pcf_envelopes[[genus]], 
       main = genus, 
       xlim = c(0,20), 
       ylim = c(0, 6))
  # add null expectation
  abline(h = 1, col = "darkseagreen", lty = 2)
}
dev.off()

# inhomogeneous pcf envelopes (NOT pcf cross) with clik2
Thomas_cluster_inhom_pcf_envelopes <- list()
for (i in 1:(length(genera)+1)) {
  genus <- names(genus_thomas_models[i])
  pcf_envelope <- envelope(genus_thomas_models[[i]],
                  fun = pcfinhom,
                  nsim = 99,
                  simulate = expression(simulate(genus_thomas_models[[i]])[[1]]),
                  global = TRUE, 
                  correction = 'isotropic')
  Thomas_cluster_inhom_pcf_envelopes[[genus]] <- pcf_envelope
}
Thomas_cluster_inhom_pcf_envelopes_clik2 <- Thomas_cluster_inhom_pcf_envelopes
save(Thomas_cluster_inhom_pcf_envelopes_clik2, file = './output/Thomas_cluster_inhom_pcf_envelopes_clik2.Rdata')


# plot method = clik2 
load('./output/Thomas_cluster_inhom_pcf_envelopes_clik2.Rdata')
par(mfrow = c(4,2))
for (genus in genera) {
  plot(Thomas_cluster_inhom_pcf_envelopes_clik2[[genus]], 
       main = genus, 
       xlim = c(0,20), 
       ylim = c(0, 6))
  # add null expectation
  abline(h = 1, col = "darkseagreen", lty = 2)
}
dev.off()

# plot method = mincon + soil moisture
load('./output/Thomas_cluster_inhom_pcf_envelopes_with_soil_moisture.Rdata')
par(mfrow = c(4,2))
for (genus in genera) {
  plot(Thomas_cluster_inhom_pcf_envelopes_with_soil_moisture[[genus]], 
       main = genus, 
       xlim = c(0,20), 
       ylim = c(0, 6))
  # add null expectation
  abline(h = 1, col = "darkseagreen", lty = 2)
}
dev.off()

# inhomogeneous envelopes with soil moisture data, method = clik2
Thomas_cluster_inhom_pcf_envelopes_clik2_sm <- list()
for (i in 1:(length(genera)+1)) {
  genus <- names(genus_thomas_models_with_soil_moisture[i])
  pcf_envelope <- envelope(genus_thomas_models_with_soil_moisture[[i]],
                           fun = pcfinhom,
                           nsim = 99,
                           simulate = expression(simulate(genus_thomas_models_with_soil_moisture[[i]])[[1]]),
                           global = TRUE, 
                           correction = 'isotropic')
  Thomas_cluster_inhom_pcf_envelopes_clik2_sm[[genus]] <- pcf_envelope
}
save(Thomas_cluster_inhom_pcf_envelopes_clik2_sm, file = './output/Thomas_cluster_inhom_pcf_envelopes_with_soil_moisture_clik2.Rdata')


# plot method = clik2 with soil moisture
load('./output/Thomas_cluster_inhom_pcf_envelopes_with_soil_moisture_clik2.Rdata')
par(mfrow = c(4,2))
for (genus in genera) {
  plot(Thomas_cluster_inhom_pcf_envelopes_clik2_sm[[genus]], 
       main = genus, 
       xlim = c(0,20), 
       ylim = c(0, 6))
  # add null expectation
  abline(h = 1, col = "darkseagreen", lty = 2)
}
dev.off()


# compare Thomas and empirical sapling pcf: genus----

# Create a list of ppp objects, one for each genus
size_class_genus_dfs_list <- list()
for (genus in genera) {
  for (size_class in c('adult', 'sapling')) {
    df <- subset_census[
      which((subset_census$genus == genus) & 
              (subset_census$size_class == size_class)),
      ]
    name <- paste(size_class, genus, sep = ' ')
    size_class_genus_dfs_list[[name]] <- df
  }
}

# generate point patterns for each genus size class combination
genus_size_class_ppps <- lapply(
  size_class_genus_dfs_list, function(subset_census) {
  ppp(x = subset_census$x,
      y = subset_census$y,
      window = study_window)
    }
  )

# 
# # Initialize lists
# pcf_obs_list <- list()
# pcf_thomas_list <- list()
# for (genus in genera) {
#   # Subset saplings and adults
#   saplings <- genus_size_class_ppps[[paste('sapling', genus, sep = ' ')]]
#   adults <- genus_size_class_ppps[[paste('adult', genus, sep = ' ')]]
#   
#   obs_multi <- superimpose(sapling = saplings, adult = adults)
#   
#   # Compute observed cross-pcf
#   pcf_obs <- pcfcross(obs_multi, i = "sapling", j = "adult", correction = "isotropic")
#   pcf_obs_list[[genus]] <- pcf_obs
#   
#   # Simulate saplings from Thomas model
#   sim_saps <- simulate(genus_thomas_models[[genus]])[[1]]
#   sim_saps <- subset(sim_saps, inside.owin(sim_saps$x, sim_saps$y, pattern$window))
#   
#   # Combine simulated saplings with real adults
#   sim_multi <- superimpose(adult = adults, sapling = sim_saps)
# 
#   # Compute cross-pcf for Thomas model
#   pcf_thomas <- pcfcross(sim_multi, i = "sapling", j = "adult", correction = "isotropic")
#   pcf_thomas_list[[genus]] <- pcf_thomas
# }
# 
# # Combine all into one long tibble
# hom_pcf_df <- map_dfr(genera, function(genus) {
#   tibble(
#     r = pcf_thomas_list[[genus]]$r,
#     obs = pcf_obs_list[[genus]]$iso,
#     thomas = pcf_thomas_list[[genus]]$iso
#   ) %>%
#     pivot_longer(cols = c("obs", "thomas"), names_to = "source", values_to = "g_r") %>%
#     mutate(genus = genus)
# })
# 
# 
# # Plot homogeneous pcf results
# png('./figs/thomas_vs_obs_hom_pcf_by_genus.png')
# ggplot(all_pcf_df, aes(x = r, y = g_r, color = source)) +
#   geom_line() +
#   geom_hline(yintercept = 1, linetype = "dashed", color = "darkgreen") +
#   facet_wrap(~ genus, scales = "free_y") +
#   scale_color_manual(values = c("obs" = "blue", "thomas" = "black")) +
#   theme_minimal() +
#   labs(y = "g(r)", x = "Distance (r)", color = "") +
#   xlim(c(0,20)) + ylim(c(0, 6))
# dev.off()

# inhomogeneous thomas
# Initialize lists
pcf_obs_list <- list()
pcf_thomas_list <- list()
for (genus in genera) {
  # Subset saplings and adults
  saplings <- genus_size_class_ppps[[paste('sapling', genus, sep = ' ')]]
  adults <- genus_size_class_ppps[[paste('adult', genus, sep = ' ')]]
  
  obs_multi <- superimpose(sapling = saplings, adult = adults)
  
  # Compute observed cross-pcf
  pcf_obs <- pcfcross.inhom(obs_multi, i = "sapling", j = "adult", correction = "isotropic")
  pcf_obs_list[[genus]] <- pcf_obs
  
  # Simulate saplings from Thomas model
  sim_saps <- simulate(genus_thomas_models_with_soil_moisture[[genus]])[[1]]

  # Combine simulated saplings with real adults
  sim_multi <- superimpose(adult = adults, sapling = sim_saps)
  
  # Compute cross-pcf for Thomas model
  pcf_thomas <- pcfcross.inhom(sim_multi, i = "sapling", j = "adult", correction = "isotropic")
  pcf_thomas_list[[genus]] <- pcf_thomas
}

# Combine all into one long tibble
inhom_pcf_df <- map_dfr(genera, function(genus) {
  tibble(
    r = pcf_thomas_list[[genus]]$r,
    obs = pcf_obs_list[[genus]]$iso,
    thomas = pcf_thomas_list[[genus]]$iso
  ) %>%
    pivot_longer(cols = c("obs", "thomas"), names_to = "source", values_to = "g_r") %>%
    mutate(genus = genus)
})


# Plot inhomogeneous pcf results, Thomas v observed
png('./figs/thomas_vs_obs_inhom_pcf_by_genus.png', width = 1000, height = 1000)
ggplot(inhom_pcf_df, aes(x = r, y = g_r, color = source)) +
  geom_line() +
  geom_hline(yintercept = 1, linetype = "dashed", color = "darkgreen") +
  facet_wrap(~ genus, scales = "free_y") +
  scale_color_manual(values = c("obs" = "black", "thomas" = "red")) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 22),        # Axis tick labels
    axis.title = element_text(size = 24),       # Axis titles
    strip.text = element_text(size = 22),       # Facet labels
    legend.text = element_text(size = 22)       # legend text
  ) +
  labs(y = "g(r)", x = "Distance (r)", color = "")  +
  xlim(c(0,20)) + ylim(c(0, 4))
dev.off()


# Thomas cluster models by species ----

# generate Thomas cluster models for each species
# method = 'mincon', model will be fitted by minimum contrast
# estimation, that is, by matching the theoretical K-function of the model to
# the empirical K-function of the data
latin_name_thomas_models <- lapply(species_ppps, function(pp) {
  kppm(pp ~ 1, clusters = "Thomas")
})

thomas_params_df <- tibble()
# Extract cluster parameters from each model
for (i in 1:length(species_thomas_models)) { 
  species <- names(species_thomas_models[i])
  model <- species_thomas_models[[i]]
  n <- model$X$n
  sigma <- model$Fit$mcfit$modelpar["sigma"]
  mu <- model$Fit$mcfit$modelpar["mu"]
  kappa <- model$Fit$mcfit$modelpar["kappa"]
  row = c(species = species, n = n, kappa, sigma, mu)
  thomas_params_df = bind_rows(thomas_params_df, row)
}
# sigma is the dispersal range, 1 standard deviation of seed shadow
# mu is the average number of offpsring per parent 
# kappa is the density of parent points (i.e. effective reproductive adults per m^2)

# clik2 method
# based on maximizing log composite likelihood, which is based on pcf
# can calculate AIC
# mu is not estimated directly
latin_name_thomas_models <- lapply(species_ppps, function(ppp) {
  kppm(ppp ~ 1, clusters = "Thomas", method = 'clik2')
})
latin_name_thomas_models_with_soil_moisture <- lapply(species_ppps, function(ppp) {
  kppm(ppp ~ soil_moisture, clusters = "Thomas", 
       data = list(soil_moisture = soil_moisture_smooth),
       method = 'clik2')
})

# Initialize comparison table
aic_table <- tibble()
# calculate difference in AIC when including soil moisture in the thomas cluster model
latin_name_list = unique(subset_census$latin_name)
for (species in latin_name_list) {
  hom_model <- latin_name_thomas_models[[species]]
  inhom_model <- latin_name_thomas_models_with_soil_moisture[[species]]
  # Compute AICs
  aic_hom <- AIC(hom_model)
  aic_inhom <- AIC(inhom_model)
  delta_aic <- aic_hom - aic_inhom
  aic_table <- bind_rows(aic_table, tibble(
    species = species,
    aic_hom = aic_hom,
    aic_inhom = aic_inhom,
    delta_aic = delta_aic
  ))
}
# view result
aic_table

#look at parameters
thomas_parameters <- tibble()
for (species in latin_name_list) {
  model <- latin_name_thomas_models_with_soil_moisture[[species]]
  kappa_sm <- model$modelpar["kappa"]
  sigma_sm <- model$modelpar["sigma"]
  # Use mean fitted intensity
  lambda_mean <- mean(model$lambda)
  mu_est_sm <- lambda_mean / kappa_sm
  model <- latin_name_thomas_models[[species]]
  kappa <- model$modelpar["kappa"]
  sigma <- model$modelpar["sigma"]
  # Use mean fitted intensity
  lambda_mean <- mean(model$lambda)
  mu_est <- lambda_mean / kappa
  thomas_parameters <- bind_rows(thomas_parameters, tibble(
    species = species,
    kappa = kappa,
    kappa_sm = kappa_sm,
    sigma = sigma,
    sigma_sm = sigma_sm,
    mu_est = mu_est,
    mu_est_sm = mu_est_sm
  ))
}
thomas_parameters


# compare Thomas and empirical sapling pcf: species ----
# Create a list of ppp objects, one for each genus
size_class_latin_name_dfs_list <- list()
for (latin_name in latin_name_list) {
  for (size_class in c('adult', 'sapling')) {
    df <- subset_census[
      which((subset_census$latin_name == latin_name) & 
              (subset_census$size_class == size_class)),
    ]
    name <- paste(size_class, latin_name, sep = ' ')
    size_class_latin_name_dfs_list[[name]] <- df
  }
}

# generate point patterns for each latin_name size class combination
latin_name_size_class_ppps <- lapply(
  size_class_latin_name_dfs_list, function(subset_census) {
    ppp(x = subset_census$x,
        y = subset_census$y,
        window = study_window)
  }
)
# inhomogeneous thomas
# Initialize lists
pcf_obs_list <- list()
pcf_thomas_list <- list()
for (latin_name in latin_name_list) {
  # Subset saplings and adults
  saplings <- latin_name_size_class_ppps[[paste('sapling', latin_name, sep = ' ')]]
  adults <- latin_name_size_class_ppps[[paste('adult', latin_name, sep = ' ')]]
  
  obs_multi <- superimpose(sapling = saplings, adult = adults)
  
  # Compute observed cross-pcf
  pcf_obs <- pcfcross.inhom(obs_multi, i = "sapling", j = "adult", correction = "isotropic")
  pcf_obs_list[[latin_name]] <- pcf_obs
  
  # Simulate saplings from Thomas model
  sim_saps <- simulate(latin_name_thomas_models_with_soil_moisture[[latin_name]])[[1]]
  
  # Combine simulated saplings with real adults
  sim_multi <- superimpose(adult = adults, sapling = sim_saps)
  
  # Compute cross-pcf for Thomas model
  pcf_thomas <- pcfcross.inhom(sim_multi, i = "sapling", j = "adult", correction = "isotropic")
  pcf_thomas_list[[latin_name]] <- pcf_thomas
}

# Combine all into one long tibble
inhom_pcf_df <- map_dfr(latin_name_list, function(latin_name) {
  tibble(
    r = pcf_thomas_list[[latin_name]]$r,
    obs = pcf_obs_list[[latin_name]]$iso,
    thomas = pcf_thomas_list[[latin_name]]$iso
  ) %>%
    pivot_longer(cols = c("obs", "thomas"), names_to = "source", values_to = "g_r") %>%
    mutate(latin_name = latin_name)
})

# Ensure 'source' is a factor with desired plot order: Thomas first, obs second
inhom_pcf_df$source <- factor(inhom_pcf_df$source, levels = c("thomas", "obs"))

# Plot inhomogeneous pcf results, Thomas v observed
png('./figs/thomas_vs_obs_inhom_pcf_by_latin_name.png', width = 1100, height = 800)
ggplot(inhom_pcf_df, aes(x = r, y = g_r)) +
  geom_line(aes(color = source, linetype = source), size = 1) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "darkgreen") +
  facet_wrap(~ latin_name, scales = "free_y") +
  scale_color_manual(values = c("thomas" = "red", "obs" = "black")) +
  scale_linetype_manual(values = c("thomas" = "dashed", "obs" = "solid")) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 22),
    axis.title = element_text(size = 24),
    strip.text = element_text(size = 22),
    legend.text = element_text(size = 22),
    legend.title = element_blank()
  ) +
  labs(y = "g(r)", x = "Distance (r)") +
  xlim(c(0,20)) + ylim(c(0, 4))
dev.off()



# custom Thomas cluster model with empirical values ----


lambda <- genus_ppps[[genus]]$n / area.owin(study_window)
kappa  <- lambda / mu

sim_pattern <- rThomas(kappa = kappa, scale = sigma, mu = mu, win = study_window)

sim_pattern <- rThomas(kappa = known_kappa, 
                       scale = known_sigma, 
                       mu = known_mu, 
                       win = study_window)


# custom Thomas cluster model weighted by adult DBH ---- 
simulate_weighted_thomas <- function(adult_subset_census, sigma, dbh_power = 1, offspring_scaling = 1) {
  offspring_points <- list()
  
  for (i in 1:nrow(adult_subset_census)) {
    parent_x <- adult_subset_census$x[i]
    parent_y <- adult_subset_census$y[i]
    fecundity <- offspring_scaling * (adult_subset_census$dbh[i]^dbh_power)
    n_offspring <- rpois(1, lambda = fecundity)
    
    # Simulate offspring locations from bivariate normal
    offspring_x <- rnorm(n_offspring, mean = parent_x, sd = sigma)
    offspring_y <- rnorm(n_offspring, mean = parent_y, sd = sigma)
    
    offspring_points[[i]] <- data.frame(x = offspring_x, y = offspring_y)
  }
  
  offspring_df <- do.call(rbind, offspring_points)
  
  # Keep only points inside the plot window
  offspring_df <- subset(offspring_df, x >= 0 & x <= 400 & y >= 0 & y <= 400)
  
  ppp(x = offspring_df$x, y = offspring_df$y, window = owin(c(0, 400), c(0, 400)))
}

Simulated_Acer_ppp <- simulate_weighted_thomas(adult_subset_census[which(adult_subset_census$genus == 'Acer'),], sigma, dbh_power = 1, offspring_scaling = 1)
Simulated_Fraxinus_ppp <- simulate_weighted_thomas(adult_subset_census[which(adult_subset_census$genus == 'Fraxinus'),], sigma, dbh_power = 1, offspring_scaling = 1)
Simulated_Acer_ppp <- simulate_weighted_thomas(adult_subset_census[which(adult_subset_census$genus == 'Acer'),], sigma, dbh_power = 1, offspring_scaling = 1)

sapling_subset_census = subset_census[which(subset_census$size_class == 'sapling'),]

sapling_genus_ppps <- lapply(genus_list, function(sapling_subset_census) {
  ppp(x = sapling_subset_census$x,
      y = sapling_subset_census$y,
      window = owin(xrange = c(0, 400), yrange = c(0, 400)))
})


par(mfrow = c(1,2))
plot(actual_Fraxinus_sapling_ppp)
plot(Simulated_Fraxinus_ppp)

