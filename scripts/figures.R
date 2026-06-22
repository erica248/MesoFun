# forestGEO figures

# load libraries ----
library(tidyverse)
library(ggplot2)
library(gridExtra)
library(gganimate)
library(gifski)
library(viridis)
library(ggh4x) # for custom facet plots


# load data ----
soil_moisture <- read_csv('./data/soil_moisture/soil_moisture_clean.csv')
subset_census <- read_csv('./data/tree_census/first_census_subset_data.csv')
census <- read_csv('./data/tree_census/first_census.csv')
stakes <- read_csv('./data/stakes/stakes.csv')

# custom color palettes ----
red_and_black <- c(
  'yes' = 'red',
  'no' = 'black'
)

paired_blue_and_green <- c(
  "EM_adult"   = "#00441B",  # Dark green
  "EM_sapling" = "#B5DE2B",  # Greenish-yellow
  "AM_adult"   = "#08306B",  # Dark blue
  "AM_sapling" = "#6BAED6"   # Light blue
)

# census maps ----
# by genus
# by forest type
# maple-only
# ash-only
# pine-only
# oak-only
# Betula and Populus only
# shrub spp only
# pine-hazel

# canopy-forming species
ggplot() +
  geom_point(data = census[which(!(census$forest_type %in% c('other' ,'shrubs and small trees') )),],
             aes(x = x, y = y, color = forest_type, size = dbh), alpha = 0.6) +
  scale_color_viridis_d() +
  theme_minimal() +
  theme(text = element_text(size = 20),
        title = element_text(size = 20, face = "bold")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(x = "x (m)", y = "y (m)", 
       color = "canopy-forming species", 
       size = 'diameter at breast height (cm)')
ggsave('./figs/census_maps/canopy_forming_species.png', height = 8, width = 12, dpi = 300)

# canopy forming species < 10cm dbh
ggplot() +
  geom_point(data = census[which(
    !(census$forest_type %in% c('other' ,'shrubs and small trees', 'aspen or birch')) &
    census$dbh < 10
      ),],
             aes(x = x, y = y, color = forest_type, size = dbh), alpha = 0.6) +
  scale_size(range = c(1, 2)) +
  scale_color_viridis_d() +
  theme_minimal() +
  theme(text = element_text(size = 20),
        title = element_text(size = 20, face = "bold")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(x = "x (m)", y = "y (m)", 
       color = "canopy-forming species", 
       size = 'diameter at breast height (cm)')
ggsave('./figs/census_maps/canopy_forming_species_dbh_less_than_10.png', height = 8, width = 12, dpi = 300)

# canopy forming species >= 10cm dbh
ggplot() +
  geom_point(data = census[which(
    !(census$forest_type %in% c('other' ,'shrubs and small trees', 'aspen or birch')) &
      census$dbh >= 10
  ),],
  aes(x = x, y = y, color = forest_type, size = dbh), alpha = 0.6) +
  #scale_size(range = c(3, 6)) +
  scale_color_viridis_d() +
  geom_point(data = stakes, aes(x, y, fill = soil_sequenced), 
             shape = 21, color = 'black', size = 4) +
  scale_fill_manual(values = red_and_black) +
  theme_minimal() +
  theme(text = element_text(size = 20),
        title = element_text(size = 20, face = "bold")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(x = "x (m)", y = "y (m)", 
       color = "canopy-forming species", 
       size = 'diameter at breast height (cm)')
ggsave('./figs/census_maps/canopy_forming_species_dbh_ge_10.png', height = 8, width = 12, dpi = 300)


# canopy forming species with sequenced stakes
ggplot() +
  geom_point(data = census[which(!(census$forest_type %in% c('other' ,'shrubs and small trees') )),],
             aes(x = x, y = y, color = forest_type, size = dbh), alpha = 0.3) +
  geom_point(data = stakes, aes(x, y, fill = stand_type), 
             shape = 21, color = 'black', size = 6) +
  scale_color_viridis_d() +
  scale_fill_viridis_d() +
  theme_minimal() +
  theme(text = element_text(size = 20),
        title = element_text(size = 20, face = "bold")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(x = "x (m)", y = "y (m)", color = "tree species", size = 'diameter at breast height (cm)')
ggsave('./figs/census_maps/canopy_forming_species_w_sequenced_stakes.png', height = 8, width = 12, dpi = 300)

# stem map with all points and metagenome hyphal ingrowth core stakes as well as HTS sequenced stakes
ggplot() +
  geom_point(data = stakes, aes(x, y, fill = metagenomics), 
             shape = 21, color = 'black', size = 6) +
  geom_text(data = stakes, aes(x, y + 10, label = stake), size = 3) +
  theme_minimal() +
  scale_fill_viridis_d(option = 'C') +
  theme(text = element_text(size = 20),
        title = element_text(size = 20, face = "bold")) +
  labs(x = "x (m)", y = "y (m)", fill = 'metaG')
ggsave('./figs/census_maps/Metagenomics_and_HTS_stakes.pdf', height = 8.5, width = 11, dpi = 300)

ggplot() +
  geom_point(data = census[which(!(census$forest_type %in% c('other' ,'shrubs and small trees') )),],
             aes(x = x, y = y, color = forest_type, size = dbh), alpha = 0.6) +
  geom_point(data = stakes, aes(x, y, fill = oak_percent_basal_area), 
             shape = 21, color = 'black', size = 4) +
  scale_color_viridis_d() +
  scale_fill_viridis_c(option = 'A') +
  theme_minimal() +
  theme(text = element_text(size = 20),
        title = element_text(size = 20, face = "bold")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(x = "x (m)", y = "y (m)", color = "canopy-forming species", size = 'diameter at breast height (cm)')
ggsave('./figs/census_maps/canopy_forming_species_oak_percent_basal_area.png', height = 8, width = 12, dpi = 300)

# Quercus only
ggplot() +
  geom_point(data = census[which(census$species_code %in% c('QURU' ,'QUMA', 'QUXX')),],
             aes(x = x, y = y, color = species_code, size = dbh), alpha = 0.6) +
  geom_point(data = stakes, aes(x, y, fill = soil_sequenced), 
             shape = 21, color = 'black', size = 4) +
  scale_color_viridis_d() +
  scale_fill_manual(values = red_and_black) +
  theme_minimal() +
  theme(text = element_text(size = 20),
        title = element_text(size = 20, face = "bold")) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(x = "x (m)", y = "y (m)", color = "canopy-forming species", size = 'diameter at breast height (cm)')
ggsave('./figs/census_maps/oaks_and_sequenced_stakes.png', height = 8, width = 12, dpi = 300)

#  am/em sapling/adult distributions----


# Plot all trees with color-coded groups
ggplot(census, aes(x = x, y = y, color = mycorrhizal_type_size_class)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = paired_blue_and_green) +
  theme_minimal() +
  labs(x = "x (m)", y = "y (m)", color = "mycorrhizal type and size class")

# Faceted plot: EM vs. AM adults and saplings
ggplot(census[which(!is.na(census$mycorrhizal_type_size_class)),], aes(x = x, y = y, color = mycorrhizal_type_size_class)) +
  geom_point(alpha = 0.6, aes(size = dbh)) +
  facet_wrap(~ mycorrhizal_type) +
  scale_color_manual(values = paired_blue_and_green) +
  theme_minimal() +
  labs(x = "x (m)", y = "y (m)", color = "mycorrhizal type and size class")

plot_pair <- function(data, group1, group2) {
  ggplot(data %>% filter(mycorrhizal_type_size_class %in% c(group1, group2)),
         aes(x = x, y = y, color = mycorrhizal_type_size_class)) +
    geom_point(alpha = 0.6, size = 0.7) +
    scale_color_manual(values = paired_blue_and_green) +
    theme_minimal() + theme(legend.position = 'none') +
    labs(x = "x (m)", y = "y (m)")
}
# Generate plots using the function
plot_am_am <- plot_pair(census, "AM_adult", "AM_sapling")
plot_em_em <- plot_pair(census, "EM_adult", "EM_sapling")
plot_am_em <- plot_pair(census, "AM_adult", "EM_sapling")
plot_em_am <- plot_pair(census, "EM_adult", "AM_sapling")

# Arrange in a grid
grid.arrange(plot_am_am, plot_em_am, plot_em_em, plot_am_em, ncol = 2)

# EM sapling regeneration by adult mycorrhizal type
grid.arrange(plot_em_em, plot_am_em, ncol = 2)


# DATA STRUCTURE/QC ----
latin_names_with_pinus <- unique(subset_census$latin_name)
latin_names_with_pinus <- append(latin_names_with_pinus, 'Pinus resinosa')
latin_names_with_pinus <- append(latin_names_with_pinus, 'Pinus strobus')


# histogram of species abundance counts ----
ggplot(subset_census, aes(x = dbh)) +
  geom_histogram(bins = 30, fill = "blue", color = "black", alpha = 0.7) +
  labs(x = "DBH (cm)", y = "Frequency") +
  theme_minimal()

p1 <- ggplot(subset_census, aes(x = fct_infreq(species_code))) +
  geom_bar(fill = "blue", alpha = 0.7) +
  labs(x = "Species", y = "Count") +
  theme_minimal()
p2 <- ggplot(subset_census, aes(x = fct_infreq(species_code))) +
  geom_bar(fill = "blue", alpha = 0.7) +
  labs(x = "Species", y = "Count (log transformed)") +
  scale_y_log10() +  # Log transform y-axis
  annotation_logticks(sides = "l") +  # Add log ticks on the left side (y-axis)
  theme_minimal()
grid.arrange(p1,p2,ncol = 2)

# including pinus
p1 <- ggplot(census[which(census$latin_name %in% latin_names_with_pinus), ],
             aes(x = fct_infreq(latin_name))) +
  geom_bar(fill = "blue", alpha = 0.7) +
  labs(x = "Species", y = "Count") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = .2, hjust=1.2))
p2 <- ggplot(census[which(census$latin_name %in% latin_names_with_pinus), ],
             aes(x = fct_infreq(latin_name))) +
  geom_bar(fill = "blue", alpha = 0.7) +
  labs(x = "Species", y = "Count (log transformed)") +
  scale_y_log10() +  # Log transform y-axis
  annotation_logticks(sides = "l") +  # Add log ticks on the left side (y-axis)
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = .2, hjust=1.2))

grid.arrange(p1,p2,ncol = 2)

# histogram of dbh by species ----

ggplot(census[which(census$latin_name %in% latin_names_with_pinus), ], aes(x = dbh)) +
  geom_histogram(bins = 30, fill = "blue", color = "black", alpha = 0.7) +
  facet_wrap(~ latin_name, scales = "free_y") +  # Facet by species
  labs(x = "DBH (cm)", y = "Frequency") +
  theme_minimal()

# final species list
ggplot(subset_census, aes(x = dbh)) +
  geom_histogram(bins = 30, fill = "blue", color = "black", alpha = 0.7) +
  facet_wrap(~ latin_name, scales = "free_y") +  # Facet by species
  labs(x = "DBH (cm)", y = "Frequency") +
  theme_minimal()

selected_species <- c('Acer rubrum', 'Acer saccharum', 
                      'Quercus rubra', 'Quercus macrocarpa', 
                      'Pinus strobus', 'Pinus resinosa')
# create the layout for the figure manually
design <- "
  BA
  FE
  CD
"
# plot maple, oak, and pine species dbh distributions 
ggplot(census[which(census$latin_name %in% selected_species), ], aes(x = dbh)) +
  geom_histogram(bins = 30, fill = "blue", color = "black", alpha = 0.7) +
  facet_manual(~ latin_name, scales = "free_y", design = design) +  # Facet by species
  labs(x = "Diameter at breast height (cm)", y = "Count") +
  theme_minimal()
ggsave('./figs/histograms/Acer_Quercus_Pinus_sp_dbh_histograms.png', height = 4, width = 3.5, dpi = 300)

design <- "
  A
  C
  B
"

custom_labels <- as_labeller(c(
  "Acer" = "Maple",
  "Pinus" = "Pine",
  "Quercus" = "Oak"
))

ggplot(census[which(census$genus %in% c('Acer', 'Quercus', 'Pinus')), ], aes(x = dbh)) +
  geom_histogram(bins = 30, fill = "blue", color = "black", alpha = 0.7) +
  labs(x = "Diameter at breast height (cm)", y = "Count") +
  facet_manual(~ genus, scales = "free_y", design = design, labeller = custom_labels) +  # Facet by species
  theme_minimal() +
  theme(text = element_text(size = 30)) +
  scale_fill_discrete(labels = c("New A", "New B", "New C"))
ggsave('./figs/histograms/Acer_Quercus_Pinus_dbh_histograms.png', height = 7, width = 5, dpi = 300)
ggsave('./figs/histograms/Acer_Quercus_Pinus_dbh_histograms.pdf', height = 11, width = 8.5, dpi = 300)

ggplot(subset_census) + 
  geom_histogram(aes(x = dbh)) +
  facet_wrap(~ mycorrhizal_type)

# VWC ----
# Visualize the distribution of VWC
ggplot(soil_moisture, aes(x = vwc)) +
  geom_histogram(bins = 30, fill = "blue", color = "black", alpha = 0.7) +
  labs(x = "VWC (%)", y = "Frequency") +
  theme_minimal()
# soil moisture heatmap
ggplot(soil_moisture, aes(x = x_stake, y = y_stake, color = vwc)) +
  geom_point(size = 4) +
  scale_color_viridis_c(option = "C", name = "VWC (%)") +
  #labs(x = "x", y = "y") +
  theme_minimal() +
  theme(axis.text = element_text(size = 12), axis.title = element_text(size = 14)) +
  facet_wrap(~ date, scales = "free")

sum(is.na(soil_moisture$date))

# Create an animated plot by mapping 'date' to the animation frame
soil_moisture_plot <- ggplot(soil_moisture, aes(x_stake, y_stake, color = vwc, group = stake)) +
  geom_point(size = 6) +
  scale_color_viridis_c(option = "C", name = "VWC (%)") +
  labs(title = 'Date: {frame_time}', x = "x (m)", y = "y (m)") +
  theme_minimal() +
  theme(axis.text = element_text(size = 12), axis.title = element_text(size = 14)) +
  transition_time(date) +
  ease_aes('linear')

# Render the animation
animated_soil_moisture <- animate(soil_moisture_plot, 
                                  nframes = length(unique(soil_moisture$date)),
                                  height = 14, width = 16, units = 'cm', res = 150,
                                  fps = 1, renderer = gifski_renderer())

# export the gif
anim_save('./output/soil_moisture_thru_time.gif', animated_soil_moisture)
