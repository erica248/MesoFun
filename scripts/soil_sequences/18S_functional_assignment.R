# 18S functional assignment: deprecated for MesoFun analysis

# summary ----
# This script adds spore traits and functional guild data to OTU tables
# run through the VSEARCH and mumu clustering algorithm described in
# https://github.com/peterhfalb/HTS_DADA2processing

# function to run the pipeline
# run_dada2processing --amplicon 18S-AMF --fastq-dir /projects/standard/kennedyp/shared/projects/ForestGEO/18S_AMF --output-dir /users/8/house327/forestGEO/data/soil_sequences/ASV_and_OTU_tables/18S_AMF/VSEARCH_mumu --email house327$umn.edu --platform illumina --project-name forestGEO


# clean formatting of VSEARCH + mumu 97% OTUs - Maarjam ----

# load OTU table from VSEARCH and mumu clustering steps
OTU97_counts_taxa_bootstraps <- read_delim('./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/VSEARCH_mumu/ForestGEO_18SAMF__OTUs_with_taxonomy_MaarjAM.txt')

# clean formatting
OTU97_counts_taxa_bootstraps <- OTU97_counts_taxa_bootstraps %>%
  rename(OTU_sequence = Sequence) %>%
  # move the OTU sequence to the front
  relocate(OTU_sequence) %>%
  # to remove k__ etc. from taxonomic assignments
  # ^ matches start of string, [a-z] matches lowercase letters
  mutate(across(all_of(
    c('Class', 'Order', 'Family', 'Genus', 'Species')), 
    ~ gsub('^[a-z]__', '', .)
  ))

# add functional guild data to VSEARCH + mumu 97% OTUs - Maarjam ----

# define the path and load the FungalTraits data
FungalTraits_filepath = './data/soil_sequences/taxonomic_functional_databases/FungalTraits_16Dec_2020_V.1.2.csv'
FungalTraits <- read_csv(FungalTraits_filepath)
FungalTraits$Genus <- FungalTraits$GENUS
# Remove higher order taxonomy (in case it doesn't match our data table)
FungalTraits <- FungalTraits %>% select(!c(GENUS, jrk_template, Phylum, Class, Order, Family))

# bind traits to our ASV_counts_taxa table by Genus
OTU97_counts_taxa_bootstraps_functions <- left_join(
  OTU97_counts_taxa_bootstraps, 
  FungalTraits, 
  by = join_by(Genus)
  ) %>% 
  # remove empty cols
  select(where(~ !all(is.na(.))))

# remove _template from column names
colnames(OTU97_counts_taxa_bootstraps_functions) <- gsub("_template", "", colnames(OTU97_counts_taxa_bootstraps_functions))

# Add spore traits from TraitAM - Maarjam ----

# load spore trait database
TraitAM <- read_csv('./data/soil_sequences/taxonomic_functional_databases/TraitAM_DataRecord_1_CalculatedTraitMetrics_18Jun2024.csv')

# average traits at Genus level
TraitAM_genus <- TraitAM %>%
  group_by(genus) %>%
  summarise(
    vol_mean = mean(vol_mean, na.rm = T),
    shape_median = mean(shape_median, na.rm = T),
    color_most = mean(color_most, na.rm = T),
    investment_mean = mean(investment_mean, na.rm = T),
    orn_height_mean = mean(orn_height_mean, na.rm = T)
  )

# create a latin_name col - call it good.names to match TraitAM
OTU97_counts_taxa_bootstraps_functions$good.names <- paste(
  OTU97_counts_taxa_bootstraps_functions$Genus, 
  OTU97_counts_taxa_bootstraps_functions$Species, 
  sep = '_'
)

# create a list of traits
TraitAM_fns <- names(TraitAM)[!names(TraitAM) %in% c('good.names', 'genus', 'family', 'order')]
# for each trait
for (fn_i in TraitAM_fns) {
  # create a function that assigns the corresponding value given a latin_name (good.name) and genus
  fn <- function(good.name, genus) {
    # if good.name does not exist in the data
    if (length(which(TraitAM$good.name == good.name)) == 0 ) {
      # if genus does not exist in the data
      if (length(which(TraitAM$genus == genus)) == 0 ) {
        result = NA
      }
      # if genus does exist in the data
      else {
        result = TraitAM_genus[[which(TraitAM_genus$genus == genus), fn_i]]
      }
    }
    # if good.name does exist in the data
    else {
      result = TraitAM[[which(TraitAM$good.name == good.name), fn_i]]
    }
  }
  # apply the function to create new columns
  OTU97_counts_taxa_bootstraps_functions[[fn_i]] = mapply(
    fn,
    OTU97_counts_taxa_bootstraps_functions$good.names,
    OTU97_counts_taxa_bootstraps_functions$Genus
  )
}

# remove good.names as it is no longer needed
OTU97_counts_taxa_bootstraps_functions <- OTU97_counts_taxa_bootstraps_functions %>%
  select(!good.names)

# save
OTU97_counts_taxa_bootstraps_functions_filepath = "./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/18S_AMF_OTU97_counts_taxaMaarjam_VSEARCH_mumu.txt"
write_csv(OTU97_counts_taxa_bootstraps_functions, OTU97_counts_taxa_bootstraps_functions_filepath)

view(OTU97_counts_taxa_bootstraps_functions)
# clean formatting of VSEARCH + mumu 97% OTUs - EukaryomeSSU ----
# 
# # load OTU table from VSEARCH and mumu clustering steps
# OTU97_counts_taxa_bootstraps <- read_delim('./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/VSEARCH_mumu/forestGEO_OTU_with_taxonomy_18S-AMF_EukaryomeSSU.txt')
# 
# # clean formatting
# OTU97_counts_taxa_bootstraps <- OTU97_counts_taxa_bootstraps %>%
#   rename(OTU_sequence = Sequence) %>%
#   # move the OTU sequence to the front
#   relocate(OTU_sequence) %>%
#   # remove OTU_ID
#   select(!OTU_ID)
# 
# # add functional guild data to VSEARCH + mumu 97% OTUs - EukaryomeSSU ----
# 
# # define the path and load the FungalTraits data
# FungalTraits_filepath = './data/soil_sequences/taxonomic_functional_databases/FungalTraits_16Dec_2020_V.1.2.csv'
# FungalTraits <- read_csv(FungalTraits_filepath)
# FungalTraits$Genus <- FungalTraits$GENUS
# FungalTraits <- FungalTraits %>% select(!GENUS)
# # bind traits to our ASV_counts_taxa table
# OTU97_counts_taxa_bootstraps_functions <- left_join(OTU97_counts_taxa_bootstraps, FungalTraits)
# 
# # Add spore traits from TraitAM - EukaryomeSSU ----
# 
# # load spore trait database
# TraitAM <- read_csv('./data/soil_sequences/taxonomic_functional_databases/TraitAM_DataRecord_1_CalculatedTraitMetrics_18Jun2024.csv')
# 
# # average traits at Genus level
# TraitAM_genus <- TraitAM %>%
#   group_by(genus) %>%
#   summarise(
#     vol_mean = mean(vol_mean, na.rm = T),
#     shape_median = mean(shape_median, na.rm = T),
#     color_most = mean(color_most, na.rm = T),
#     investment_mean = mean(investment_mean, na.rm = T),
#     orn_height_mean = mean(orn_height_mean, na.rm = T)
#   )
# 
# # create a latin_name col - call it good.names to match TraitAM
# OTU97_counts_taxa_bootstraps_functions$good.names <- paste(
#   OTU97_counts_taxa_bootstraps_functions$Genus, 
#   OTU97_counts_taxa_bootstraps_functions$Species, 
#   sep = '_'
# )
# 
# # create a list of traits
# TraitAM_fns <- names(TraitAM)[!names(TraitAM) %in% c('good.names', 'genus', 'family', 'order')]
# # for each trait
# for (fn_i in TraitAM_fns) {
#   # create a function that assigns the corresponding value given a latin_name (good.name) and genus
#   fn <- function(good.name, genus) {
#     # if good.name does not exist in the data
#     if (length(which(TraitAM$good.name == good.name)) == 0 ) {
#       # if genus does not exist in the data
#       if (length(which(TraitAM$genus == genus)) == 0 ) {
#         result = NA
#       }
#       # if genus does exist in the data
#       else {
#         result = TraitAM_genus[[which(TraitAM_genus$genus == genus), fn_i]]
#       }
#     }
#     # if good.name does exist in the data
#     else {
#       result = TraitAM[[which(TraitAM$good.name == good.name), fn_i]]
#     }
#   }
#   # apply the function to create new columns
#   OTU97_counts_taxa_bootstraps_functions[[fn_i]] = mapply(
#     fn,
#     OTU97_counts_taxa_bootstraps_functions$good.names,
#     OTU97_counts_taxa_bootstraps_functions$Genus
#   )
# }
# 
# # remove good.names as it is no longer needed
# OTU97_counts_taxa_bootstraps_functions <- OTU97_counts_taxa_bootstraps_functions %>%
#   select(!good.names)
# 
# # save
# OTU97_counts_taxa_bootstraps_functions_filepath = "./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/18S_AMF_OTU97_counts_taxaEukaryomeSSU_VSEARCH_mumu.txt"
# write_csv(OTU97_counts_taxa_bootstraps_functions, OTU97_counts_taxa_bootstraps_functions_filepath)
# 
# 
