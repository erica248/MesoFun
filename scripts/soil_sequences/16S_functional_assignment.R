# 16S functional assignment

# still need to determine the best way to summarise traits by genus

# This script adds functional guild data to OTU tables
# run through the VSEARCH and mumu clustering algorithm described in
# https://github.com/peterhfalb/HTS_DADA2processing

# function to run the pipeline
# run_dada2processing --amplicon 16S-V4 --fastq-dir /projects/standard/kennedyp/shared/projects/ForestGEO/16S --output-dir /users/8/house327/forestGEO/data/soil_sequences/ASV_and_OTU_tables/16S/VSEARCH_mumu --email house327$umn.edu --platform illumina --project-name forestGEO

# load libraries
library(tidyverse)

# load data
bac_16S_raw <- read_delim('./data/soil_sequences/ASV_and_OTU_tables/16S/VSEARCH_mumu/forestGEO_OTU_with_taxonomy_16S-V4_SILVA.txt')

str(bac_16S_raw)
# clean formatting of VSEARCH + mumu 97% OTUs - SILVA ----

# Note: This OTU table was genenerated from the ASVs output by Trevor's script, 
# run through the VSEARCH and mumu clustering algorithm described in
# https://github.com/peterhfalb/HTS_ASV2OTU

# clean formatting
OTU97_counts_taxa_bootstraps <- bac_16S_raw %>%
  rename(OTU_sequence = Sequence) %>%
  # to remove k__ etc. from taxonomic assignments
  # ^ matches start of string, [a-z] matches lowercase letters
  mutate(across(all_of(
    c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus')), 
    ~ gsub('^[a-z]__', '', .)
  )) %>%
  # move the OTU sequence to the front
  relocate(OTU_sequence) %>%
  # remove OTU_ID
  select(!OTU_ID)

# add functional data to VSEARCH + mumu 97% OTUs - SILVA ----

# See https://www.sciencedirect.com/science/article/pii/S1470160X21007123 for trait descriptions
# define the path and load the BactoTraits data
BactoTraits_filepath = './data/soil_sequences/taxonomic_functional_databases/BactoTraits_databaseV2_Jun2022.csv'

# Read data starting from row 3 (row 1 contains trait categories - see paper for help)
BactoTraits <- read.delim(BactoTraits_filepath, 
                   sep = ";", skip = 2)

# summarize BactoTraits by genus?

# bind traits to our ASV_counts_taxa table
OTU97_counts_taxa_bootstraps_functions <- left_join(OTU97_counts_taxa_bootstraps, BactoTraits, by = join_by(Genus))

# save
OTU97_counts_taxa_bootstraps_functions_filepath = "./data/soil_sequences/ASV_and_OTU_tables/16S/16S_OTU97_counts_taxaSILVA_VSEARCH_mumu.txt"
write_csv(OTU97_counts_taxa_bootstraps_functions, OTU97_counts_taxa_bootstraps_functions_filepath)

