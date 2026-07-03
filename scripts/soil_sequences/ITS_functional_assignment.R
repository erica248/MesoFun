# ITS functional assignment

# summary ----
# This script adds functional guild data to OTU tables
# run through the VSEARCH and mumu clustering algorithm described in
# https://github.com/peterhfalb/HTS_DADA2processing

# function to run the pipeline
# run_dada2processing --amplicon ITS2 --fastq-dir /projects/standard/kennedyp/shared/projects/ForestGEO/ITS --output-dir /users/8/house327/forestGEO/data/soil_sequences/ASV_and_OTU_tables/ITS2/VSEARCH_mumu --email house327$umn.edu --platform illumina --project-name forestGEO

# clean formatting of VSEARCH + mumu 97% OTUs ----

# load OTU table from VSEARCH and mumu clustering steps
OTU97_counts_taxa_bootstraps <- read_delim('./data/soil_sequences/ASV_and_OTU_tables/ITS2/VSEARCH_mumu/ForestGEO_ITS__OTUs_with_taxonomy_UNITE.txt')

# clean formatting
OTU97_counts_taxa_bootstraps <- OTU97_counts_taxa_bootstraps %>%
  rename(OTU_sequence = Sequence) %>%
  # move the OTU sequence to the front
  relocate(OTU_sequence) %>%
  # to remove k__ etc. from taxonomic assignments
  # ^ matches start of string, [a-z] matches lowercase letters
  mutate(across(all_of(
    c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species')), 
    ~ gsub('^[a-z]__', '', .)
  ))

# add functional guild data to VSEARCH + mumu 97% OTUs ----

# define the path and load the FungalTraits data
FungalTraits_filepath = './data/soil_sequences/taxonomic_functional_databases/FungalTraits_16Dec_2020_V.1.2.csv'
FungalTraits <- read_csv(FungalTraits_filepath)
FungalTraits$Genus <- FungalTraits$GENUS
FungalTraits <- FungalTraits %>% select(!c(GENUS, `COMMENT on genus`, jrk_template))
# bind traits to our ASV_counts_taxa table
OTU97_counts_taxa_bootstraps_functions <- left_join(
  OTU97_counts_taxa_bootstraps, 
  FungalTraits) %>% 
  # remove empty cols
  select(where(~ !all(is.na(.))))

names(OTU97_counts_taxa_bootstraps_functions)
# remove _template from column names
colnames(OTU97_counts_taxa_bootstraps_functions) <- gsub("_template", "", colnames(OTU97_counts_taxa_bootstraps_functions))


# save
OTU97_counts_taxa_bootstraps_functions_filepath = "./data/soil_sequences/ASV_and_OTU_tables/ITS2/ITS_OTU97_counts_taxaUNITE_VSEARCH_mumu.txt"
write_csv(OTU97_counts_taxa_bootstraps_functions, OTU97_counts_taxa_bootstraps_functions_filepath)

view(OTU97_counts_taxa_bootstraps_functions)
