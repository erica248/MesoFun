# QC

# summary ----

# See Soil_sequences_QC in the reports folder!! It is more up-to-date than this document

# todos ---- 

# update summary
# check with PK about index bleed cutoff


# load libraries ----
library(tidyverse)
library(ggplot2)

# read in data ----

AMF_raw <- read_delim('./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/18S_AMF_OTU97_counts_taxaMaarjam_VSEARCH_mumu.txt')
ITS_raw <- read_delim('./data/soil_sequences/ASV_and_OTU_tables/ITS2/ITS_OTU97_counts_taxaUNITE_VSEARCH_mumu.txt')
#bac_16S_raw <- read_delim('./data/soil_sequences/ASV_and_OTU_tables/16S/VSEARCH_mumu/forestGEO_OTU_with_taxonomy_16S-V4_SILVA.txt')

# clean formatting ----
AMF <- AMF_raw %>%
  dplyr::rename(synmock1 = `AMFMock1-WANDA-AML2-AMF_S885`,
         synmock2 = `AMFMock2-WANDA-AML2-AMF_S889`,
         synmock3 = `AMFMock3-WANDA-AML2-AMF_S893`,
         synmock4 = `AMFMock4-WANDA-AML2-AMF_S897`,
         synmock5 = `AMFMock5-WANDA-AML2-AMF_S901`,
         synmock6 = `AMFMockFull-WANDA-AML2-AMF_S905`,
         negative = `Geo-Neg-All-AMF_S1095`
  ) %>%
  mutate(
    # if taxonomic classification is NA, set bootstrap to NA
    Class_bootstrap = ifelse(is.na(Class), NA, Class_bootstrap),
    Order_bootstrap = ifelse(is.na(Order), NA, Order_bootstrap),
    Family_bootstrap = ifelse(is.na(Family), NA, Family_bootstrap),
    Genus_bootstrap = ifelse(is.na(Genus), NA, Genus_bootstrap),
    Species_bootstrap = ifelse(is.na(Species), NA, Species_bootstrap)
  )

ITS <- ITS_raw %>%
  rename(negative = `Geo-Neg-All-ITS2_S1096`,
          synmock = `UMGC-SynMock-ITS2_S1102`,
          zymock = `Zymo-ITS2-V4-ITS2_S1104`
  ) %>%
  mutate(
    Kingdom_bootstrap = ifelse(is.na(Kingdom), NA, Kingdom_bootstrap),
    Phylum_bootstrap = ifelse(is.na(Phylum), NA, Phylum_bootstrap),
    Class_bootstrap = ifelse(is.na(Class), NA, Class_bootstrap),
    Order_bootstrap = ifelse(is.na(Order), NA, Order_bootstrap),
    Family_bootstrap = ifelse(is.na(Family), NA, Family_bootstrap),
    Genus_bootstrap = ifelse(is.na(Genus), NA, Genus_bootstrap),
    Species_bootstrap = ifelse(is.na(Species), NA, Species_bootstrap)
  )

# bac_16S <- bac_16S_raw %>%
#   rename(OTU_sequence = Sequence,
#          negative = `Geo-Neg-All-16S-V4-S1093`,
#          synmock = `UMGC-SynMock-16S-V4-S1101`,
#          zymock = `Zymo-ITS2-V4-16S-V4-S1103`) %>%
#   # move the OTU sequence to the front
#   relocate(OTU_sequence) %>%
#   # remove OTU_ID
#   select(!OTU_ID) %>%
#   mutate(
#     Kingdom_bootstrap = ifelse(is.na(Kingdom), NA, Kingdom_bootstrap),
#     Phylum_bootstrap = ifelse(is.na(Phylum), NA, Phylum_bootstrap),
#     Class_bootstrap = ifelse(is.na(Class), NA, Class_bootstrap),
#     Order_bootstrap = ifelse(is.na(Order), NA, Order_bootstrap),
#     Family_bootstrap = ifelse(is.na(Family), NA, Family_bootstrap),
#     Genus_bootstrap = ifelse(is.na(Genus), NA, Genus_bootstrap)
#   )


# check synthetic communities ----

# check how abundant each OTU_sequence is
# for AMF synmock includes 5 AM fungi from Egan et al., 2018
arrange(AMF[,c('synmock1', 'Genus', 'Species', 'OTU_sequence')], desc(synmock1))[1:sum(AMF$synmock1 != 0),]
arrange(AMF[,c('synmock2', 'Genus', 'Species', 'OTU_sequence')], desc(synmock2))[1:sum(AMF$synmock2 != 0),]
arrange(AMF[,c('synmock3', 'Genus', 'Species', 'OTU_sequence')], desc(synmock3))[1:sum(AMF$synmock3 != 0),]
arrange(AMF[,c('synmock4', 'Genus', 'Species', 'OTU_sequence')], desc(synmock4))[1:sum(AMF$synmock4 != 0),]
# should be Gigaspora!
arrange(AMF[,c('synmock5', 'Genus', 'Species', 'OTU_sequence')], desc(synmock5))[1:sum(AMF$synmock5 != 0),]
# Gigaspora is missing!
print(arrange(AMF[,c('synmock6', 'Genus', 'Species', 'OTU_sequence')], desc(synmock6))[1:sum(AMF$synmock6 != 0),], n = sum(AMF$synmock6 != 0))
# original study used 16 sp with genera
# Gigaspora, Scutellospora, Dentisculara, Claroideoglomus, Rhizophagus, FUnneliformis,
# Acaulospora, Ambispora, Paraglomus
# in their 'even' samples, they had best evenness at 97% OTU clustering, esp. in gigasporaceae
# kuklospora = acaulospora
# Should see
# Kuklospora PT6/Acaulospora, Ambispora leptoticha, Scutellosporax2, Claroideoglomus lemellosum, and Gigaspora!

# for ITS: we have used the 12 member synthetic mock community outlined in Palmer et al. 2018
# should be 12 highly abundant poorly identified OTU_sequences (since they are made up sequences)
ITS_synmock <- arrange(ITS[,c('synmock', 'Genus', 'Species', 'OTU_sequence')], desc(synmock))
ITS_synmock[1:sum(ITS$synmock != 0),]
# index bleed or contamination

# expecting 2, Cryptococcus neoformans & Saccharomyces bayanus
arrange(ITS[,c('zymock', 'Genus', 'Species', 'OTU_sequence')], desc(zymock))[1:sum(ITS$zymock != 0),]

# for 16S...
# print(arrange(bac_16S[,c('synmock', 'zymock', 'Genus', 'OTU_sequence')], desc(synmock))[1:sum(bac_16S$synmock != 0),], n = sum(bac_16S$synmock != 0))
# # a few still have primers e.g. GTGCCGCTGCCGCGGTAA
# print(arrange(bac_16S[,c('synmock', 'zymock', 'Genus')], desc(zymock))[1:sum(bac_16S$zymock != 0),], n = sum(bac_16S$zymock != 0))

# negative controls ----
# check sequences identified in the negative controls
arrange(AMF[,c('negative', 'Genus', 'Species', 'OTU_sequence')], desc(negative))[1:sum(AMF$negative != 0),]

arrange(ITS[,c('negative', 'Genus', 'Species', 'OTU_sequence')], desc(negative))[1:sum(ITS$negative != 0),]

# sum(bac_16S$negative != 0)
# arrange(bac_16S[,c('negative', 'Genus', 'OTU_sequence')], desc(negative))[1:sum(bac_16S$negative != 0),]

AMF_negative <- AMF %>%
  # subtract negative controls
  mutate(across(
    .cols = 2:58,
    .fns = ~ . - negative * 3 # multiplied by 3 to cover higher read counts of contaminants observed in syncoms
  )) %>%
  # make negative values zero
  mutate(across(
    .cols = 2:58,
    .fns = ~ ifelse(.<0, 0, .)
  )) %>%
  # remove OTU_sequences (rows) that now have all zeros
  rowwise() %>%
  filter(!all(c_across(c(2:58)) == 0)) %>%
  # remove the negative control
  select(!negative)

# check how many OTU_sequences were removed
dim(AMF)[1] - dim(AMF_negative)[1]

ITS_negative <- ITS %>%
  # subtract negative controls
  mutate(across(
    .cols = 2:55,
    .fns = ~ . - negative * 3 # multiplied by 3 to cover higher read counts of contaminants observed in syncoms
  )) %>%
  # make negative values zero
  mutate(across(
    .cols = 2:55,
    .fns = ~ ifelse(.<0, 0, .)
  )) %>%
  # remove OTU_sequences (rows) that now have all zeros
  rowwise() %>%
  filter(!all(c_across(c(2:55)) == 0)) %>%
  # remove the negative control
  select(!negative)

# check how many OTU_sequences were removed
dim(ITS)[1] - dim(ITS_negative)[1]

# bac_16S_QC <- bac_16S %>%
#   # subtract negative controls
#   mutate(across(
#     .cols = 2:45,
#     .fns = ~ . - negative * 3
#   )) %>%
#   # make negative values zero
#   mutate(across(
#     .cols = 2:45,
#     .fns = ~ ifelse(.<0, 0, .)
#   )) %>%
#   # remove OTU_sequences (rows) that now have all zeros
#   rowwise() %>%
#   filter(!all(c_across(c(2:45)) == 0)) %>%
#   # remove the negative control
#   select(!negative)
# 
# # check how many OTU_sequences were removed
# dim(bac_16S)[1] - dim(bac_16S_QC)[1]

# index bleed ---- 

# check syncoms again post negative control filtering

# check how abundant each OTU_sequence is

# for AMF synmock includes 5 AM fungi from Egan et al., 2018
arrange(AMF_negative[,c('synmock1', 'Genus', 'Species', 'OTU_sequence')], desc(synmock1))[1:sum(AMF_negative$synmock1 != 0),]
arrange(AMF_negative[,c('synmock2', 'Genus', 'Species', 'OTU_sequence')], desc(synmock2))[1:sum(AMF_negative$synmock2 != 0),]
arrange(AMF_negative[,c('synmock3', 'Genus', 'Species', 'OTU_sequence')], desc(synmock3))[1:sum(AMF_negative$synmock3 != 0),]
arrange(AMF_negative[,c('synmock4', 'Genus', 'Species', 'OTU_sequence')], desc(synmock4))[1:sum(AMF_negative$synmock4 != 0),]
# should be Gigaspora!
arrange(AMF_negative[,c('synmock5', 'Genus', 'Species', 'OTU_sequence')], desc(synmock5))[1:sum(AMF_negative$synmock5 != 0),]
# Gigaspora is missing!
print(arrange(AMF_negative[,c('synmock6', 'Genus', 'Species', 'OTU_sequence')], desc(synmock6))[1:sum(AMF_negative$synmock6 != 0),], n = sum(AMF_negative$synmock6 != 0))
# original study used 16 sp with genera
# Gigaspora, Scutellospora, Dentisculara, Claroideoglomus, Rhizophagus, FUnneliformis,
# Acaulospora, Ambispora, Paraglomus
# in their 'even' samples, they had best evenness at 97% OTU clustering, esp. in gigasporaceae
# kuklospora = acaulospora
# Should see
# Kuklospora PT6/Acaulospora, Ambispora leptoticha, Scutellosporax2, Claroideoglomus lemellosum, and Gigaspora!

# not sure what to use for index bleed cutoff honestly, seems very low, maybe 1??

# for ITS: we have used the 12 member synthetic mock community outlined in Palmer et al. 2018
# should be 12 highly abundant poorly identified OTU_sequences (since they are made up sequences)
ITS_negative_synmock <- arrange(ITS_negative[,c('synmock', 'Genus', 'Species', 'OTU_sequence')], desc(synmock))
ITS_negative_synmock[1:sum(ITS_negative$synmock != 0),]
# 20 the cutoff for index bleed

# expecting 2, Cryptococcus neoformans & Saccharomyces bayanus
arrange(ITS_negative[,c('zymock', 'Genus', 'Species', 'OTU_sequence')], desc(zymock))[1:sum(ITS_negative$zymock != 0),]
# 20 cutoff again for index bleed
# synmock is certainly index bleed, at 11 reads
# Trichoderma likely still contamination

# for 16S
# print(arrange(bac_16S_QC[,c('synmock', 'zymock', 'Genus', 'OTU_sequence')], desc(synmock))[1:sum(bac_16S_QC$synmock != 0),], n = sum(bac_16S_QC$synmock != 0))
# # a few still have primers e.g. GTGCCGCTGCCGCGGTAA
# print(arrange(bac_16S_QC[,c('synmock', 'zymock', 'Genus')], desc(zymock))[1:sum(bac_16S_QC$zymock != 0),], n = sum(bac_16S_QC$zymock != 0))

AMF_index_bleed <- AMF_negative %>%
  # subtract index bleed
  mutate(across(
    .cols = 2:58,
    .fns = ~ . - 1
  )) %>%
  # make negative values zero
  mutate(across(
    .cols = 2:58,
    .fns = ~ ifelse(.<0, 0, .)
  )) %>%
  # remove OTU_sequences (rows) that now have all zeros
  rowwise() %>%
  filter(!all(c_across(c(2:58)) == 0)) %>%
  # remove the synmocks
  dplyr::select(-c(synmock1, synmock2, synmock3, synmock4, synmock5, synmock6))

# check how many OTU_sequences were removed
dim(AMF_negative)[1] - dim(AMF_index_bleed)[1]

ITS_index_bleed <- ITS_negative %>%
  # subtract index bleed
  mutate(across(
    .cols = 2:54,
    .fns = ~ . - 5
  )) %>%
  # make negative values zero
  mutate(across(
    .cols = 2:54,
    .fns = ~ ifelse(.<0, 0, .)
  )) %>%
  # remove OTU_sequences (rows) that now have all zeros
  rowwise() %>%
  filter(!all(c_across(c(2:54)) == 0)) %>%
  # remove the synmocks
  dplyr::select(-c(synmock, zymock))


# check how many OTU_sequences were removed
dim(ITS_negative)[1] - dim(ITS_index_bleed)[1]
# we lost a crazy amount at that cutoff

# bac_16S_QC <- bac_16S %>%
#   # subtract index bleed
#   mutate(across(
#     .cols = 2:44,
#     # fix number later
#     .fns = ~ . - 10
#   )) %>%
#   # make negative values zero
#   mutate(across(
#     .cols = 2:44,
#     .fns = ~ ifelse(.<0, 0, .)
#   )) %>%
#   # remove OTU_sequences (rows) that now have all zeros
#   rowwise() %>%
#   filter(!all(c_across(c(2:44)) == 0)) %>%
#   # remove the synmock
#   select(!synmock)


# long formatting ----
# pivot the table to have sample ID as a column
AMF_long <- AMF_index_bleed %>% 
  pivot_longer(
    cols = 2:52, 
    names_to = 'sample_ID',
    values_to = 'read_count'
  ) %>%
  # remove jrk (uneeded columns) 
  select(!c(jrk))

ITS_long <- ITS_index_bleed %>% 
  pivot_longer(
    cols = 2:52, 
    names_to = 'sample_ID',
    values_to = 'read_count'
  ) %>%
  # remove COMMENT on Genus and jrk (uneeded columns) 
  select(!c(`COMMENT on genus`, jrk))

# bac_16S_long <- bac_16S_QC %>% 
#   pivot_longer(
#     cols = 2:42, 
#     names_to = 'sample_ID',
#     values_to = 'read_count'
#   )

AMF_long$stake <- substr(AMF_long$sample_ID, 5, 8) 
ITS_long$stake <- substr(ITS_long$sample_ID, 5, 8)

view(AMF_long)
view(ITS_long)

# export data

write_csv(AMF_long, './data/soil_sequences/ASV_and_OTU_tables/18S_AMF/18S_AMF_clean.csv')
write_csv(ITS_long, './data/soil_sequences/ASV_and_OTU_tables/ITS2/ITS_clean.csv')


# VISUALIZE ----

# check OTU_sequence counts
ggplot(AMF_long) + geom_histogram(aes(read_count)) + scale_y_log10()
ggplot(ITS_long) + geom_histogram(aes(read_count)) + scale_y_log10()

# barplots ----

# AMF all reads by order
ggplot(AMF_long) + 
  geom_bar(aes(stake, read_count, fill = Order), stat = 'identity') +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

# excluding NAs
ggplot(AMF_long[which(!is.na(AMF_long$Order)),]) + 
  geom_bar(aes(stake, read_count, fill = Order), stat = 'identity') +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

# ITS all reads by kingdom
ggplot(ITS_long) + 
  geom_bar(aes(stake, read_count, fill = Kingdom), stat = 'identity') +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

# ITS fungi by Phylum
ITS_fungi <- ITS_long[which(ITS_long$Kingdom == 'Fungi'),]
ggplot(ITS_fungi) + 
  geom_bar(aes(stake, read_count, fill = Phylum), stat = 'identity') +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

ITS_basidiomycota <- ITS_fungi[which(ITS_fungi$Phylum == 'Basidiomycota'),]
ggplot(ITS_basidiomycota) + 
  geom_bar(aes(stake, read_count, fill = Class), stat = 'identity') +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

ITS_ascomycota <- ITS_fungi[which(ITS_fungi$Phylum == 'Ascomycota'),]
ggplot(ITS_ascomycota) + 
  geom_bar(aes(stake, read_count, fill = Class), stat = 'identity') +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))


