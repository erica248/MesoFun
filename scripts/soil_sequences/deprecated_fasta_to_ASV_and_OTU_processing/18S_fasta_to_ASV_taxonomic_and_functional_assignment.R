# forestGEO 18S AMF fasta to ASV taxonomic and functional assignment
# Erica Houser
# adapted from Louis Berrios script and tutorial at https://benjjneb.github.io/dada2/ITS_workflow.html

# summary ----

# remove primers with cutadapt
# filter and trim sequences with dada2
# assign taxonomy with dada2
# assign guild and traits with FungalTraits and...

# load libraries ----

library(dada2)
library(ShortRead) # for sread
library(tidyverse)

path <- "./data/soil_sequences/fasta_sequences/18S_AMF/"
list.files(path)

# Forward and reverse fastq filenames have format: SAMPLENAME_R1_001.fastq.gz and SAMPLENAME_R2_001.fastq.gz
fnFs <- sort(list.files(path, pattern = "_R1_001.fastq.gz", full.names = TRUE)) # If set to be FALSE, then working directory must contain the files
fnRs <- sort(list.files(path, pattern = "_R2_001.fastq.gz", full.names = TRUE))

# Remove any forward files that don't have reverse counterparts, and vise versa
# (filterAndTrim will throw an error if fnFs and fnRs have any mismatches)
basefilenames_Fs <- sub("_R1_001.fastq.gz","", basename(fnFs))
basefilenames_Rs <- sub("_R2_001.fastq.gz","", basename(fnRs))
rm_from_fnFs <- basefilenames_Fs[which(!(basefilenames_Fs %in% basefilenames_Rs))]
rm_from_fnRs <- basefilenames_Rs[which(!(basefilenames_Rs %in% basefilenames_Fs))]

for(name in rm_from_fnFs) {
  print(paste(name, "does not have a reverse-reads counterpart. Omitting from this analysis."))
  fnFs <- fnFs[-which(fnFs == paste0(path, "/", name, "_R1_001.fastq.gz"))]
}
for(name in rm_from_fnRs) {
  print(paste(name, "does not have a forward-reads counterpart. Omitting from this analysis."))
  fnRs <- fnRs[-which(fnRs == paste0(path, "/", name, "_R2_001.fastq.gz"))]
}

# Remove primers using cutadapt ----

# Identify primers - AMF-specific 18S primers WANDA-AML2 from 
# https://docs.google.com/spreadsheets/d/1_MTWrcGPXTPUOJy00vylaB23-93Koj6V/edit?usp=sharing&ouid=106719847104807259245&rtpof=true&sd=true
FWD <- "CAGCCGCGGTAATTCCAGCT" 
REV <- "GAACCCAAACACTTTGGTTTCC"


# Get all orientations of primers, just to be safe
# Note - changed this for the dimensions project due to different sequencing primers
# Used

allOrients <- function(primer) {
  # Create all orientations of the input sequence
  require(Biostrings)
  dna <- DNAString(primer)  # The Biostrings works w/ DNAString objects rather than character vectors
  orients <- c(Forward = dna, Complement = complement(dna), Reverse = reverse(dna), 
               RevComp = reverseComplement(dna))
  return(sapply(orients, toString))  # Convert back to character vector
}
FWD.orients <- allOrients(FWD)
REV.orients <- allOrients(REV)
FWD.orients

# We are now ready to count the number of times the primers appear in the 
# forward and reverse read, while considering all possible primer orientations. 
# Identifying and counting the primers on one set of paired end FASTQ files is
# sufficient, assuming all the files were created using the same library preparation,
# so we'll just process the first sample.

primerHits <- function(primer, fn) {
  # Counts number of reads in which the primer is found
  nhits <- vcountPattern(primer, sread(readFastq(fn)), fixed = FALSE)
  return(sum(nhits > 0))
}

initial_primer_check <- rbind(FWD.ForwardReads = sapply(FWD.orients, primerHits, fn = fnFs[[1]]), 
                              FWD.ReverseReads = sapply(FWD.orients, primerHits, fn = fnRs[[1]]), 
                              REV.ForwardReads = sapply(REV.orients, primerHits, fn = fnFs[[1]]), 
                              REV.ReverseReads = sapply(REV.orients, primerHits, fn = fnRs[[1]]))
initial_primer_check

# check that you have cutadapt installed - you should see a version number if it is
system2('py', args = c('-m', 'cutadapt', '--version')) 
# system2 runs shell commands from R
# on windows, I must run cutadapt using python
# on mac, you can instead use 
# cutadapt <- 'path/to/cutadapt.exe/'
# system(cutadapt, args = '--version')

# create a directory to save the trimmed sequences
path.cut <- file.path(path, "cutadapt")
if(!dir.exists(path.cut)) dir.create(path.cut)
fnFs.cut <- file.path(path.cut, basename(fnFs))
fnRs.cut <- file.path(path.cut, basename(fnRs))

# define the reverse complement of the forward and reverse primers
FWD.RC <- dada2:::rc(FWD)
REV.RC <- dada2:::rc(REV)

# Trim FWD and the reverse-complement of REV off of R1 (forward reads)
R1.flags <- paste("-g", FWD, "-a", REV.RC) 
# Trim REV and the reverse-complement of FWD off of R2 (reverse reads)
R2.flags <- paste("-G", REV, "-A", FWD.RC) 
# g/G refer to 5' end, a/A refer to 3' end
# lowercase g/a are for the forward read, uppercase G/A are for the reverse read

# Run cutadapt
# this command should write a lot of output to the console
for(i in seq_along(fnFs)) {
  # on windows, I must run cutadapt using python
  # on mac, you can instead use system(cutadapt, args = c(R1.flags,..))
  system2('py', args = c('-m', 'cutadapt', R1.flags, R2.flags, "-n", 2, # -n 2 required to remove FWD and REV from reads
                         "-o", fnFs.cut[i], "-p", fnRs.cut[i], # output files
                         fnFs[i], fnRs[i], # input files
                         "--minimum-length", "1")) # min length of cutadapted reads: >0 
}

# Count primers in first post-cutadapt sample (should all be 0):
trimmed_primer_check <- rbind(FWD.ForwardReads = sapply(FWD.orients, primerHits, fn = fnFs.cut[[1]]), 
                              FWD.ReverseReads = sapply(FWD.orients, primerHits, fn = fnRs.cut[[1]]), 
                              REV.ForwardReads = sapply(REV.orients, primerHits, fn = fnFs.cut[[1]]), 
                              REV.ReverseReads = sapply(REV.orients, primerHits, fn = fnRs.cut[[1]]))
# compare the primer counts before and after trimming
initial_primer_check
trimmed_primer_check

# if there are non-zero values in primer counts, remove other orientations of primers (add here) ----

# get lists of filepaths for forward and reverse trimmed reads
cutFs <- sort(list.files(path.cut, pattern = "_R1_001.fastq.gz", full.names = TRUE))
cutRs <- sort(list.files(path.cut, pattern = "_R2_001.fastq.gz", full.names = TRUE))

# Inspect read quality profiles of forward reads #1-2
png(file = './figs/soil_sequences/18S_AMF/QC/base_pair_quality_forward.png', height = 500, width = 800)
plotQualityProfile(cutFs[c(10, 16)])
dev.off()

# Inspect read quality profiles of reverse reads #1-2
png(file = './figs/soil_sequences/18S_AMF/QC/base_pair_quality_reverse.png', height = 500, width = 800)
plotQualityProfile(cutRs[c(10,16)])
dev.off()
# Filter and trim with dada2 ----

# Create the filenames for the output of the filtered reads 
# to be stored as fastq.gz files. in a folder called 'filtered'
filtFs <- file.path(path, "filtered", basename(fnFs))
filtRs <- file.path(path, "filtered", basename(fnRs))

# truncQ: Truncate reads at the first instance of a quality score less than or equal to truncQ
# minLen: Remove reads with length less than minLen. minLen is enforced after trimming and truncation.
# maxEE: After truncation, reads with higher than maxEE "expected errors" will 
# be discarded. Expected errors are calculated from the nominal definition of 
# the quality score: EE = sum(10^(-Q/10))
# rm.phix: If TRUE, discard reads that match against the phiX genome, as determined by isPhiX
# maxN = 0: removes any reads with unknown nucleotides
# this command can take some time to run
out <- filterAndTrim(cutFs, filtFs, cutRs, filtRs, maxN = 0, maxEE = c(2, 4), 
                     truncQ = 5, minLen = 100, rm.phix = TRUE)
head(out)

filtFs.out <- list.files(paste(path, "filtered", sep="/"), pattern = "_R1_001.fastq.gz", full.names=TRUE)
filtRs.out <- list.files(paste(path, "filtered", sep="/"), pattern = "_R2_001.fastq.gz", full.names=TRUE)

# Learn the error rates
errF <- learnErrors(filtFs.out)
errR <- learnErrors(filtRs.out)

# Visualize estimated error rates
filepath = './figs/soil_sequences/18S_AMF/QC/base_pair_error_rate_by_consensus_quality_score.png'
png(filepath, height = 300, width = 400)
plotErrors(errF, nominalQ = TRUE)
dev.off()

# Dereplicate identical reads
derepFs <- derepFastq(filtFs.out, verbose = TRUE)
derepRs <- derepFastq(filtRs.out, verbose = TRUE)

# DADA2's core sample inference algorithm
dadaFs <- dada(derepFs, err = errF)
dadaRs <- dada(derepRs, err = errR)

# Merge pairs
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE,trimOverhang = TRUE)

# Construct sequence table
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
# EDIT filepath
filepath = './data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dada2/seqtab.rds'
# save the sequence table
saveRDS(seqtab, filepath)

# Remove chimeras
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", verbose=TRUE)

# remove .fastq.qz from rownames
rownames(seqtab.nochim) <- gsub('_R1_001.fastq.gz', '', rownames(seqtab.nochim))

nochim_filepath = './data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dada2/seqtab_nochim.rds'
# save the sequence table
saveRDS(seqtab.nochim, nochim_filepath)

# Inspect distribution of sequence lengths
hist(nchar(getSequences(seqtab.nochim)))
# some sequences <100bp managed to get through

# Track reads through pipeline
getN <- function(x) sum(getUniques(x))

#format out to accommodate dropped samples
track <- cbind(sapply(dadaFs, getN), sapply(dadaRs, getN), 
               sapply(mergers, getN), rowSums(seqtab.nochim))

track2<-cbind(out,track[match(row.names(out),row.names(track)),])

# If processing a single sample, remove the sapply calls: e.g. replace
# sapply(dadaFs, getN) with getN(dadaFs)
colnames(track2) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", 
                      "nonchim")
# EDIT filepath
filepath <- './data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dada2/18S_processing_summary.csv'
write.csv(track2,filepath)

head(track2)

# prepare (1) OTU table and (2) ASV fasta file for dbOTU clustering ----
# reload data if needed
nochim_filepath = './data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dada2/seqtab_nochim.rds'
seqtab.nochim <- readRDS(nochim_filepath)

# (1) prepare OTU table (ASVs x samples format)

# seqtab.nochim is samples x ASVs (typical DADA2 output)
# dbOTU3 needs ASVs x samples with first column as OTU_ID
asv_table <- t(seqtab.nochim)  # Transpose to ASVs x samples

# create dataframe with OTU_ID as first column
otu_table <- data.frame(
  OTU_ID = rownames(asv_table),
  asv_table,
  check.names = FALSE  # Prevents R from changing sample names
)

# save
OTU_filepath = './data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dbOTU/otu_table.tsv'
write.table(otu_table, 
            file = OTU_filepath, 
            sep = "\t", 
            row.names = FALSE,
            quote = FALSE,
            col.names = TRUE)

# (2) prepare FASTA file with ASV sequences

# get ASV sequences from column names of seqtab.nochim
asv_seqs <- colnames(seqtab.nochim)
asv_names <- rownames(otu_table)  # These should match the OTU_ID column

# create DNAStringSet and write FASTA
asv_dna <- DNAStringSet(asv_seqs)
names(asv_dna) <- asv_names

ASV_sequences_filepath = './data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dbOTU/asv_sequences.fasta'
writeXStringSet(asv_dna, 
                filepath = ASV_sequences_filepath,
                compress = F,
                format = "fasta")

# To run dbOTU3, use this command in an ubuntu terminal (WSL for windows)
# cd "/mnt/c/Users/erica/Documents/Git Repos/forestGEO/data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dbOTU/"
# dbotu3.py -o otu_table_90.tsv -l log_90.tsv otu_table.tsv asv_sequences.fasta
# defaults are 90% sequence similarity for 'genetic criterion' and 
# a p-value < 0.0005 in a likelihood ratio test for the 'distribution criterion'
# dbotu3.py -d 0.03 -o otu_table_97.tsv -l log_97.tsv otu_table.tsv asv_sequences.fasta

# assign taxonomy to ASVs ----
# read in data if necessary
nochim_filepath = './data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dada2/seqtab_nochim.rds'
seqtab.nochim <- readRDS(nochim_filepath)

# load database
taxonomy_database <- "./data/soil_sequences/taxonomic_functional_databases/maarjam_dada2.fasta"

# assignTaxonomy(...) implements the RDP naive Bayesian classifier method 
# described in Wang et al. 2007. In short, the kmer profile of the sequences 
# to be classified are compared against the kmer profiles of all sequences in a
# training set of sequences with assigned taxonomies. The reference sequence
# with the most similar profile is used to assign taxonomy to the query 
# sequence, and then a bootstrapping approach is used to assess the confidence
# assignment at each taxonomic level.
taxa <- assignTaxonomy(seqtab.nochim, taxonomy_database, tryRC = TRUE, 
                       taxLevels = c("Class", "Order", "Family", "Genus", "Species"),
                       outputBootstraps = T)

# Save taxonomic table as RDS files
# to hand off to dada2_to_phyloseq.R
taxa_filepath = "./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dada2/taxa.rds"
saveRDS(taxa, taxa_filepath)

# read in data if necessary
taxa <- readRDS("./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dada2/taxa.rds")

taxa_table <- data.frame(taxa)
# add ASV
taxa_table$ASV <- rownames(taxa_table)

counts <- data.frame(t(seqtab.nochim))
# add ASV
counts$ASV <- rownames(counts)
# join counts to taxa by ASV
ASVs_counts_taxa_bootstraps <- full_join(counts, taxa_table, by = join_by(ASV)) 

# clean formatting
ASVs_counts_taxa_bootstraps <- ASVs_counts_taxa_bootstraps %>%
  rename(Class = tax.Class,
         Order = tax.Order,
         Family = tax.Family,
         Genus = tax.Genus,
         Species = tax.Species,
         Class_bootstrap = boot.Class,
         Order_bootstrap = boot.Order,
         Family_bootstrap = boot.Family,
         Genus_bootstrap = boot.Genus,
         Species_bootstrap = boot.Species
  ) %>%
  # to remove k__ etc. from taxonomic assignments
  # ^ matches start of string, [a-z] matches lowercase letters
  mutate(across(all_of(c('Class', 'Order', 'Family', 'Genus', 'Species')), ~ gsub('^[a-z]__', '', .))) %>%
  # move ASV to be the first column for use in OTU clustering pipeline
  dplyr::relocate(ASV)


# save
ASVs_counts_taxa_bootstraps_filepath = "./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dada2/18S_AMF_ASVs_counts_taxaMaarjam_bootstraps.txt"
write_csv(ASVs_counts_taxa_bootstraps, ASVs_counts_taxa_bootstraps_filepath)


# add functional guild data to ASVs ----

ASVs_counts_taxa_bootstraps_filepath = "./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dada2/18S_AMF_ASVs_counts_taxaMaarjam_bootstraps.txt"
ASVs_counts_taxa_bootstraps <- read_delim(ASVs_counts_taxa_bootstraps_filepath)

# define the path and load the FungalTraits data
FungalTraits_filepath = './data/soil_sequences/taxonomic_functional_databases/FungalTraits_16Dec_2020_V.1.2.csv'
FungalTraits <- read_csv(FungalTraits_filepath)
FungalTraits <- rename(FungalTraits, Genus = GENUS)

# bind traits to our ASV_counts_taxa table
ASVs_counts_taxa_bootstraps_functions <- left_join(ASVs_counts_taxa_bootstraps, FungalTraits)

# Add spore traits from TraitAM ----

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
ASVs_counts_taxa_bootstraps_functions$good.names <- paste(
  ASVs_counts_taxa_bootstraps_functions$Genus, 
  ASVs_counts_taxa_bootstraps_functions$Species, 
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
  ASVs_counts_taxa_bootstraps_functions[[fn_i]] = mapply(
    fn,
    ASVs_counts_taxa_bootstraps_functions$good.names,
    ASVs_counts_taxa_bootstraps_functions$Genus
    )
}

# remove good.names as it is no longer needed
ASVs_counts_taxa_bootstraps_functions <- ASVs_counts_taxa_bootstraps_functions %>%
  select(!good.names)

#save
ASVs_counts_taxa_bootstraps_functions_filepath = "./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/18S_ASVs_counts_taxaMaarjam.txt"
write_csv(ASVs_counts_taxa_bootstraps_functions, ASVs_counts_taxa_bootstraps_functions_filepath)

# assign taxonomy to dbOTUs ----

taxonomy_database <- "./data/soil_sequences/taxonomic_functional_databases/maarjam_dada2.fasta"

# read in data from dbOTU
otu90_filepath = './data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dbOTU/otu_table_90.tsv'
otu90_df <- read.delim(otu90_filepath)
# reformat to a matrix and flip for assignTaxonomy
otu90 <- t(as.matrix(otu90_df %>% select(where(is.numeric))))
# add OTUs as colnames
OTUs <- otu90_df$OTU_ID
colnames(otu90) <- OTUs

# assign taxonomy - this takes a while to run
taxa <- assignTaxonomy(otu90, taxonomy_database, tryRC = TRUE, 
                       taxLevels = c("Class", "Order", "Family", "Genus", "Species"),
                       outputBootstraps = T)

# Save taxonomic table as RDS files
# to hand off to dada2_to_phyloseq.R
taxa_filepath = "./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/dbOTU/OTU90_taxa.rds"
saveRDS(taxa, taxa_filepath)

taxa_table <- data.frame(taxa)
# add OTU90
taxa_table$OTU90 <- rownames(taxa_table)

counts <- data.frame(t(otu90))
# add OTU90
counts$OTU90 <- rownames(counts)
# join counts to taxa by OTU90
OTU90_counts_taxa_bootstraps <- full_join(taxa_table, counts, by = join_by(OTU90)) 

# clean formatting
OTU90_counts_taxa_bootstraps <- OTU90_counts_taxa_bootstraps %>%
  rename(Class = tax.Class,
         Order = tax.Order,
         Family = tax.Family,
         Genus = tax.Genus,
         Species = tax.Species,
         Class_bootstrap = boot.Class,
         Order_bootstrap = boot.Order,
         Family_bootstrap = boot.Family,
         Genus_bootstrap = boot.Genus,
         Species_bootstrap = boot.Species
  ) %>%
  # to remove k__ etc. from taxonomic assignments
  # ^ matches start of string, [a-z] matches lowercase letters
  mutate(across(all_of(c('Class', 'Order', 'Family', 'Genus', 'Species')), ~ gsub('^[a-z]__', '', .)))

# add functional guild data to dbOTUs ----

# define the path and load the FungalTraits data
FungalTraits_filepath = './data/soil_sequences/taxonomic_functional_databases/FungalTraits_16Dec_2020_V.1.2.csv'
FungalTraits <- read_csv(FungalTraits_filepath)
FungalTraits$Genus <- FungalTraits$GENUS
FungalTraits <- FungalTraits %>% select(!GENUS)
# bind traits to our ASV_counts_taxa table
OTU90_counts_taxa_bootstraps_functions <- left_join(OTU90_counts_taxa_bootstraps, FungalTraits)


# bind traits to our ASV_counts_taxa table
OTU90_counts_taxa_bootstraps_functions <- left_join(ASVs_counts_taxa_bootstraps, FungalTraits)
# Add spore traits from TraitAM ----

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
OTU90_counts_taxa_bootstraps_functions$good.names <- paste(
  OTU90_counts_taxa_bootstraps_functions$Genus, 
  OTU90_counts_taxa_bootstraps_functions$Species, 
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
  OTU90_counts_taxa_bootstraps_functions[[fn_i]] = mapply(
    fn,
    OTU90_counts_taxa_bootstraps_functions$good.names,
    OTU90_counts_taxa_bootstraps_functions$Genus
  )
}

# remove good.names as it is no longer needed
OTU90_counts_taxa_bootstraps_functions <- OTU90_counts_taxa_bootstraps_functions %>%
  select(!good.names)

# save
OTU90_counts_taxa_bootstraps_functions_filepath = "./data/soil_sequences/ASV_and_OTU_tables/18S_AMF/18S_AMF_OTU90_counts_taxaMaarjam_dbOTU.txt"
write_csv(OTU90_counts_taxa_bootstraps_functions, OTU90_counts_taxa_bootstraps_functions_filepath)

