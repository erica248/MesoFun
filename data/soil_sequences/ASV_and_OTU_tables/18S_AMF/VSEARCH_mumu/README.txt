# ForestGEO_18SAMF — Final Analysis Results

## Summary Output Files

### ASV Table (Amplicon Sequence Variants)
**File:** `ForestGEO_18SAMF__combined_sequences_ASVtaxa_bootstrap_MaarjAM.txt`

Denoised and dereplicated sequences from the DADA2 pipeline.

**Columns:**
- `ASV`: The DNA sequence itself
- Sample columns: Read counts per ASV per sample
- Taxonomy columns: Kingdom, Phylum, Class, Order, Family, Genus, Species
  (or Domain, Supergroup, ... for PR2 database)
- Bootstrap columns: Confidence values (0-100) for each taxonomy rank

**Interpretation:**
- Each row is a unique sequence variant
- Use for: diversity analysis, relative abundance plots, comparative studies

### OTU Table (Operational Taxonomic Units)
**File:** `ForestGEO_18SAMF__OTUs_with_taxonomy_MaarjAM.txt`

Clustered and curated OTUs from VSEARCH (97% identity) and mumu curation.

**Columns:**
- `OTU_ID`: OTU identifier
- Sample columns: Read counts per OTU per sample
- Taxonomy columns: Kingdom through Species (matching ASV table taxonomy)
- Bootstrap columns: Confidence values for taxonomy assignments

**Interpretation:**
- Each row is an OTU (97% similar sequences grouped together)
- Represents operational taxa rather than true biological species
- Use for: traditional OTU-based analyses, clustering, rarefaction curves
- **Note:** OTUs may contain sequences from similar but distinct taxa

### QC Summary Table
**File:** `qc_summary.txt`

Quality control metrics from all pipeline steps.

**Section 1: Per-Sample Metrics**
For each sample:
- Read counts entering each step (cutadapt, DADA2, merging, chimera removal)
- Percentage of reads passing through each filter
- Quality metrics from DADA2 inference

**Section 2: OTU Processing Summary**
Pipeline-wide OTU clustering statistics:
- `input_asvs`: Unique ASVs entering OTU step
- `post_itsx`: ASVs after ITSx extraction (ITS datasets only)
- `post_cluster`: Sequences after VSEARCH 97% clustering
- `post_chimera`: Sequences after chimera removal
- `post_mumu`: OTUs after mumu curation
- `classified_otus`: OTUs with successful taxonomy assignment

## Additional Output Directories

- `03_dada2/`: Full DADA2 denoising pipeline outputs (error models, sequence tables, taxonomy RDS files)
- `04_dada2_QCsummary/`: Quality control figures and statistics (quality profiles, error models, read tracking)
- `05_asv2otu/`: OTU clustering workflow details (VSEARCH centroids, mumu curation logs, intermediate tables)

## Choosing Between ASV and OTU Tables

**Use ASV table if:**
- You want to preserve exact sequence variants
- You're interested in rare sequence variants
- You're performing strain-level analysis

**Use OTU table if:**
- You need traditional OTU-based analyses
- You want to reduce computational complexity
- You're comparing with older studies using OTU definitions


