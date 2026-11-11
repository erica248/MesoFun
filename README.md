# Scripts, figures, data, etc. for MesoFun project within the ForestGEO plot
## Main contributors: Erica Houser, Peter Falb, Peter Kennedy

### Abundance Analyses
**Peter Kennedy**

### Community Analyses
**Erica Houser**

### Metagenome Analyses
**Peter Falb**

The goal is to test how the fungal capacity to decompose soil organic matter changes with mesophication, i.e. the shift from ectomycorrhizal-dominated (pine, oak) to arbuscular mycorrhizal-dominated (maple-oak) stands. Fungal decay potential is measured as the abundance of CAZyme (carbohydrate-active enzyme) genes in soil metagenomes.

#### Metagenome Quality Control (`MetaG/Metagenome_QC/`)

Reads were denoised and filtered following the NMDC Metagenome Workflow, adapted for the University of Minnesota Agate supercomputer (SLURM; https://github.com/peterhfalb/MetagenomeQC). BBDuk trimmed Illumina adapters (k-mer, k = 23/11) and removed PhiX174 spike-in reads, poly-G tails (≥ 5 nt) and paired-end overlap artifacts. BBDuk then quality-trimmed 3' ends (Phred < 0) and removed reads with mean quality < 3, > 3 ambiguous bases, or length < 51 bp. This removed 0.216% (± 0.01% SD) of reads across the 30 samples, leaving 94.4 (± 17.6 SD) million reads per sample, all with mean Phred quality > 10.

Genome equivalents, used to normalize gene counts, follow Pellitier & Zak. Near-single-copy fungal ortholog groups were taken from OrthoDB v12 (Fungi, NCBI taxid 4751): groups present in ≥ 90% of fungal species and single-copy in ≥ 90% of those, giving 1,204 groups. Quality-filtered reads were mapped to these with DIAMOND blastx (--sensitive, e-value ≤ 1e-5, one target per read), forward and reverse reads separately and then combined. Counts were averaged across member sequences within each group, and the geometric mean across groups gave the per-sample genome-equivalent estimate (1.67 ± 0.115 SD per sample).

#### CAZyme Annotation

Assembly (MetaSPAdes) with eukaryotic gene prediction (MetaEuk) was tried first, but because only ~1% of the DNA was fungal, very few CAZyme reads assembled and the data were too sparse, so assembly was dropped. Instead, quality-filtered reads were mapped directly to the CAZy database (CAZyDB.07242025.fa) with DIAMOND blastx (v2.0.15, --sensitive, --max-target-seqs 1, e-value ≤ 1e-5), following the competitive all-kingdom approach of Bahram et al. R1 and R2 reads were mapped separately and merged. Hits were kept at ≥ 50% amino acid identity and e-value ≤ 1e-9, and read pairs from the same insert were deduplicated by keeping the highest bit-score hit per read pair and CAZy family. This gave about 1.9 million (± 371,702 SD) CAZyme reads per sample.

About 86.6% of CAZy sequences matched an NCBI taxid; the rest were JGI MycoCosm sequences with the taxid in the sequence identifier. Taxids were expanded to full lineages with taxonomizr::getTaxonomy() against a local NCBI taxonomy database, and hits in fungal phyla were assigned to Fungi: 1.8% (± 0.137% SD) of reads, or 34,968 (± 7,659 SD) fungal CAZyme reads per sample. With 150 bp reads, taxonomy was not assigned below phylum (e.g. to ectomycorrhizal vs. saprotrophic guilds).

Family counts were divided by the per-sample genome equivalents, giving pseudo-genome counts (pgc): the abundance of each gene family per fungal genome equivalent. A curated lookup table maps CAZyme families to the substrates they act on (cellulose, hemicellulose, lignin, chitin, glucans, peptidoglycan, ...) and to the biomass those substrates come from (plant, fungal, bacterial), based on fungal genomics studies and CAZypedia, with white-rot enzymes from Floudas et al. (Supplementary Table 1). Families were mapped only when known to be highly substrate-specific. Family pgc were summed within each origin and substrate category for analysis.

#### CAZyme Analysis (`MetaG/Metagenome_Analysis/`)

The analysis uses the 24 metagenome stakes assigned to a stand type (8 each in pine, oak and maple-oak).

- Stand-type differences: CAZyme pgc for each origin and substrate compared among stand types (Supplementary Figure 4 a-g), and family composition by NMDS and PERMANOVA with environmental vectors (Supplementary Figure 4 h). Mean pgc of each family by stand type (Supplementary Figure 3).
- Drivers of CAZyme abundance: linear models for 10 CAZyme categories comparing abiotic predictors (pH, C:N), plus fungal predictors (ITS copies, ITS richness, saprotroph relative abundance), plus AM tree basal area, with Gaussian or Tweedie models and selection by ΔAIC < 2 (Figure 3a). Spearman correlations of each family with abiotic, fungal and mesophication predictors (Figure 3b).
- Spatial checks (Supplementary Table X), for the 10 Figure 3a CAZyme categories and for CAZyme family composition (families with ≥ 20 reads, Bray-Curtis; all families and annotated families only):
  - Spatial autocorrelation: Moran's I with inverse-distance weights between stakes (`ape::Moran.I`) on each CAZyme category, each predictor and the first two PCoA axes of composition, plus a Mantel test of Bray-Curtis vs. geographic distance.
  - Predictor effects with space controlled: dbRDA (`vegan::dbrda`; Euclidean distance for single categories, equivalent to linear regression) of each response on the Figure 3a predictors, with each predictor tested after all others by permutation, fitted without spatial control and with the seven stands held constant (partial dbRDA, `Condition(stand)`). A parallel model uses AM stem density in place of AM basal area. Standardized coefficients are reported for the CAZyme categories.
- Other analyses not in the paper (figures/Other_Analyses/), including TITAN indicator taxa along the AM gradients.

Run from `MetaG/Metagenome_Analysis/`: `Rscript run_all.R` builds the paper figures and tables into their own folders under `figures/`, and `Rscript run_other_analyses.R` builds everything else. See `MetaG/Metagenome_Analysis/README.md` for details. The earlier assembly-based analysis is archived in `MetaG/Metagenome_Analysis/Assembly_Analysis_OLD/`.
