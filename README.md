# Scripts, figures, data, etc. for MesoFun project within the ForestGEO plot
## Main contributors: Erica Houser, Peter Falb, Peter Kennedy

### Abundance Analyses
**Peter Kennedy**

### Community Analyses
**Erica Houser**

### Metagenome Analyses
**Peter Falb**

Here the primary goals are to extract functional profiles from fungi that would be expected to be related to mesophication. Primarily, I see this potentially as a shift from ecto- dominated forests to mixed AM-EM, which would likely entail a decline in functional genes related to ectomycorrhizae foraging: CAZyme activity and organic N mining.

As I am generally new to metagenomes, I am roughly following the standard JGI metagenome pipeline and tools:

#### Metagenome Quality Control

BBDuk is used for all quality filtering steps. *First*, Adapters and PhiX spike-ins are removed, as well as poly-G tails and paired-end read overlap artifacts. *Second*, reads are filtered/trimmed for quality and length: 3' ends are trimmed off with Phred < 0, and reads are discarded that fall below various quality thresholds (mean quality, ambiguous bases, short reads).

#### Metagenome Assembly

Metagenomes were multi-assembled using the recommended JGI/NMDC steps for environmental metagenomes. *First*, bbcms is used to do k-mer based error correction (instead of the error correction built-in to metaSPAdes) -- generally, any k-mer only seen once is assumed to be erroneous. This is supposedly preferable to the built in error correction in metaSPAdes for environmental metagenomes due to large differences in coverage across organisms. *Second*, metaSPAdes is used with default settings for assembly with k-mer counting at 33, 55, 77, 99, and 127. *Thirds*, assembled contigs and scaffolds are filtered to remove assemblies below 500 bp, and contigs are renamed to match their parent scaffolds. bbstats is used to generate statistics on final contigs. *Finally*, bbmap maps raw reads back to contigs, to get per-contig depth (or "abundance"), which is reported in covstats.txt. Raw BAM files were kept in scratch due to large storage requirements.

#### Metagenome Functional Annotation
