# Metagenome Assembly Pipeline

Slurm-based metagenome assembly pipeline for paired-end Illumina short reads, adapted from the [NMDC Metagenome Assembly Workflow v1.0.7](https://docs.microbiomedata.org/workflows/chapters/4_Metagenome_Assembly/index.html). Designed for MSI Agate (University of Minnesota Supercomputing Institute).

## Overview

Takes a folder of quality-filtered paired-end FASTQ files and runs each sample through error correction, assembly, header normalization, and read mapping. Outputs per-sample contig FASTA files and per-contig coverage statistics for downstream functional annotation.

The pipeline is built around a Slurm array job — one job per sample, up to 5 running concurrently by default. Each step checks for existing output before running, so interrupted jobs can be safely resubmitted without reprocessing completed steps.

## Pipeline Steps

### 1. bbcms — k-mer error correction
Corrects sequencing errors in paired-end reads using a Count-Min Sketch k-mer frequency table (BBTools v39.01). Low-frequency k-mers (count < 2) are flagged as errors and corrected. This approach is preferred over SPAdes' internal BayesHammer corrector for metagenomes because it handles highly uneven coverage across organisms without discarding reads from rare community members.

- Input: raw R1/R2 FASTQ.gz
- Output: `error_corrected/{SAMPLE}_corr_R1.fastq.gz`, `_corr_R2.fastq.gz`, `_bbcms_metadata.json`
- Key parameters: `mincount=2`, `highcountfraction=0.6`

### 2. metaSPAdes — metagenome assembly
Assembles corrected reads into scaffolds using SPAdes v4.0.0 in metagenome mode. The `--only-assembler` flag skips SPAdes' internal error correction (handled by bbcms above). Multiple k-mer sizes are used to capture both short repeats and long-range connectivity.

- Input: corrected R1/R2 FASTQ.gz from Step 1
- Output: `assemblies/spades_raw/{SAMPLE}_scaffolds.fasta`
- Key parameters: `--meta --only-assembler --checkpoints last -k 33,55,77,99,127 -m 220`
- If a job is killed mid-assembly, resubmitting will automatically resume from the last SPAdes checkpoint (`--continue`)

### 3. fungalrelease.sh — header normalization and contig splitting
Processes raw SPAdes scaffolds using BBTools `fungalrelease.sh` (despite the name, this is used here for all metagenomes). Performs three operations in one step:
1. Splits scaffolds at internal N-gaps into true contigs
2. Renames FASTA headers to clean sequential IDs (`scaffold_1`, `scaffold_2`, ...)
3. Filters sequences shorter than 500 bp

The 500 bp minimum removes fragments too short to support meaningful HMM-based functional annotation (CAZyme, nitrogen cycling genes, etc.). A separate `bbstats.sh` call generates assembly quality statistics on the final contig set.

- Input: `assemblies/spades_raw/{SAMPLE}_scaffolds.fasta`
- Output:
  - `assemblies/contigs/{SAMPLE}_contigs.fna` — **use this for functional annotation**
  - `assemblies/scaffolds/{SAMPLE}_scaffolds.fna`
  - `assemblies/scaffolds/{SAMPLE}_assembly.agp` — scaffold-to-contig mapping
  - `assemblies/scaffolds/{SAMPLE}_scaffolds.legend` — header rename table
  - `assembly_stats/{SAMPLE}_stats.json`

### 4. bbmap — read mapping for per-contig coverage
Maps bbcms-corrected reads back to the final contigs (not scaffolds) using BBMap. Corrected reads are used rather than raw reads to avoid coverage artifacts from sequencing errors. Mapping is against contigs specifically to produce accurate per-contig depth for abundance profiling.

- Input: corrected reads from Step 1, `contigs.fna` from Step 3
- Output:
  - `coverage/stats/{SAMPLE}_covstats.txt` — per-contig coverage statistics
  - `coverage/bam/{SAMPLE}_sorted.bam` + `.bai` — sorted, indexed BAM
- Key parameters: `nodisk=true` (index built in memory), `ambiguous=random`

### 5. samtools — BAM sorting and indexing
Sorts and indexes the raw BAM from bbmap. The unsorted intermediate BAM is deleted after sorting.

## Coverage Output for Abundance Profiling

The primary output for functional profiling is `coverage/stats/{SAMPLE}_covstats.txt`. Key columns:

| Column | Description |
|--------|-------------|
| `#ID` | Contig name (matches `contigs.fna` headers) |
| `Avg_fold` | Mean read depth — proxy for relative abundance |
| `Length` | Contig length in bp |
| `Covered_percent` | Fraction of contig covered by ≥1 read |

RPKM or TPM normalization for cross-sample comparison can be calculated from `Avg_fold` and `Length` in R.

## Output Directory Structure

```
{OUTPUT_DIR}/
├── error_corrected/          # bbcms corrected reads (R1/R2 per sample)
├── assemblies/
│   ├── spades_raw/           # SPAdes working directories + scaffold copies
│   ├── scaffolds/            # normalized scaffolds, AGP, legend files
│   └── contigs/              # final contigs ≥500 bp — use for annotation
├── assembly_stats/           # bbstats JSON per sample
├── coverage/
│   ├── stats/                # covstats.txt per sample
│   └── bam/                  # sorted, indexed BAM files
├── logs/                     # Slurm stdout/stderr per job
└── sample_list.txt           # auto-generated list of all detected samples
```

## Usage

### Full run
```bash
bash submit_assembly.sh \
    --input-dir /path/to/cleaned/reads \
    --output-dir /scratch.global/falb0011/metaG_assembly
```

### Selective samples (reruns, prioritizing large files, etc.)
```bash
bash submit_assembly.sh \
    --input-dir /path/to/cleaned/reads \
    --output-dir /scratch.global/falb0011/metaG_assembly \
    --samples "GEO-00-06_S1,GEO-00-07_S2"
```

### Test run on first N samples
```bash
bash submit_assembly.sh \
    --input-dir /path/to/cleaned/reads \
    --output-dir /scratch.global/falb0011/metaG_assembly_test \
    --test 2
```

### Override walltime (e.g. before a maintenance window)
```bash
bash submit_assembly.sh \
    --input-dir /path/to/cleaned/reads \
    --output-dir /scratch.global/falb0011/metaG_assembly \
    --samples "GEO-00-06_S1" \
    --time 6:00:00
```

## Input File Naming

The pipeline expects paired-end files with `_R1_` and `_R2_` in the filename:

```
SAMPLE_R1_001.fastq.gz   /   SAMPLE_R2_001.fastq.gz
SAMPLE_R1_filtered.fastq.gz  /  SAMPLE_R2_filtered.fastq.gz
```

The sample name is extracted as everything before `_R1_`. The suffix after `_R1_` is flexible.

## Cluster Configuration (MSI Agate)

| Setting | Value | Notes |
|---------|-------|-------|
| Partition | `msismall` | Switched from `msibigmem` after profiling showed ~205 GB peak |
| Memory | 350 GB | Peak observed ~205 GB on 7 GB input files; headroom for variation |
| CPUs | 64 | Used by SPAdes, bbcms, bbmap, and samtools |
| Walltime | 48:00:00 | ~3 hours observed on 7 GB files |
| Concurrency | 5 jobs | `--array=1-N%5` |

### Modules
```
bbmap/39.01-gcc-13.1.0-rsc55k4
spades/3.15.5   (binary is SPAdes v4.0.0)
samtools/1.21
```

Conda base environment is sourced for Python (required by SPAdes):
```
/common/software/install/migrated/anaconda/python3-2020.07-mamba/etc/profile.d/conda.sh
```

## Restartability

Every step checks for its output files before running. If a job is killed (wall time, maintenance, OOM), resubmitting the same sample will skip all completed steps and resume from where it failed. SPAdes additionally supports `--continue` to resume from its last internal checkpoint if killed mid-assembly.

## Memory Notes

If a sample fails with an out-of-memory error, resubmit it individually with increased memory:
```bash
bash submit_assembly.sh \
    --input-dir /path/to/reads \
    --output-dir /path/to/output \
    --samples "FAILED_SAMPLE" \
    --time 8:00:00
```
Then manually edit `metaG_assembly.sh` to temporarily increase `--mem` and `SPADES_MEM` for that run, or submit to `msibigmem`.
