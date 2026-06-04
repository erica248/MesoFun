#!/bin/bash
# =============================================================================
# metaG_assembly.sh
# Slurm array job: metagenome assembly pipeline (NMDC-based)
#
# Steps:
#   1. bbcms      — k-mer error correction
#   2. metaSPAdes — metagenome assembly
#   3. fungalrelease.sh — header renaming, scaffold→contig splitting, ≥500 bp filter
#   4. bbmap      — read mapping to contigs for per-contig coverage
#   5. samtools   — sort and index BAM
#
# Do not run directly. Submit via submit_assembly.sh, which passes
# INPUT_DIR and OUTPUT_DIR via --export and sets --array and log paths.
# =============================================================================

#SBATCH --job-name=metaG_assembly
#SBATCH --partition=msismall
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=350gb
#SBATCH --time=48:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=falb0011@umn.edu

set -euo pipefail

# ── Conda (provides 'python' needed by SPAdes — not in default Slurm PATH) ───
source /common/software/install/migrated/anaconda/python3-2020.07-mamba/etc/profile.d/conda.sh
conda activate base

# ── Modules ───────────────────────────────────────────────────────────────────
module load bbmap/39.01-gcc-13.1.0-rsc55k4
module load spades/3.15.5   # module name is misleading — binary is v4.0.0
module load samtools/1.21

# ── Parameters (adjust if needed) ────────────────────────────────────────────
THREADS=64
BBTOOLS_MEM=200   # GB heap for BBTools steps (bbcms, fungalrelease, bbmap)
SPADES_MEM=220    # GB ceiling for SPAdes -m flag (must be < SLURM --mem)
MIN_CONTIG=500    # minimum contig/scaffold length in bp

# ── Resolve sample for this array task ───────────────────────────────────────
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${ACTIVE_LIST:-${OUTPUT_DIR}/sample_list.txt}")

R1=$(ls "${INPUT_DIR}/${SAMPLE}_R1_"*.fastq.gz 2>/dev/null | head -1)
R2=$(ls "${INPUT_DIR}/${SAMPLE}_R2_"*.fastq.gz 2>/dev/null | head -1)

echo "============================================================"
echo "Sample     : ${SAMPLE}"
echo "Job ID     : ${SLURM_JOB_ID}  Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Start      : $(date)"
echo "============================================================"

# ── Validate inputs ───────────────────────────────────────────────────────────
for f in "${R1}" "${R2}"; do
    if [[ ! -f "${f}" ]]; then
        echo "ERROR: Input file not found: ${f}" >&2
        exit 1
    fi
done

# ─────────────────────────────────────────────────────────────────────────────
# STEP 1: bbcms error correction
# ─────────────────────────────────────────────────────────────────────────────
EC_R1="${OUTPUT_DIR}/error_corrected/${SAMPLE}_corr_R1.fastq.gz"
EC_R2="${OUTPUT_DIR}/error_corrected/${SAMPLE}_corr_R2.fastq.gz"
EC_META="${OUTPUT_DIR}/error_corrected/${SAMPLE}_bbcms_metadata.json"

if [[ -f "${EC_R1}" && -f "${EC_R2}" ]]; then
    echo "[SKIP] bbcms: corrected reads already exist"
else
    echo "--- Step 1: bbcms error correction ---"
    bbcms.sh \
        -Xmx${BBTOOLS_MEM}g \
        in1="${R1}" \
        in2="${R2}" \
        out1="${EC_R1}" \
        out2="${EC_R2}" \
        metadatafile="${EC_META}" \
        mincount=2 \
        highcountfraction=0.6 \
        t=${THREADS}
    echo "Step 1 done: $(date)"
fi

# ─────────────────────────────────────────────────────────────────────────────
# STEP 2: metaSPAdes assembly
# ─────────────────────────────────────────────────────────────────────────────
SPADES_DIR="${OUTPUT_DIR}/assemblies/spades_raw/${SAMPLE}"
SPADES_SCAFFOLDS="${SPADES_DIR}/scaffolds.fasta"
SPADES_SCAFFOLDS_COPY="${OUTPUT_DIR}/assemblies/spades_raw/${SAMPLE}_scaffolds.fasta"

if [[ -f "${SPADES_SCAFFOLDS_COPY}" ]]; then
    echo "[SKIP] metaSPAdes: scaffolds already exist"
else
    echo "--- Step 2: metaSPAdes assembly ---"
    mkdir -p "${SPADES_DIR}"

    # Resume an interrupted run if the working directory already exists
    if [[ -d "${SPADES_DIR}" && -f "${SPADES_DIR}/params.txt" && ! -f "${SPADES_SCAFFOLDS}" ]]; then
        echo "  Resuming interrupted SPAdes run with --continue"
        spades.py --continue -o "${SPADES_DIR}"
    else
        spades.py \
            --meta \
            --only-assembler \
            --checkpoints last \
            -k 33,55,77,99,127 \
            -m ${SPADES_MEM} \
            -t ${THREADS} \
            -1 "${EC_R1}" \
            -2 "${EC_R2}" \
            -o "${SPADES_DIR}"
    fi

    cp "${SPADES_SCAFFOLDS}" "${SPADES_SCAFFOLDS_COPY}"
    echo "Step 2 done: $(date)"
fi

# ─────────────────────────────────────────────────────────────────────────────
# STEP 3: fungalrelease.sh — rename headers, split scaffolds→contigs, filter
# ─────────────────────────────────────────────────────────────────────────────
SCAFFOLDS_FNA="${OUTPUT_DIR}/assemblies/scaffolds/${SAMPLE}_scaffolds.fna"
CONTIGS_FNA="${OUTPUT_DIR}/assemblies/contigs/${SAMPLE}_contigs.fna"

if [[ -f "${CONTIGS_FNA}" ]]; then
    echo "[SKIP] fungalrelease: contigs already exist"
else
    echo "--- Step 3: header renaming and contig splitting (fungalrelease.sh) ---"
    fungalrelease.sh \
        -Xmx${BBTOOLS_MEM}g \
        in="${SPADES_SCAFFOLDS_COPY}" \
        out="${SCAFFOLDS_FNA}" \
        outc="${CONTIGS_FNA}" \
        agp="${OUTPUT_DIR}/assemblies/scaffolds/${SAMPLE}_assembly.agp" \
        legend="${OUTPUT_DIR}/assemblies/scaffolds/${SAMPLE}_scaffolds.legend" \
        mincontig=${MIN_CONTIG} \
        minscaf=${MIN_CONTIG} \
        sortscaffolds=t \
        sortcontigs=t \
        overwrite=t

    # Assembly statistics on final contigs
    bbstats.sh \
        format=8 \
        in="${CONTIGS_FNA}" \
        out="${OUTPUT_DIR}/assembly_stats/${SAMPLE}_stats.json"

    echo "Step 3 done: $(date)"
fi

# ─────────────────────────────────────────────────────────────────────────────
# STEP 4: bbmap read mapping → per-contig coverage
# Maps corrected reads against contigs.fna (not scaffolds) for accurate
# per-contig depth; covstats.txt provides Avg_fold + Length for each contig.
# ─────────────────────────────────────────────────────────────────────────────
COVSTATS="${OUTPUT_DIR}/coverage/stats/${SAMPLE}_covstats.txt"
BAM_SORTED="${OUTPUT_DIR}/coverage/bam/${SAMPLE}_sorted.bam"

if [[ -f "${COVSTATS}" && -f "${BAM_SORTED}" ]]; then
    echo "[SKIP] bbmap: coverage files already exist"
else
    echo "--- Step 4: read mapping with bbmap ---"
    BAM_RAW="${OUTPUT_DIR}/coverage/bam/${SAMPLE}_raw.bam"

    bbmap.sh \
        -Xmx${BBTOOLS_MEM}g \
        threads=${THREADS} \
        nodisk=true \
        ambiguous=random \
        in1="${EC_R1}" \
        in2="${EC_R2}" \
        ref="${CONTIGS_FNA}" \
        out="${BAM_RAW}" \
        covstats="${COVSTATS}" \
        overwrite=true

    echo "--- Step 5: sort and index BAM ---"
    samtools sort \
        -m 2G \
        -@ ${THREADS} \
        "${BAM_RAW}" \
        -o "${BAM_SORTED}"

    samtools index "${BAM_SORTED}"

    rm "${BAM_RAW}"
    echo "Steps 4-5 done: $(date)"
fi

# ─────────────────────────────────────────────────────────────────────────────
echo "============================================================"
echo "COMPLETE   : ${SAMPLE}"
echo "End        : $(date)"
echo "============================================================"
