#!/bin/bash
# =============================================================================
# submit_assembly.sh
# Wrapper: creates output directories, builds sample list, submits array job.
# Run this script once from the login node — it does NOT need to be submitted
# to Slurm itself.
#
# Usage:
#   bash submit_assembly.sh --input-dir <path> --output-dir <path> [options]
#
# Options:
#   --input-dir  <path>          folder of cleaned *_R1_*.fastq.gz files (required)
#   --output-dir <path>          output directory, will be created (required)
#   --samples    "S1,S2,..."     run only these named samples (for reruns/selective jobs)
#   --test       N               run only the first N samples (default 2 if flag given alone)
#   --time       HH:MM:SS        override default walltime (e.g. for maintenance windows)
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ── Parse arguments ───────────────────────────────────────────────────────────
INPUT_DIR=""
OUTPUT_DIR=""
TEST_N=""
SAMPLES_FILTER=""
TIME_OVERRIDE=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input-dir)    INPUT_DIR="$2";       shift 2 ;;
        --output-dir)   OUTPUT_DIR="$2";      shift 2 ;;
        --samples)      SAMPLES_FILTER="$2";  shift 2 ;;
        --test)         TEST_N="${2:-2}";      shift 2 ;;
        --time)         TIME_OVERRIDE="$2";   shift 2 ;;
        *)
            echo "ERROR: Unknown argument: $1" >&2
            echo "Usage: bash submit_assembly.sh --input-dir <path> --output-dir <path> [--samples \"S1,S2\"] [--test N] [--time HH:MM:SS]" >&2
            exit 1
            ;;
    esac
done

# ── Validate inputs ───────────────────────────────────────────────────────────
if [[ -z "${INPUT_DIR}" || -z "${OUTPUT_DIR}" ]]; then
    echo "ERROR: --input-dir and --output-dir are both required." >&2
    echo "Usage: bash submit_assembly.sh --input-dir <path> --output-dir <path> [--samples \"S1,S2\"] [--test N] [--time HH:MM:SS]" >&2
    exit 1
fi
if [[ ! -d "${INPUT_DIR}" ]]; then
    echo "ERROR: --input-dir does not exist: ${INPUT_DIR}" >&2
    exit 1
fi

# ── Create output directory structure ────────────────────────────────────────
mkdir -p "${OUTPUT_DIR}"/{error_corrected,assembly_stats,logs}
mkdir -p "${OUTPUT_DIR}"/assemblies/{spades_raw,scaffolds,contigs}
mkdir -p "${OUTPUT_DIR}"/coverage/{bam,stats}

# ── Build full sample list ────────────────────────────────────────────────────
SAMPLE_LIST="${OUTPUT_DIR}/sample_list.txt"

ls "${INPUT_DIR}"/*_R1_*.fastq.gz \
    | xargs -n1 basename \
    | sed 's/_R1_.*\.fastq\.gz$//' \
    > "${SAMPLE_LIST}"

TOTAL=$(wc -l < "${SAMPLE_LIST}")
if [[ "${TOTAL}" -eq 0 ]]; then
    echo "ERROR: No *_R1_*.fastq.gz files found in ${INPUT_DIR}" >&2
    exit 1
fi

# ── Filter to specific samples if --samples provided ─────────────────────────
ACTIVE_LIST="${SAMPLE_LIST}"

if [[ -n "${SAMPLES_FILTER}" ]]; then
    ACTIVE_LIST="${OUTPUT_DIR}/sample_list_run.txt"
    > "${ACTIVE_LIST}"
    IFS=',' read -ra SAMPLE_NAMES <<< "${SAMPLES_FILTER}"
    for s in "${SAMPLE_NAMES[@]}"; do
        s="${s// /}"   # trim any accidental spaces
        if grep -qx "${s}" "${SAMPLE_LIST}"; then
            echo "${s}" >> "${ACTIVE_LIST}"
        else
            echo "WARNING: '${s}' not found in sample list — skipping" >&2
        fi
    done
fi

N=$(wc -l < "${ACTIVE_LIST}")
if [[ "${N}" -eq 0 ]]; then
    echo "ERROR: No valid samples to submit." >&2
    exit 1
fi

# ── Determine array range ─────────────────────────────────────────────────────
if [[ -n "${TEST_N}" ]]; then
    if [[ "${TEST_N}" -gt "${N}" ]]; then TEST_N="${N}"; fi
    ARRAY_RANGE="1-${TEST_N}%${TEST_N}"
    echo "TEST MODE: submitting first ${TEST_N} of ${N} samples."
else
    ARRAY_RANGE="1-${N}%5"
    echo "Submitting ${N} sample(s) (${TOTAL} total in input dir)."
fi

echo "Active sample list : ${ACTIVE_LIST}"
echo "Array range        : ${ARRAY_RANGE}"
[[ -n "${TIME_OVERRIDE}" ]] && echo "Walltime override  : ${TIME_OVERRIDE}"
echo "Submitting..."

# ── Submit ────────────────────────────────────────────────────────────────────
SBATCH_ARGS=(
    --array="${ARRAY_RANGE}"
    --output="${OUTPUT_DIR}/logs/assembly_%A_%a.out"
    --error="${OUTPUT_DIR}/logs/assembly_%A_%a.err"
    --export="INPUT_DIR=${INPUT_DIR},OUTPUT_DIR=${OUTPUT_DIR},ACTIVE_LIST=${ACTIVE_LIST}"
)

[[ -n "${TIME_OVERRIDE}" ]] && SBATCH_ARGS+=(--time="${TIME_OVERRIDE}")

sbatch "${SBATCH_ARGS[@]}" "${SCRIPT_DIR}/metaG_assembly.sh"
