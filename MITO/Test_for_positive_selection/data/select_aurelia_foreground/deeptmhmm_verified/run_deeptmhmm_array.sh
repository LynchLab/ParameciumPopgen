#!/bin/bash
#SBATCH -q grp_mlynch11
#SBATCH --partition=general
#SBATCH -J DeepTMHMM_verified
#SBATCH -N 1
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH -t 1-00:00:00
#SBATCH -o /data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision/dnds_results_rev/select_foreground/deeptmhmm_verified/logs/deeptmhmm_%A_%a.out
#SBATCH -e /data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision/dnds_results_rev/select_foreground/deeptmhmm_verified/logs/deeptmhmm_%A_%a.err


# ============================================================
# CONFIGURATION
# ============================================================

ROOT="/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision/dnds_results_rev/select_foreground/deeptmhmm_verified"

MODE="${1:-}"

MANIFEST="$ROOT/deeptmhmm_manifest.txt"

# ============================================================
# SUBMIT MODE
# ============================================================

if [[ "$MODE" == "submit" ]]; then

    mkdir -p "$ROOT/logs"

    # Find individual FASTAs only:
    # ROOT/gene/comparison/species/protein.faa

    find "$ROOT" \
        -mindepth 4 \
        -maxdepth 4 \
        -type f \
        -name "*.faa" \
        ! -name "all_deeptmhmm_input.faa" \
        | sort > "$MANIFEST"

    TOTAL=$(wc -l < "$MANIFEST")

    echo "=========================================="
    echo "DeepTMHMM SLURM array submission"
    echo "=========================================="
    echo "Root: $ROOT"
    echo "FASTA files: $TOTAL"

    if (( TOTAL == 0 )); then
        echo "ERROR: No FASTA files found."
        exit 1
    fi

    echo
    echo "Input FASTAs:"
    cat -n "$MANIFEST"

    echo
    echo "Submitting $TOTAL independent jobs..."

    sbatch \
        --array="0-$((TOTAL - 1))%4" \
        --chdir="$ROOT" \
        --export="ALL,MANIFEST=$MANIFEST" \
        "$0" worker

    exit $?
fi

# ============================================================
# WORKER MODE
# ============================================================

if [[ "$MODE" == "worker" ]]; then

    module load mamba/latest
    source activate deeptmhmm

    if ! command -v biolib >/dev/null 2>&1; then
        echo "ERROR: biolib not available."
        exit 1
    fi

    : "${SLURM_ARRAY_TASK_ID:?Missing array task ID}"

    : "${MANIFEST:?Missing manifest}"

    # Array 0 corresponds to manifest line 1
    LINE=$((SLURM_ARRAY_TASK_ID + 1))

    FAA=$(sed -n "${LINE}p" "$MANIFEST")

    if [[ -z "$FAA" || ! -s "$FAA" ]]; then
        echo "ERROR: FASTA missing: $FAA"
        exit 1
    fi

    SPECIES=$(basename "$(dirname "$FAA")")
    COMPARISON=$(basename "$(dirname "$(dirname "$FAA")")")
    GENE=$(basename "$(dirname "$(dirname "$(dirname "$FAA")")")")

    BASE=$(basename "$FAA" .faa)

    DIR=$(dirname "$FAA")

    OUTDIR="$DIR/deeptmhmm_out"

    TOPO="$OUTDIR/biolib_results/predicted_topologies.3line"

    echo "================================================"
    echo "DeepTMHMM verified run"
    echo "================================================"
    echo "Job ID: ${SLURM_JOB_ID:-NA}"
    echo "Array task: $SLURM_ARRAY_TASK_ID"
    echo "Gene: $GENE"
    echo "Comparison: $COMPARISON"
    echo "Species: $SPECIES"
    echo "Input: $FAA"
    echo "Output: $OUTDIR"
    echo "================================================"

    # --------------------------------------------------------
    # SKIP COMPLETED PREDICTIONS
    # --------------------------------------------------------

    if [[ -s "$TOPO" ]]; then
        echo "SKIPPED: Existing topology prediction."
        exit 0
    fi

    # --------------------------------------------------------
    # RUN DEEPTMHMM
    # --------------------------------------------------------

    mkdir -p "$OUTDIR"

    cp "$FAA" "$OUTDIR/" || exit 1

    (
        cd "$OUTDIR" || exit 1

        biolib run DTU/DeepTMHMM \
            --fasta "$(basename "$FAA")" \
            > "${BASE}.deeptmhmm.log" 2>&1
    )

    STATUS=$?

    # --------------------------------------------------------
    # VERIFY OUTPUT
    # --------------------------------------------------------

    if [[ $STATUS -eq 0 && -s "$TOPO" ]]; then

        echo "SUCCESS: $GENE/$COMPARISON/$SPECIES"

    else

        echo "FAILED: $GENE/$COMPARISON/$SPECIES"

        echo "Log: $OUTDIR/${BASE}.deeptmhmm.log"

        echo "Files generated:"
        find "$OUTDIR" -maxdepth 3 -type f

        exit 1
    fi

    exit 0
fi

echo "Usage:"
echo "  bash run_deeptmhmm_array.sh submit"
echo "  bash run_deeptmhmm_array.sh worker"

exit 1

