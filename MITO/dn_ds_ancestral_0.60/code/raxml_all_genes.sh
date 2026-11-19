#!/bin/bash

# ============================================================
# PATHS
# ============================================================

ROOT="/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision"

IN_DIR="$ROOT/codon_alignment"
OUT_ROOT="$ROOT/raxml_output"

mkdir -p "$OUT_ROOT"

shopt -s nullglob

# ============================================================
# CREATE PER-GENE FOLDERS AND SUBMIT RAXML JOBS
# ============================================================

for msa in "$IN_DIR"/*_codon_aligned.fna; do

    base="$(basename "$msa")"
    gene="${base%_codon_aligned.fna}"

    GENE_DIR="$OUT_ROOT/$gene"

    mkdir -p "$GENE_DIR"

    # Copy codon alignment into gene folder
    cp -f "$msa" "$GENE_DIR/${gene}.fna"

    # Check that Tetrahymena (tthy) has been removed
    if grep -q '^>tthy$' "$GENE_DIR/${gene}.fna"; then
        echo "SKIP: $gene still contains tthy"
        continue
    fi

    # Count sequences in alignment
    nseq=$(grep -c '^>' "$GENE_DIR/${gene}.fna" || true)

    if (( nseq < 4 )); then
        echo "SKIP: $gene has only $nseq sequences"
        continue
    fi

    # Skip genes that already have a completed support tree
    if [[ -s "$GENE_DIR/${gene}_tree_retry.raxml.support" ]]; then
        echo "SKIP: $gene already has a support tree"
        continue
    fi

    # ========================================================
    # CREATE SLURM JOB SCRIPT
    # ========================================================

    JOB_FILE="$GENE_DIR/raxml_job.sh"

    cat > "$JOB_FILE" <<EOF
#!/bin/bash
#SBATCH -q public
#SBATCH -J raxml_${gene}
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH -t 1-00:00:00
#SBATCH -o ${GENE_DIR}/raxml_${gene}_%j.out
#SBATCH -e ${GENE_DIR}/raxml_${gene}_%j.err


# ============================================================
# LOAD MPI AND RAXML-NG
# ============================================================

module purge
module load openmpi/4.1.7
module load raxml-ng-1.1.0-openmpi-np

# ============================================================
# MOVE INTO GENE FOLDER
# ============================================================

cd "$GENE_DIR"

# ============================================================
# RUN RAXML-NG (ONE LINE)
# ============================================================

mpirun -np 1 raxml-ng-mpi --all --msa ${gene}.fna --msa-format fasta --model GTR+G --data-type DNA --prefix ${gene}_tree_retry --threads 4 --tree 'rand{10}' --bs-trees 100

echo "RAxML-NG completed successfully for ${gene}"

EOF

    chmod +x "$JOB_FILE"

    # ========================================================
    # SUBMIT SLURM JOB
    # ========================================================

    echo "Submitting RAxML-NG: $gene ($nseq sequences)"
    sbatch "$JOB_FILE"

done

echo "All eligible RAxML-NG jobs submitted."
