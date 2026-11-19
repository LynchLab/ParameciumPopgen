#!/bin/bash
#SBATCH -q public
#SBATCH -J raxml_concat
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH -t 2-00:00:00
#SBATCH -o raxml_concat_%j.out
#SBATCH -e raxml_concat_%j.err


# ============================================================
# LOAD MODULES
# ============================================================

module purge
module load openmpi/4.1.7
module load raxml-ng-1.1.0-openmpi-np

# ============================================================
# PATHS
# ============================================================

ROOT="/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision"

IN_DIR="$ROOT/codon_alignment"
OUT_DIR="$ROOT/raxml_output/concatenate"

mkdir -p "$OUT_DIR"

# Copy concatenated alignment
cp "$IN_DIR/concatenate.fna" "$OUT_DIR/concatenate.fna"

cd "$OUT_DIR"

export OMP_NUM_THREADS=1

# ============================================================
# RUN RAXML-NG (ONE LINE)
# ============================================================

mpirun --bind-to none -np 1 raxml-ng-mpi --all --msa concatenate.fna --msa-format fasta --model GTR+G --data-type DNA --prefix concatenate_tree --threads 1 --extra thread-nopin --tree 'rand{10}' --bs-trees 100

echo "RAxML-NG concatenated tree completed successfully."

