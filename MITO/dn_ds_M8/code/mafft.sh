#!/bin/bash

#SBATCH -q public

#SBATCH -J mafft_per_gene

#SBATCH -N 1

#SBATCH --mem=32G

#SBATCH --cpus-per-task=8

#SBATCH -t 2-00:00:00

#SBATCH -o mafft_per_gene_%j.out

#SBATCH -e mafft_per_gene_%j.err

#SBATCH --mail-user=$USER@asu.edu

#SBATCH --mail-type=END,FAIL


# === Root ===

PNPS_ROOT="/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision"



# === Env ===

module purge

source activate pyenv   # ensure mafft is available in this env



# === Align all genes in one folder ===

IN_DIR="$PNPS_ROOT/gene_fasta_protein"

OUT_DIR="$PNPS_ROOT/mafft_alignment"

mkdir -p "$OUT_DIR"



shopt -s nullglob

for faa in "$IN_DIR"/*.faa; do

  gene="$(basename "$faa" .faa)"

  echo "Aligning $gene ..."

  mafft --thread 8 --auto "$faa" > "$OUT_DIR/${gene}_aligned.faa"

done

echo "Done. Outputs in: $OUT_DIR"


