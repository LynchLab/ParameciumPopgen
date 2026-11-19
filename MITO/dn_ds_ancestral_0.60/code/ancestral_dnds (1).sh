#!/bin/bash

# ============================================================
# Run PAML codeml ASR using revised PHYLIP alignments
# and gene-specific rooted trees
#
# Model: M0 (one omega)
# Genetic code: icode = 3
# RateAncestor = 2
# ============================================================


# ============================================================
# 1. DIRECTORIES
# ============================================================

ROOT="/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision"

PHY_ROOT="$ROOT/phy_files"

TREE_ROOT="$ROOT/tree_final_gene"

OUT_ROOT="$ROOT/dnds_results_rev/ancestral"

mkdir -p "$OUT_ROOT"

# ============================================================
# 2. CHECK CODEML
# ============================================================

if ! command -v codeml >/dev/null 2>&1; then
    echo "ERROR: codeml not found in PATH."
    echo "Activate your PAML environment or load the PAML module."
    exit 1
fi

echo "=================================================="
echo "PAML codeml ancestral reconstruction"
echo "Alignment directory: $PHY_ROOT"
echo "Tree directory:      $TREE_ROOT"
echo "Output directory:    $OUT_ROOT"
echo "Genetic code:        icode = 3"
echo "Model:               M0"
echo "=================================================="

# ============================================================
# 3. LOOP THROUGH ALL PHYLIP ALIGNMENTS
# ============================================================

for phy_src in "$PHY_ROOT"/*.phy; do

    # Extract gene name
    gene=$(basename "$phy_src" .phy)

    tree_src="$TREE_ROOT/${gene}.tree"

    # --------------------------------------------------------
    # Check input files
    # --------------------------------------------------------

    if [[ ! -s "$phy_src" ]]; then
        echo "WARNING: Skipping $gene (missing alignment)"
        continue
    fi

    if [[ ! -s "$tree_src" ]]; then
        echo "WARNING: Skipping $gene (missing tree: $tree_src)"
        continue
    fi

    # --------------------------------------------------------
    # Create gene output directory
    # --------------------------------------------------------

    outdir="$OUT_ROOT/$gene"

    mkdir -p "$outdir"

    # --------------------------------------------------------
    # Copy alignment and tree
    # --------------------------------------------------------

    cp -f "$phy_src" "$outdir/${gene}.phy"
    cp -f "$tree_src" "$outdir/${gene}.tree"

    # --------------------------------------------------------
    # Create codeml control file
    # --------------------------------------------------------

    cat > "$outdir/codeml.ctl" <<EOF
      seqfile = ${gene}.phy
     treefile = ${gene}.tree
      outfile = mlc_asr.txt

        noisy = 3
      verbose = 1
      runmode = 0

      seqtype = 1
   CodonFreq = 2

         model = 0
       NSsites = 0

        icode = 3

   fix_kappa = 0
       kappa = 2.0

   fix_omega = 0
       omega = 1

    cleandata = 0
RateAncestor = 2
EOF

    # --------------------------------------------------------
    # Run codeml
    # --------------------------------------------------------

    echo "Running codeml ASR for $gene ..."

    if (
        cd "$outdir"
        codeml codeml.ctl > codeml.log 2>&1
    ); then

        echo "SUCCESS: $gene"

    else

        echo "FAILED: $gene"
        echo "Check: $outdir/codeml.log"

    fi

done

# ============================================================
# 4. FINISHED
# ============================================================

echo ""
echo "=================================================="
echo "Ancestral reconstruction jobs completed."
echo "Results: $OUT_ROOT"
echo "=================================================="

