#!/bin/bash
#SBATCH -q grp_mlynch11
#SBATCH --partition=general
#SBATCH -J Pairwise_M0_rev
#SBATCH -N 1
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH -t 3-00:00:00
#SBATCH -o Pairwise_M0_rev_%j.out
#SBATCH -e Pairwise_M0_rev_%j.err
#SBATCH --mail-type=END,FAIL


# ============================================================
# 1. ENVIRONMENT
# ============================================================

module purge
module load mamba/latest
source activate pyenv

CODEML="/home/rtelkar/bin/codeml"
PYTHON="$(command -v python3)"

if [[ ! -x "$CODEML" ]]; then
    echo "ERROR: codeml not found: $CODEML"
    exit 1
fi

# ============================================================
# 2. DIRECTORIES
# ============================================================

BASE="/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision"

PHY_DIR="$BASE/phy_files"
TREE_DIR="$BASE/tree_final_gene"

OUTBASE="$BASE/dnds_results_rev"

PAIR_ROOT="$OUTBASE/pairwise"
M0_ROOT="$OUTBASE/model0"

mkdir -p "$PAIR_ROOT" "$M0_ROOT"

# Set RESUME=0 to force rerun
RESUME="${RESUME:-1}"

echo "=============================================="
echo "Pairwise dN/dS + Model 0"
echo "Node: $(hostname)"
echo "Python: $PYTHON"
echo "Codeml: $CODEML"
echo "Genetic code: icode = 3"
echo "=============================================="

# ============================================================
# 3. VALIDATE INPUTS (NO BIOPYTHON)
# ============================================================

validate_inputs() {

    "$PYTHON" - "$1" "$2" <<'PY'
import sys
import re
from pathlib import Path

phy = Path(sys.argv[1])
tree = Path(sys.argv[2])

with phy.open() as f:
    header = f.readline().split()

    if len(header) < 2:
        raise SystemExit("Invalid PHYLIP header")

    nseq, length = map(int, header[:2])
    records = []

    for line in f:
        if not line.strip():
            continue

        parts = line.split()

        if len(parts) < 2:
            raise SystemExit("Invalid sequence line")

        records.append(
            (parts[0], "".join(parts[1:]).upper())
        )

if len(records) != nseq:
    raise SystemExit("Sequence count mismatch")

if nseq < 2:
    raise SystemExit("Fewer than two sequences")

if length % 3 != 0:
    raise SystemExit("Alignment length not divisible by 3")

names = [name for name, seq in records]

if len(set(names)) != len(names):
    raise SystemExit("Duplicate sequence names")

for name, seq in records:
    if len(seq) != length:
        raise SystemExit(
            f"Incorrect sequence length: {name}"
        )

newick = tree.read_text().strip()

if not newick.endswith(";"):
    raise SystemExit("Invalid Newick tree")

tips = re.findall(
    r'(?<=[(,])\s*([A-Za-z0-9_.-]+)\s*(?=\s*:)',
    newick
)

if len(tips) != len(set(tips)):
    raise SystemExit("Duplicate tree tips")

if set(names) != set(tips) or len(tips) != nseq:
    print("PHYLIP only:", sorted(set(names)-set(tips)))
    print("Tree only:", sorted(set(tips)-set(names)))
    raise SystemExit("Species mismatch")

print(
    f"Validated: {nseq} species, "
    f"{length} nucleotides, {length//3} codons"
)
PY
}

# ============================================================
# 4. CHECK COMPLETED RUN
# ============================================================

has_lnL() {
    [[ -s "$1" ]] && grep -q 'lnL(ntime' "$1"
}

# ============================================================
# 5. LOOP THROUGH ALL GENES
# ============================================================

for PHY in "$PHY_DIR"/*.phy; do

    GENE=$(basename "$PHY" .phy)
    TREE="$TREE_DIR/${GENE}.tree"

    echo ""
    echo "=============================================="
    echo "[$(date)] Processing $GENE"
    echo "=============================================="

    if [[ "$GENE" == "orfX" ]]; then
        echo "Skipping orfX: single species"
        continue
    fi

    if [[ ! -s "$TREE" ]]; then
        echo "Skipping $GENE: missing tree"
        continue
    fi

    if ! validate_inputs "$PHY" "$TREE"; then
        echo "Skipping $GENE: input validation failed"
        continue
    fi

    ALN_ABS="$(readlink -f "$PHY")"
    TREE_ABS="$(readlink -f "$TREE")"

    # ========================================================
    # 6. PAIRWISE dN/dS
    # ========================================================

    PAIR_DIR="$PAIR_ROOT/$GENE"
    mkdir -p "$PAIR_DIR"

    cat > "$PAIR_DIR/codeml.ctl" <<EOF
      seqfile = $ALN_ABS
     treefile = $TREE_ABS
      outfile = ${GENE}_pairwise.mlc

        noisy = 3
      verbose = 1

      runmode = -2
      seqtype = 1

    CodonFreq = 2

         model = 0
       NSsites = 0

        icode = 3

    fix_kappa = 0
        kappa = 2

    fix_omega = 0
        omega = 1

    cleandata = 0
   Small_Diff = .5e-6
        method = 0
EOF

    PAIR_OUT="$PAIR_DIR/${GENE}_pairwise.mlc"

    if [[ "$RESUME" == "1" ]] &&
       [[ -s "$PAIR_OUT" ]] &&
       [[ -s "$PAIR_DIR/2ML.dN" ]] &&
       [[ -s "$PAIR_DIR/2ML.dS" ]] &&
       [[ "$PAIR_OUT" -nt "$PHY" ]] &&
       [[ "$PAIR_OUT" -nt "$PAIR_DIR/codeml.ctl" ]]; then

        echo "PAIRWISE: $GENE already completed"

    else

        echo "[$(date)] Running pairwise: $GENE"

        rm -f "$PAIR_OUT" \
              "$PAIR_DIR/2ML.dN" \
              "$PAIR_DIR/2ML.dS" \
              "$PAIR_DIR/2ML.t"

        if (
            cd "$PAIR_DIR"
            "$CODEML" codeml.ctl > codeml.log 2>&1
        ); then
            echo "PAIRWISE completed: $GENE"
        else
            echo "WARNING: Pairwise failed: $GENE"
            echo "See $PAIR_DIR/codeml.log"
        fi
    fi

    # ========================================================
    # 7. MODEL 0 (M0)
    # ========================================================

    M0_DIR="$M0_ROOT/$GENE"
    mkdir -p "$M0_DIR"

    cat > "$M0_DIR/codeml.ctl" <<EOF
      seqfile = $ALN_ABS
     treefile = $TREE_ABS
      outfile = ${GENE}_M0.mlc

        noisy = 3
      verbose = 1

      runmode = 0
      seqtype = 1

    CodonFreq = 2

         model = 0
       NSsites = 0

        icode = 3

    fix_kappa = 0
        kappa = 2

    fix_omega = 0
        omega = 1

    cleandata = 0
   Small_Diff = .5e-6
        method = 0
EOF

    M0_OUT="$M0_DIR/${GENE}_M0.mlc"

    if [[ "$RESUME" == "1" ]] &&
       has_lnL "$M0_OUT" &&
       [[ "$M0_OUT" -nt "$PHY" ]] &&
       [[ "$M0_OUT" -nt "$TREE" ]] &&
       [[ "$M0_OUT" -nt "$M0_DIR/codeml.ctl" ]]; then

        echo "MODEL 0: $GENE already completed"

    else

        echo "[$(date)] Running Model 0: $GENE"

        rm -f "$M0_OUT"

        if (
            cd "$M0_DIR"
            "$CODEML" codeml.ctl > codeml.log 2>&1
        ); then
            echo "MODEL 0 completed: $GENE"
        else
            echo "WARNING: Model 0 failed: $GENE"
            echo "See $M0_DIR/codeml.log"
        fi
    fi

done

# ============================================================
# 8. SUMMARIZE MODEL 0 RESULTS
# ============================================================

"$PYTHON" - "$M0_ROOT" <<'PY'

import sys
import re
import csv
from pathlib import Path

root = Path(sys.argv[1])

rows = []

lnl_re = re.compile(
    r"lnL\(ntime.*?\):\s*([-\d.Ee+]+)"
)

omega_re = re.compile(
    r"omega\s*\(dN/dS\)\s*=\s*([-\d.Ee+]+)",
    re.I
)

for gene_dir in sorted(root.iterdir()):

    if not gene_dir.is_dir():
        continue

    gene = gene_dir.name
    mlc = gene_dir / f"{gene}_M0.mlc"

    lnl = "NA"
    omega = "NA"

    if mlc.exists():

        text = mlc.read_text(errors="ignore")

        m = lnl_re.search(text)
        if m:
            lnl = m.group(1)

        m = omega_re.search(text)
        if m:
            omega = m.group(1)

    rows.append([gene, lnl, omega])

outfile = root / "model0_summary.csv"

with outfile.open("w", newline="") as f:

    writer = csv.writer(f)
    writer.writerow(["gene", "lnL", "omega_M0"])
    writer.writerows(rows)

print(f"Model 0 summary: {outfile}")

PY

# ============================================================
# 9. FINISHED
# ============================================================

echo ""
echo "=============================================="
echo "Pairwise and Model 0 analyses completed"
echo "Pairwise results: $PAIR_ROOT"
echo "Model 0 results: $M0_ROOT"
echo "=============================================="

