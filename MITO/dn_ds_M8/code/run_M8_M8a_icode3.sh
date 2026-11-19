#!/bin/bash
#SBATCH -q grp_mlynch11
#SBATCH --partition=general
#SBATCH -J M8_M8a_i3_rev
#SBATCH -N 1
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH -t 2-00:00:00
#SBATCH -o M8_M8a_i3_rev_%j.out
#SBATCH -e M8_M8a_i3_rev_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL


# ============================================================
# 1. ENVIRONMENT
# ============================================================

module purge
module load mamba/latest

# Initialize environment
source activate pyenv

# Explicit codeml executable
CODEML="/home/rtelkar/bin/codeml"

# Python standard library only; no Biopython needed
PYTHON=$(command -v python3)

if [[ ! -x "$CODEML" ]]; then
    echo "ERROR: codeml executable not found: $CODEML"
    exit 1
fi

echo "===================================================="
echo "SLURM ENVIRONMENT"
echo "Node: $(hostname)"
echo "Python: $PYTHON"
echo "Python version: $($PYTHON --version)"
echo "Codeml: $CODEML"
echo "===================================================="

# ============================================================
# 2. DIRECTORIES
# ============================================================

BASE="/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision"

PHY_DIR="$BASE/phy_files"
TREE_DIR="$BASE/tree_final_gene"

OUTROOT="$BASE/dnds_results_rev/M8_vs_M8a_icode_3"

mkdir -p "$OUTROOT"

RAW_TSV="$OUTROOT/m8_vs_m8a_lrt_raw.tsv"

echo -e "gene\tlnL_M8a\tlnL_M8\tstat_2deltaLL" > "$RAW_TSV"

echo "===================================================="
echo "M8 vs M8a analysis"
echo "PHYLIP: $PHY_DIR"
echo "Trees:  $TREE_DIR"
echo "Output: $OUTROOT"
echo "icode:  3"
echo "===================================================="

# ============================================================
# 3. LOOP THROUGH GENE ALIGNMENTS
# ============================================================

for PHY in "$PHY_DIR"/*.phy; do

    GENE=$(basename "$PHY" .phy)

    TREE="$TREE_DIR/${GENE}.tree"

    echo ""
    echo "===================================================="
    echo "[$(date)] Processing $GENE"
    echo "===================================================="

    # --------------------------------------------------------
    # Skip orfX
    # --------------------------------------------------------

    if [[ "$GENE" == "orfX" ]]; then
        echo "Skipping orfX: only one species"
        echo -e "${GENE}\tNA\tNA\tNA" >> "$RAW_TSV"
        continue
    fi

    # --------------------------------------------------------
    # Check files
    # --------------------------------------------------------

    if [[ ! -s "$PHY" ]]; then
        echo "Skipping $GENE: missing PHYLIP alignment"
        echo -e "${GENE}\tNA\tNA\tNA" >> "$RAW_TSV"
        continue
    fi

    if [[ ! -s "$TREE" ]]; then
        echo "Skipping $GENE: missing tree"
        echo -e "${GENE}\tNA\tNA\tNA" >> "$RAW_TSV"
        continue
    fi

    # ========================================================
    # 4. VALIDATE ALIGNMENT AND TREE
    # NO BIOPYTHON REQUIRED
    # ========================================================

    if ! "$PYTHON" - "$PHY" "$TREE" <<'PY'
import sys
import re
from pathlib import Path

phy_file = Path(sys.argv[1])
tree_file = Path(sys.argv[2])

# ------------------------------------------------------------
# Read sequential PHYLIP
# ------------------------------------------------------------

with phy_file.open() as f:

    header = f.readline().split()

    if len(header) < 2:
        raise SystemExit("ERROR: Invalid PHYLIP header")

    nseq = int(header[0])
    length = int(header[1])

    records = []

    for line in f:

        if not line.strip():
            continue

        fields = line.split()

        if len(fields) < 2:
            raise SystemExit(
                f"ERROR: Invalid PHYLIP line: {line.strip()}"
            )

        name = fields[0]
        sequence = "".join(fields[1:]).upper()

        records.append((name, sequence))

# ------------------------------------------------------------
# Validate alignment
# ------------------------------------------------------------

if len(records) != nseq:
    raise SystemExit(
        f"ERROR: Expected {nseq} sequences, "
        f"found {len(records)}"
    )

names = [name for name, seq in records]

if len(set(names)) != len(names):
    raise SystemExit("ERROR: Duplicate PHYLIP names")

for name, seq in records:

    if len(seq) != length:
        raise SystemExit(
            f"ERROR: {name} length {len(seq)} "
            f"does not match {length}"
        )

if length % 3 != 0:
    raise SystemExit(
        f"ERROR: Alignment length {length} "
        "is not divisible by 3"
    )

if nseq < 3:
    raise SystemExit(
        "ERROR: Fewer than 3 sequences"
    )

# ------------------------------------------------------------
# Read Newick tree
# ------------------------------------------------------------

newick = tree_file.read_text().strip()

if not newick.endswith(";"):
    raise SystemExit("ERROR: Invalid Newick terminator")

# Match terminal names after '(' or ','.
# Works with the named, branch-length Newick files
# generated by the preceding tree-pruning script.
tips = re.findall(
    r'(?<=[(,])\s*([^():,;\s]+)\s*(?=:)',
    newick
)

tips = [tip.strip() for tip in tips]

if len(set(tips)) != len(tips):
    raise SystemExit("ERROR: Duplicate tree tips")

# ------------------------------------------------------------
# Compare species
# ------------------------------------------------------------

phy_names = set(names)
tree_names = set(tips)

only_phy = sorted(phy_names - tree_names)
only_tree = sorted(tree_names - phy_names)

if only_phy or only_tree:

    print("ERROR: PHYLIP and tree species mismatch")

    print("Only in PHYLIP:", only_phy)
    print("Only in tree:", only_tree)

    sys.exit(1)

if len(tips) != nseq:
    raise SystemExit(
        f"ERROR: Tree has {len(tips)} tips, "
        f"alignment has {nseq} sequences"
    )

print(
    f"Validation passed: {nseq} species, "
    f"{length} nucleotides, {length // 3} codons"
)

PY
    then
        echo "Skipping $GENE: validation failed"
        echo -e "${GENE}\tNA\tNA\tNA" >> "$RAW_TSV"
        continue
    fi

    # ========================================================
    # 5. CREATE OUTPUT DIRECTORIES
    # ========================================================

    GOUT="$OUTROOT/$GENE"

    D_M8A="$GOUT/M8a"
    D_M8="$GOUT/M8"

    mkdir -p "$D_M8A" "$D_M8"

    ALN_ABS=$(readlink -f "$PHY")
    TREE_ABS=$(readlink -f "$TREE")

    # ========================================================
    # 6. M8a NULL MODEL
    # ========================================================

    cat > "$D_M8A/m8a.ctl" <<EOF
      seqfile = $ALN_ABS
     treefile = $TREE_ABS
      outfile = ${GENE}_M8a.mlc

        noisy = 3
      verbose = 1
      runmode = 0

      seqtype = 1
    CodonFreq = 2

         model = 0
       NSsites = 8

        icode = 3

    fix_kappa = 0
        kappa = 2

    fix_omega = 1
        omega = 1

    cleandata = 1
        ncatG = 10
   Small_Diff = .5e-6
        method = 0
EOF

    echo "[$(date)] Running M8a: $GENE"

    # Remove old output so failed reruns cannot reuse stale lnL
    rm -f "$D_M8A/${GENE}_M8a.mlc"

    M8A_OK=0

    if (
        cd "$D_M8A"
        "$CODEML" m8a.ctl > m8a.log 2>&1
    ); then

        echo "M8a finished: $GENE"
        M8A_OK=1

    else

        echo "WARNING: M8a failed for $GENE"
        echo "See: $D_M8A/m8a.log"

    fi

    # ========================================================
    # 7. M8 ALTERNATIVE MODEL
    # ========================================================

    cat > "$D_M8/m8.ctl" <<EOF
      seqfile = $ALN_ABS
     treefile = $TREE_ABS
      outfile = ${GENE}_M8.mlc

        noisy = 3
      verbose = 1
      runmode = 0

      seqtype = 1
    CodonFreq = 2

         model = 0
       NSsites = 8

        icode = 3

    fix_kappa = 0
        kappa = 2

    fix_omega = 0
        omega = 1.5

    cleandata = 1
        ncatG = 10
   Small_Diff = .5e-6
        method = 0
EOF

    echo "[$(date)] Running M8: $GENE"

    rm -f "$D_M8/${GENE}_M8.mlc"

    M8_OK=0

    if (
        cd "$D_M8"
        "$CODEML" m8.ctl > m8.log 2>&1
    ); then

        echo "M8 finished: $GENE"
        M8_OK=1

    else

        echo "WARNING: M8 failed for $GENE"
        echo "See: $D_M8/m8.log"

    fi

    # ========================================================
    # 8. EXTRACT LOG LIKELIHOODS
    # ========================================================

    LNL_M8A="NA"
    LNL_M8="NA"

    M8A_FILE="$D_M8A/${GENE}_M8a.mlc"
    M8_FILE="$D_M8/${GENE}_M8.mlc"

    if [[ "$M8A_OK" -eq 1 && -s "$M8A_FILE" ]]; then

        LNL_M8A=$(
            grep -m1 "lnL(ntime" "$M8A_FILE" |
            awk '{print $5}' || true
        )

    fi

    if [[ "$M8_OK" -eq 1 && -s "$M8_FILE" ]]; then

        LNL_M8=$(
            grep -m1 "lnL(ntime" "$M8_FILE" |
            awk '{print $5}' || true
        )

    fi

    [[ -z "$LNL_M8A" ]] && LNL_M8A="NA"
    [[ -z "$LNL_M8" ]] && LNL_M8="NA"

    # ========================================================
    # 9. CALCULATE LIKELIHOOD RATIO STATISTIC
    # ========================================================

    if [[ "$LNL_M8A" != "NA" && "$LNL_M8" != "NA" ]]; then

        STAT=$("$PYTHON" - "$LNL_M8A" "$LNL_M8" <<'PY'
import sys
import math

try:

    l0 = float(sys.argv[1])
    l1 = float(sys.argv[2])

    if not math.isfinite(l0) or not math.isfinite(l1):
        print("NA")

    else:
        stat = 2.0 * (l1 - l0)
        print(f"{stat:.8f}")

except (ValueError, IndexError):
    print("NA")

PY
)

    else

        STAT="NA"

    fi

    # --------------------------------------------------------
    # Write result row
    # --------------------------------------------------------

    echo -e "${GENE}\t${LNL_M8A}\t${LNL_M8}\t${STAT}" >> "$RAW_TSV"

    echo ""
    echo "RESULT: $GENE"
    echo "lnL M8a  = $LNL_M8A"
    echo "lnL M8   = $LNL_M8"
    echo "2deltaLL = $STAT"
    echo ""

done

# ============================================================
# 10. GENERATE FINAL CSV
# ============================================================

"$PYTHON" - "$RAW_TSV" "$OUTROOT" <<'PY'

import math
import csv
import sys
from pathlib import Path

raw_file = Path(sys.argv[1])
outroot = Path(sys.argv[2])

def p_chi2_df1(x):

    if x < 0:
        return 1.0

    return math.erfc(
        math.sqrt(x / 2.0)
    )

rows = []

with raw_file.open() as f:

    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:

        gene = row["gene"]
        l0 = row["lnL_M8a"]
        l1 = row["lnL_M8"]
        stat = row["stat_2deltaLL"]

        try:

            x = float(stat)

            if not math.isfinite(x):
                raise ValueError("Invalid statistic")

            p = p_chi2_df1(
                max(x, 0.0)
            )

            sig5 = "YES" if x >= 3.841 else "NO"
            sig1 = "YES" if x >= 6.635 else "NO"

            rows.append([
                gene,
                l0,
                l1,
                f"{x:.6g}",
                f"{p:.6g}",
                sig5,
                sig1
            ])

        except (ValueError, TypeError):

            rows.append([
                gene,
                l0,
                l1,
                "NA",
                "NA",
                "NA",
                "NA"
            ])

csv_file = outroot / "m8_vs_m8a_lrt_results.csv"

with csv_file.open("w", newline="") as f:

    writer = csv.writer(f)

    writer.writerow([
        "gene",
        "lnL_M8a",
        "lnL_M8",
        "stat_2deltaLL",
        "p_chi2_df1",
        "sig_5pct",
        "sig_1pct"
    ])

    writer.writerows(rows)

print(f"Final results saved: {csv_file}")

PY

# ============================================================
# 11. FINISHED
# ============================================================

echo ""
echo "===================================================="
echo "M8 vs M8a analysis complete"
echo "Genetic code: icode = 3"
echo "Results: $OUTROOT"
echo "Raw TSV: $RAW_TSV"
echo "CSV: $OUTROOT/m8_vs_m8a_lrt_results.csv"
echo "===================================================="

