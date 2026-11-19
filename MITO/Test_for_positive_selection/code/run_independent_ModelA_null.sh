#!/bin/bash
#SBATCH -q grp_mlynch11
#SBATCH --partition=general
#SBATCH -J ModelA_null_rev
#SBATCH -N 1
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH -t 2-00:00:00
#SBATCH -o ModelA_%A_%a.out
#SBATCH -e ModelA_%A_%a.err
#SBATCH --mail-type=END,FAIL


# ============================================================
# 1. DIRECTORIES
# ============================================================

BASE="/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision"

PHY_DIR="$BASE/phy_files"
TREE_DIR="$BASE/tree_final_gene"

OUTROOT="$BASE/dnds_results_rev/Model_A_null"

CODEML="/home/rtelkar/bin/codeml"

SCRIPT="$(readlink -f "${BASH_SOURCE[0]}")"

mkdir -p "$OUTROOT"

MODE="${1:-}"

# ============================================================
# 2. SUBMIT INDEPENDENT GENE + FOREGROUND JOBS
# ============================================================

if [[ "$MODE" == "submit" ]]; then

    # Create a unique manifest for this submission.
    MANIFEST=$(mktemp "$OUTROOT/manifest_XXXXXXXX.tsv")

    python3 - "$PHY_DIR" "$TREE_DIR" "$MANIFEST" <<'PY'
import sys
import re
from pathlib import Path

phy_dir = Path(sys.argv[1])
tree_dir = Path(sys.argv[2])
manifest = Path(sys.argv[3])

tip_pattern = re.compile(
    r'(?<=[(,])\s*([A-Za-z0-9_.-]+)\s*(?=\s*:)'
)

jobs = []
genes = 0

for phy in sorted(phy_dir.glob("*.phy")):

    if not phy.is_file() or phy.stat().st_size == 0:
        continue

    gene = phy.stem
    tree = tree_dir / f"{gene}.tree"

    if not tree.is_file() or tree.stat().st_size == 0:
        print(f"SKIP {gene}: missing tree")
        continue

    try:
        with phy.open() as f:
            header = f.readline().split()
            nseq, length = map(int, header[:2])

            records = []
            for line in f:
                if not line.strip():
                    continue
                fields = line.split()
                if len(fields) < 2:
                    raise ValueError("Invalid sequence line")
                records.append(
                    (fields[0], "".join(fields[1:]))
                )

        if nseq < 3:
            raise ValueError("fewer than 3 species")

        if length % 3:
            raise ValueError("alignment length not divisible by 3")

        if len(records) != nseq:
            raise ValueError("PHYLIP sequence count mismatch")

        names = [name for name, seq in records]

        if len(set(names)) != nseq:
            raise ValueError("duplicate alignment names")

        if any(len(seq) != length for _, seq in records):
            raise ValueError("unequal alignment lengths")

        newick = tree.read_text().strip()

        if not newick.endswith(";"):
            raise ValueError("invalid Newick terminator")

        tips = tip_pattern.findall(newick)

        if (
            len(tips) != nseq
            or len(set(tips)) != nseq
            or set(tips) != set(names)
        ):
            raise ValueError(
                "PHYLIP/tree names mismatch; "
                f"PHYLIP-only={sorted(set(names)-set(tips))}, "
                f"tree-only={sorted(set(tips)-set(names))}"
            )

    except (ValueError, IndexError) as exc:
        print(f"SKIP {gene}: {exc}")
        continue

    genes += 1

    for tip in tips:
        jobs.append((gene, tip))

with manifest.open("w") as out:
    for gene, tip in jobs:
        out.write(f"{gene}\t{tip}\n")

print(f"Eligible genes: {genes}")
print(f"Foreground tasks: {len(jobs)}")
print(f"Manifest: {manifest}")
PY

    TOTAL=$(wc -l < "$MANIFEST")

    if (( TOTAL == 0 )); then
        echo "ERROR: No eligible foreground tasks"
        exit 1
    fi

    # Maximum 16 concurrent foreground tasks.
    # Each task runs both null and alternative models.
    echo "Submitting $TOTAL independent tasks"

    sbatch \
        --array="0-$((TOTAL-1))%16" \
        --export="ALL,MANIFEST=$MANIFEST" \
        "$SCRIPT" worker

    exit 0
fi

# ============================================================
# 3. SUMMARIZE COMPLETED RESULTS
# ============================================================

if [[ "$MODE" == "summarize" ]]; then

    python3 - "$OUTROOT" <<'PY'
import sys
import re
import csv
import math
from pathlib import Path

root = Path(sys.argv[1])

lrt_csv = root / "branch_site_ModelA_LRT.csv"
beb_csv = root / "branch_site_ModelA_BEB_sites.csv"

lnl_re = re.compile(
    r"lnL\(ntime.*?\):\s*"
    r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?)"
)

beb_line = re.compile(
    r"^\s*(\d+)\s+([A-Z*])\s+"
    r"(\d*\.?\d+)(\*{0,2})"
    r"(?:\s+(\d*\.?\d+)\s*\+\-\s*(\d*\.?\d+))?"
)

def get_lnl(path):
    if not path.exists():
        return None

    match = lnl_re.search(
        path.read_text(errors="ignore")
    )

    if not match:
        return None

    value = float(match.group(1))
    return value if math.isfinite(value) else None


lrt_rows = []
beb_rows = []

for gene_dir in sorted(root.iterdir()):

    if not gene_dir.is_dir():
        continue

    gene = gene_dir.name
    tree_dir = gene_dir / "trees"

    if not tree_dir.exists():
        continue

    for foreground_tree in sorted(tree_dir.glob("*.nwk")):

        tip = foreground_tree.stem

        dnull = gene_dir / "null" / tip
        dalt = gene_dir / "ModelA" / tip

        null_file = dnull / f"{gene}_{tip}_BSnull.mlc"
        alt_file = dalt / f"{gene}_{tip}_BSalt.mlc"

        null_ok = (dnull / "success.flag").exists()
        alt_ok = (dalt / "success.flag").exists()

        ln0 = get_lnl(null_file) if null_ok else None
        ln1 = get_lnl(alt_file) if alt_ok else None

        stat = None
        p_mix = None
        p_plain = None

        if ln0 is not None and ln1 is not None:

            stat = max(0.0, 2.0 * (ln1 - ln0))

            p_plain = math.erfc(math.sqrt(stat / 2.0))
            p_mix = 0.5 * p_plain

        def fmt(x):
            return "NA" if x is None else f"{x:.8g}"

        lrt_rows.append([
            gene, tip,
            fmt(ln0),
            fmt(ln1),
            fmt(stat),
            fmt(p_mix),
            "NA" if p_mix is None else
                ("YES" if p_mix < 0.05 else "NO"),
            "NA" if p_mix is None else
                ("YES" if p_mix < 0.01 else "NO"),
            fmt(p_plain)
        ])

        # Extract BEB only from successful alternative runs.
        if not alt_ok or not alt_file.exists():
            continue

        text = alt_file.read_text(errors="ignore")

        match = re.search(
            r"Bayes Empirical Bayes.*?"
            r"Positively selected sites.*?\n"
            r"(.*?)(?:\n\s*\n|\Z)",
            text,
            re.S | re.I
        )

        if not match:
            continue

        for line in match.group(1).splitlines():

            m = beb_line.match(line)

            if not m:
                continue

            site, aa, prob, stars, meanw, se = m.groups()

            probability = float(prob)

            if probability >= 0.95:
                beb_rows.append([
                    gene,
                    tip,
                    site,
                    aa,
                    f"{probability:.5f}",
                    stars or "",
                    meanw or "",
                    se or ""
                ])

with lrt_csv.open("w", newline="") as f:
    writer = csv.writer(f)

    writer.writerow([
        "gene",
        "foreground",
        "lnL_null",
        "lnL_alt",
        "stat_2deltaLL",
        "p_mixture_half_chi2_df1",
        "sig_5pct",
        "sig_1pct",
        "p_plain_chi2_df1"
    ])

    writer.writerows(lrt_rows)

with beb_csv.open("w", newline="") as f:
    writer = csv.writer(f)

    writer.writerow([
        "gene",
        "foreground",
        "site_index",
        "aa",
        "post_prob_w>1",
        "stars",
        "post_mean_w",
        "post_se"
    ])

    writer.writerows(beb_rows)

print(f"LRT tests: {len(lrt_rows)}")
print(f"BEB sites >= 0.95: {len(beb_rows)}")
print(f"LRT CSV: {lrt_csv}")
print(f"BEB CSV: {beb_csv}")
PY

    exit 0
fi

# ============================================================
# 4. WORKER: ONE GENE + ONE FOREGROUND
# ============================================================

if [[ "$MODE" != "worker" ]]; then
    echo "Usage:"
    echo "  bash $SCRIPT submit"
    echo "  bash $SCRIPT summarize"
    exit 1
fi

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
    echo "ERROR: worker must run as a SLURM array task"
    exit 1
fi

if [[ -z "${MANIFEST:-}" || ! -s "$MANIFEST" ]]; then
    echo "ERROR: Manifest missing"
    exit 1
fi

module purge
module load mamba/latest
source activate pyenv

if [[ ! -x "$CODEML" ]]; then
    echo "ERROR: codeml not found"
    exit 1
fi

PYTHON="$(command -v python3)"

LINE=$((SLURM_ARRAY_TASK_ID + 1))

ENTRY=$(sed -n "${LINE}p" "$MANIFEST")

if [[ -z "$ENTRY" ]]; then
    echo "ERROR: No task at manifest line $LINE"
    exit 1
fi

IFS=$'\t' read -r GENE TIP <<< "$ENTRY"

PHY="$PHY_DIR/${GENE}.phy"
TREE="$TREE_DIR/${GENE}.tree"

if [[ ! -s "$PHY" || ! -s "$TREE" ]]; then
    echo "ERROR: Missing gene input files"
    exit 1
fi

echo "============================================"
echo "Gene: $GENE"
echo "Foreground: $TIP"
echo "Task: $SLURM_ARRAY_TASK_ID"
echo "Node: $(hostname)"
echo "============================================"

# ============================================================
# 5. GENERATE THIS FOREGROUND TREE
# ============================================================

GENE_ROOT="$OUTROOT/$GENE"

DIR_TREE="$GENE_ROOT/trees"
DIR_NULL="$GENE_ROOT/null/$TIP"
DIR_ALT="$GENE_ROOT/ModelA/$TIP"

mkdir -p "$DIR_TREE" "$DIR_NULL" "$DIR_ALT"

FTREE="$DIR_TREE/${TIP}.nwk"

"$PYTHON" - "$TREE" "$TIP" "$FTREE" <<'PY'
import re
import sys
from pathlib import Path

tree_path = Path(sys.argv[1])
tip = sys.argv[2]
output = Path(sys.argv[3])

src = tree_path.read_text().strip()

# Remove any pre-existing PAML labels
src = re.sub(
    r'#\d+(?=\s*[,):;])',
    '',
    src
)

# Label only the requested terminal branch
pattern = re.compile(
    rf'(?<=[(,])\s*({re.escape(tip)})(?=\s*:)'
)

labelled, count = pattern.subn(
    lambda m: m.group(1) + "#1",
    src,
    count=1
)

if count != 1:
    raise SystemExit(
        f"ERROR: Foreground tip not found: {tip}"
    )

content = labelled + "\n"

if not output.exists() or output.read_text() != content:
    output.write_text(content)

print(f"Foreground tree: {output}")
PY

ALN_ABS="$(readlink -f "$PHY")"
FTREE_ABS="$(readlink -f "$FTREE")"

RESUME="${RESUME:-1}"

# ============================================================
# 6. RUN NULL AND ALTERNATIVE
# ============================================================

run_model() {

    local MODEL_NAME="$1"
    local RUN_DIR="$2"
    local FIX_OMEGA="$3"
    local OMEGA="$4"
    local OUTPUT_NAME="$5"
    local CTL_NAME="$6"
    local LOG_NAME="$7"

    local OUTPUT="$RUN_DIR/$OUTPUT_NAME"
    local CTL="$RUN_DIR/$CTL_NAME"
    local LOG="$RUN_DIR/$LOG_NAME"
    local FLAG="$RUN_DIR/success.flag"

    # Prepare control file without changing it unnecessarily
    local TMP
    TMP=$(mktemp "$RUN_DIR/.ctl.XXXXXX")

    cat > "$TMP" <<EOF
      seqfile = $ALN_ABS
     treefile = $FTREE_ABS
      outfile = $OUTPUT_NAME

        noisy = 3
      verbose = 1
      runmode = 0

      seqtype = 1
    CodonFreq = 2

         model = 2
       NSsites = 2

        icode = 3

    fix_kappa = 0
        kappa = 2

    fix_omega = $FIX_OMEGA
        omega = $OMEGA

    cleandata = 1
        ncatG = 10
   Small_Diff = .5e-6
        method = 0
EOF

    if [[ ! -f "$CTL" ]] || ! cmp -s "$TMP" "$CTL"; then
        mv -f "$TMP" "$CTL"
    else
        rm -f "$TMP"
    fi

    # Resume only if output was previously successful
    # and newer than its inputs/control file.
    if [[ "$RESUME" == "1" ]] &&
       [[ -s "$OUTPUT" ]] &&
       [[ -f "$FLAG" ]] &&
       [[ "$OUTPUT" -nt "$PHY" ]] &&
       [[ "$OUTPUT" -nt "$FTREE" ]] &&
       [[ "$OUTPUT" -nt "$CTL" ]]; then

        echo "$MODEL_NAME already completed: $GENE / $TIP"
        return 0
    fi

    rm -f "$OUTPUT" "$FLAG"

    echo "[$(date)] Running $MODEL_NAME: $GENE / $TIP"

    if (
        cd "$RUN_DIR"
        "$CODEML" "$CTL_NAME" > "$LOG_NAME" 2>&1
    ); then

        if [[ -s "$OUTPUT" ]] &&
           grep -q 'lnL(ntime' "$OUTPUT"; then

            touch "$FLAG"
            echo "SUCCESS: $MODEL_NAME / $GENE / $TIP"
            return 0
        fi
    fi

    echo "FAILED: $MODEL_NAME / $GENE / $TIP"
    echo "Log: $LOG"
    return 1
}

NULL_OK=0
ALT_OK=0

# Null: foreground omega fixed to 1
run_model \
    "NULL" \
    "$DIR_NULL" \
    1 \
    1 \
    "${GENE}_${TIP}_BSnull.mlc" \
    "bs_null.ctl" \
    "bs_null.log" && NULL_OK=1

# Alternative: foreground omega estimated
run_model \
    "ModelA" \
    "$DIR_ALT" \
    0 \
    1 \
    "${GENE}_${TIP}_BSalt.mlc" \
    "bs_alt.ctl" \
    "bs_alt.log" && ALT_OK=1

echo "============================================"
echo "Gene: $GENE"
echo "Foreground: $TIP"
echo "Null success: $NULL_OK"
echo "ModelA success: $ALT_OK"
echo "============================================"

if [[ "$NULL_OK" -ne 1 || "$ALT_OK" -ne 1 ]]; then
    exit 1
fi

