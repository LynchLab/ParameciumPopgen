#!/bin/bash
#SBATCH -q grp_mlynch11
#SBATCH --partition=general
#SBATCH -J Aurelia_BS_i3
#SBATCH -N 1
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH -t 2-00:00:00
#SBATCH -o Aurelia_BS_%A_%a.out
#SBATCH -e Aurelia_BS_%A_%a.err
#SBATCH --mail-type=END,FAIL


BASE="/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/revision/dnds_results_rev"

ROOT="$BASE/select_foreground"

CODEML="/home/rtelkar/bin/codeml"

SELF="$(readlink -f "$0")"

MODE="${1:-}"

mkdir -p "$ROOT/logs"

# ============================================================
# 1. PREPARE MANIFEST OR SUBMIT INDEPENDENT JOBS
# ============================================================

if [[ "$MODE" == "prepare" || "$MODE" == "submit" ]]; then

    MANIFEST="$(mktemp "$ROOT/manifest_XXXXXXXX.tsv")"

    python3 - "$ROOT" "$MANIFEST" <<'PY'

import csv
import sys
import re
from pathlib import Path

root = Path(sys.argv[1])
manifest = Path(sys.argv[2])

rows = []

for d in sorted(root.glob("*/*_vs_aurelia")):

    if not d.is_dir():
        continue

    gene = d.parent.name

    aln = d / f"{gene}.phy"
    tree = d / "foreground.tree"

    if not aln.is_file() or not tree.is_file():

        print(
            f"SKIP missing input: {d}",
            file=sys.stderr
        )
        continue

    txt = tree.read_text().strip()

    # Require exactly one #1 foreground label
    if (
        txt.count("#1") != 1
        or re.search(
            r"#(?:\d+)",
            txt.replace("#1", "")
        )
        or not txt.endswith(";")
    ):

        print(
            f"SKIP invalid foreground tree: {tree}",
            file=sys.stderr
        )
        continue

    # Validate sequential PHYLIP alignment
    try:

        with aln.open() as f:

            header = f.readline().split()

            count, width = map(
                int,
                header[:2]
            )

            names = []

            for line in f:

                if not line.strip():
                    continue

                parts = line.split()

                names.append(parts[0])

                sequence = "".join(parts[1:])

                if len(sequence) != width:

                    raise ValueError(
                        "Unequal sequence length"
                    )

        if (
            count < 3
            or width % 3
            or len(names) != count
            or len(set(names)) != count
        ):

            raise ValueError(
                "Invalid PHYLIP dimensions "
                "or duplicate names"
            )

    except Exception as e:

        print(
            f"SKIP invalid alignment {aln}: {e}",
            file=sys.stderr
        )
        continue

    rows.append((
        gene,
        d.name,
        str(aln.resolve()),
        str(tree.resolve()),
        str(d.resolve())
    ))

# Write manifest
with manifest.open("w", newline="") as f:

    writer = csv.writer(
        f,
        delimiter="\t"
    )

    writer.writerow([
        "gene",
        "foreground",
        "alignment",
        "tree",
        "outdir"
    ])

    writer.writerows(rows)

print(
    f"Prepared manifest {manifest} "
    f"with {len(rows)} independent jobs"
)

for row in rows:

    print(
        f"  {row[0]} / {row[1]}"
    )

PY

    # Preview only
    if [[ "$MODE" == "prepare" ]]; then
        exit 0
    fi

    COUNT=$(( $(wc -l < "$MANIFEST") - 1 ))

    if (( COUNT <= 0 )); then

        echo "ERROR: No eligible comparisons"
        exit 1
    fi

    echo "========================================"
    echo "Submitting branch-site Model A jobs"
    echo "Total independent jobs: $COUNT"
    echo "Maximum concurrent jobs: 12"
    echo "========================================"

    sbatch \
        --array="0-$((COUNT-1))%12" \
        --chdir="$ROOT" \
        --output="$ROOT/logs/BS_%A_%a.out" \
        --error="$ROOT/logs/BS_%A_%a.err" \
        --export="ALL,MANIFEST=$MANIFEST" \
        "$SELF" worker

    exit 0
fi

# ============================================================
# 2. WORKER MODE
# ============================================================

if [[ "$MODE" == "worker" ]]; then

    : "${MANIFEST:?Missing manifest}"
    : "${SLURM_ARRAY_TASK_ID:?Missing task ID}"

    if ! command -v python3 >/dev/null; then

        echo "ERROR: Python unavailable"
        exit 1
    fi

    if [[ ! -x "$CODEML" ]]; then

        echo "ERROR: codeml unavailable: $CODEML"
        exit 1
    fi

    # Skip header: array task 0 corresponds to line 2
    LINE=$((SLURM_ARRAY_TASK_ID + 2))

    ENTRY="$(sed -n "${LINE}p" "$MANIFEST")"

    if [[ -z "$ENTRY" ]]; then

        echo "ERROR: Empty manifest entry"
        exit 1
    fi

    IFS=$'\t' read -r \
        GENE FG ALN TREE OUT <<< "$ENTRY"

    if [[ ! -s "$ALN" || ! -s "$TREE" ]]; then

        echo "ERROR: Input files missing"
        exit 1
    fi

    echo "========================================"
    echo "GENE: $GENE"
    echo "FOREGROUND: $FG"
    echo "ALIGNMENT: $ALN"
    echo "TREE: $TREE"
    echo "OUTPUT: $OUT"
    echo "========================================"

    mkdir -p "$OUT/null" "$OUT/alt"

    # ========================================================
    # 3. RUN ONE MODEL
    # ========================================================

    run_one() {

        local WHICH="$1"
        local FIX="$2"
        local START="$3"

        local DIR="$OUT/$WHICH"

        local CTL="$DIR/codeml.ctl"
        local OUTPUT="$DIR/results.mlc"
        local FLAG="$DIR/success.flag"
        local LOG="$DIR/codeml.log"

        # ----------------------------------------
        # Generate codeml control file
        # ----------------------------------------

        cat > "$CTL" <<EOF
      seqfile = $ALN
     treefile = $TREE
      outfile = results.mlc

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

    fix_omega = $FIX
        omega = $START

    cleandata = 1
       ncatG = 10
   Small_Diff = .5e-6
        method = 0
EOF

        # ----------------------------------------
        # Resume previously completed model
        # ----------------------------------------

        if [[ "${RESUME:-1}" == "1" ]] &&
           [[ -f "$FLAG" ]] &&
           [[ -s "$OUTPUT" ]] &&
           [[ "$OUTPUT" -nt "$ALN" ]] &&
           [[ "$OUTPUT" -nt "$TREE" ]]; then

            echo "Already finished: $WHICH"
            return 0
        fi

        rm -f "$FLAG" "$OUTPUT"

        echo "[$(date)] Running $WHICH"

        # ----------------------------------------
        # Run codeml
        # ----------------------------------------

        if (
            cd "$DIR"
            "$CODEML" codeml.ctl \
                > codeml.log 2>&1
        ) && grep -q 'lnL(ntime' "$OUTPUT"; then

            touch "$FLAG"

            echo "SUCCESS: $WHICH"
            return 0
        fi

        echo "FAILED: $WHICH"
        echo "Check: $LOG" >&2

        return 1
    }

    # ========================================================
    # 4. NULL MODEL
    # ========================================================

    NULL_OK=0

    run_one null 1 1 && NULL_OK=1

    # ========================================================
    # 5. ALTERNATIVE MODEL A
    # ========================================================

    ALT_OK=0

    run_one alt 0 1.5 && ALT_OK=1

    # ========================================================
    # 6. EXTRACT LIKELIHOOD RATIO TEST
    # ========================================================

    python3 - \
        "$GENE" "$FG" "$OUT" \
        "$NULL_OK" "$ALT_OK" <<'PY'

import sys
import csv
import math
import re

from pathlib import Path

gene = sys.argv[1]
fg = sys.argv[2]

out = Path(sys.argv[3])

good0 = sys.argv[4] == "1"
good1 = sys.argv[5] == "1"

pattern = re.compile(
    r"lnL\(ntime[^\n]*?\):\s*"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)"
    r"(?:[Ee][-+]?\d+)?)"
)


def get_ll(path):

    if not path.is_file():
        return None

    matches = pattern.findall(
        path.read_text(errors="ignore")
    )

    if not matches:
        return None

    return float(matches[-1])


ln_null = (
    get_ll(out / "null/results.mlc")
    if good0 else None
)

ln_alt = (
    get_ll(out / "alt/results.mlc")
    if good1 else None
)

stat = None
pval = None

status = "INCOMPLETE"

if ln_null is not None and ln_alt is not None:

    delta = 2 * (ln_alt - ln_null)

    if delta < -0.01:

        status = "CHECK_OPTIMIZATION"

    else:

        stat = max(delta, 0)

        # 50:50 mixture of point mass at zero
        # and chi-square with 1 degree of freedom
        pval = (
            0.5 * math.erfc(
                math.sqrt(stat / 2)
            )
            if stat > 0
            else 1.0
        )

        status = "OK"


def fmt(value):

    return (
        "NA"
        if value is None
        else f"{value:.9g}"
    )


result = out / "lrt_result.tsv"

with result.open("w", newline="") as f:

    writer = csv.writer(
        f,
        delimiter="\t"
    )

    writer.writerow([
        "gene",
        "foreground",
        "lnL_null",
        "lnL_alt",
        "LRT",
        "p_mixture",
        "status"
    ])

    writer.writerow([
        gene,
        fg,
        fmt(ln_null),
        fmt(ln_alt),
        fmt(stat),
        fmt(pval),
        status
    ])

print(
    f"{gene} {fg}: "
    f"{status}, "
    f"LRT={fmt(stat)}, "
    f"p={fmt(pval)}"
)

print(f"Saved: {result}")

PY

    # Return failure if either model failed
    if [[ "$NULL_OK" != "1" || "$ALT_OK" != "1" ]]; then
        exit 1
    fi

    exit 0
fi

# ============================================================
# 7. SUMMARIZE ALL RESULTS
# ============================================================

if [[ "$MODE" == "summarize" ]]; then

    python3 - "$ROOT" <<'PY'

import csv
import sys

from pathlib import Path

root = Path(sys.argv[1])

rows = []

for path in sorted(
    root.glob("*/*_vs_aurelia/lrt_result.tsv")
):

    with path.open() as f:

        rows.extend(
            csv.DictReader(
                f,
                delimiter="\t"
            )
        )

if not rows:
    raise SystemExit("No results found")

columns = [
    "gene",
    "foreground",
    "lnL_null",
    "lnL_alt",
    "LRT",
    "p_mixture",
    "status"
]

output = (
    root / "branch_site_ModelA_LRT_all.csv"
)

with output.open("w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=columns
    )

    writer.writeheader()

    writer.writerows(rows)

print("========================================")
print("BRANCH-SITE MODEL A SUMMARY")
print("========================================")

print(f"Total comparisons: {len(rows)}")
print(f"Output: {output}")

PY

    exit 0
fi

# ============================================================
# 8. USAGE
# ============================================================

echo "Usage:"
echo "  bash $SELF prepare"
echo "  bash $SELF submit"
echo "  bash $SELF summarize"

exit 1

