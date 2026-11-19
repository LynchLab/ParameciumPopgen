#!/bin/bash
#SBATCH -q grp_mlynch11
#SBATCH --partition=general
#SBATCH -J ModelA_history_i3
#SBATCH -N 1
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH -t 2-00:00:00
#SBATCH -o ModelA_history_%A_%a.out
#SBATCH -e ModelA_history_%A_%a.err
#SBATCH --mail-type=END,FAIL


# ============================================================
# 1. CONFIGURATION
# ============================================================

BASE="/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/additonal_species_identification/dn_ds/select_nodes_foreground_genes"

OUTROOT="$BASE/Model_A_select_foreground_i3"

CODEML="/home/rtelkar/bin/codeml"

SCRIPT="$(readlink -f "${BASH_SOURCE[0]}")"

mkdir -p "$OUTROOT"

MODE="${1:-}"

# ============================================================
# 2. SUBMISSION MODE
# ============================================================

if [[ "$MODE" == "submit" ]]; then

    MANIFEST=$(mktemp "$OUTROOT/manifest_XXXXXXXX.tsv")

    python3 - "$BASE" "$OUTROOT" "$MANIFEST" <<'PY'

import csv
import re
import sys
from pathlib import Path

BASE = Path(sys.argv[1])
OUTROOT = Path(sys.argv[2])
MANIFEST = Path(sys.argv[3])

# Core aurelia representatives, used to identify
# which side of a split continues toward aurelia.
AURELIA_CORE = {
    "biau", "tetr", "prim_A", "prim_B",
    "tria", "pent", "deca", "dode",
    "octa", "quad", "psch", "nova",
    "quin", "tred"
}

GROUPS = [
    ("mult_foki_vs_aurelia", ["mult", "foki"]),
    ("caud_vs_aurelia", ["caud_A", "caud_B", "caud"]),
    ("sexa_vs_aurelia", ["sexa"]),
    ("jennsonn_vs_aurelia", ["jenn", "sonn"])
]


class Node:
    def __init__(self, label, start, end, children=None):
        self.label = label
        self.start = start
        self.end = end
        self.children = children or []
        self.parent = None

        for child in self.children:
            child.parent = self


def parse_newick(text):

    i = 0
    size = len(text)

    def skip():
        nonlocal i

        while i < size and text[i].isspace():
            i += 1

    def read_label():

        nonlocal i

        skip()
        start = i

        while (
            i < size
            and text[i] not in ":,();"
            and not text[i].isspace()
        ):
            i += 1

        end = i
        label = text[start:end]

        skip()

        if i < size and text[i] == ":":
            i += 1

            while i < size and text[i] not in ",();":
                i += 1

        return label, start, end

    def subtree():

        nonlocal i

        skip()

        if i < size and text[i] == "(":

            i += 1

            children = [subtree()]

            while True:

                skip()

                if i < size and text[i] == ",":
                    i += 1
                    children.append(subtree())
                else:
                    break

            skip()

            if i >= size or text[i] != ")":
                raise ValueError("Unbalanced Newick")

            i += 1

            label, start, end = read_label()

            return Node(
                label, start, end, children
            )

        label, start, end = read_label()

        if not label:
            raise ValueError("Missing tip label")

        return Node(label, start, end)

    root = subtree()

    skip()

    if i >= size or text[i] != ";":
        raise ValueError("Missing Newick semicolon")

    return root


def walk(node):

    yield node

    for child in node.children:
        yield from walk(child)


def species_code(label):

    return re.sub(r"^\d+_", "", label)


def descendants(node):

    return {
        species_code(n.label)
        for n in walk(node)
        if not n.children
    }


def tip_names(root):

    return [
        n.label
        for n in walk(root)
        if not n.children
    ]


def validate_phy(path):

    with path.open() as f:

        header = f.readline().split()

        nseq = int(header[0])
        length = int(header[1])

        records = []

        for line in f:

            if not line.strip():
                continue

            fields = line.split()

            if len(fields) < 2:
                raise ValueError("Invalid PHYLIP row")

            records.append((
                fields[0],
                "".join(fields[1:])
            ))

    if nseq < 3 or length % 3:
        raise ValueError("Invalid PHYLIP dimensions")

    if len(records) != nseq:
        raise ValueError("PHYLIP count mismatch")

    if len({x[0] for x in records}) != nseq:
        raise ValueError("Duplicate PHYLIP names")

    if any(len(seq) != length for _, seq in records):
        raise ValueError("PHYLIP sequence length mismatch")

    return {name for name, _ in records}


def find_target(root, group_name, codes):

    nodes = list(walk(root))

    # For caud, the exact paired clade is preferred.
    if group_name.startswith("caud"):
        pair_codes = ["caud_A", "caud_B"]
    else:
        pair_codes = codes

    expected = set(pair_codes)

    # Exact monophyletic clade
    if len(expected) > 1:

        for n in nodes:

            if n.children and descendants(n) == expected:

                return n, "+".join(pair_codes), "clade"

    # Single-species targets/fallbacks
    for code in codes:

        matches = [
            n for n in nodes
            if not n.children
            and species_code(n.label) == code
        ]

        if len(matches) == 1:

            return matches[0], code, "single"

    return None, "", "missing"


def select_foregrounds(root):

    results = []

    for comparison, codes in GROUPS:

        target, members, kind = find_target(
            root, comparison, codes
        )

        if target is None or target.parent is None:
            continue

        parent = target.parent

        sisters = [
            child for child in parent.children
            if child is not target
        ]

        if len(sisters) != 1:
            continue

        sister = sisters[0]

        # Foreground is always the OTHER branch,
        # containing the continuing aurelia lineage.
        if not sister.children:
            continue

        if not sister.label.isdigit():
            continue

        sister_codes = descendants(sister)

        if not sister_codes.intersection(AURELIA_CORE):
            continue

        # The mult/foki split should retain caudatum
        # on the aurelia-facing side.
        if comparison == "mult_foki_vs_aurelia":

            has_caud = bool(
                sister_codes.intersection({
                    "caud_A", "caud_B", "caud"
                })
            )

            if not has_caud:
                continue

        results.append((
            comparison,
            sister,
            members,
            kind,
            ",".join(sorted(sister_codes))
        ))

    return results


rows = []
gene_count = 0

for gene_dir in sorted(BASE.iterdir()):

    if not gene_dir.is_dir():
        continue

    gene = gene_dir.name

    tree_file = gene_dir / f"{gene}_named_tree.newick"
    phy_file = gene_dir / f"{gene}.phy"

    if not tree_file.is_file() or not phy_file.is_file():
        continue

    try:

        src = tree_file.read_text().strip()

        if re.search(r"#\d+", src):
            raise ValueError("Already-labelled input tree")

        root = parse_newick(src)

        tips = tip_names(root)

        if len(tips) != len(set(tips)):
            raise ValueError("Duplicate tree tips")

        if set(tips) != validate_phy(phy_file):
            raise ValueError("PHYLIP/tree taxa mismatch")

        # Ensure selected node IDs are unambiguous.
        internal_labels = [
            n.label for n in walk(root)
            if n.children and n is not root
            and n.label.isdigit()
        ]

        if len(internal_labels) != len(set(internal_labels)):
            raise ValueError("Duplicate internal labels")

        selected = select_foregrounds(root)

        gene_count += 1

        print(f"\n{gene}: {len(selected)} comparisons")

        for comparison, foreground, members, kind, desc in selected:

            # Insert #1 after selected internal node label,
            # preserving the original Newick text.
            labelled = (
                src[:foreground.end]
                + "#1"
                + src[foreground.end:]
            )

            outdir = OUTROOT / gene / comparison

            outdir.mkdir(
                parents=True, exist_ok=True
            )

            labelled_tree = outdir / (
                f"{gene}_{comparison}.nwk"
            )

            content = labelled + "\n"

            if (
                not labelled_tree.exists()
                or labelled_tree.read_text() != content
            ):
                labelled_tree.write_text(content)

            rows.append([
                gene,
                comparison,
                foreground.label,
                members,
                kind,
                desc,
                str(phy_file.resolve()),
                str(tree_file.resolve()),
                str(labelled_tree.resolve())
            ])

            print(
                f"  {comparison}: "
                f"node_{foreground.label} "
                f"({members})"
            )

    except Exception as error:

        print(
            f"SKIP {gene}: {error}",
            file=sys.stderr
        )


fields = [
    "gene",
    "foreground",
    "node",
    "group_members",
    "selection_type",
    "foreground_descendants",
    "alignment",
    "original_tree",
    "labelled_tree"
]

with MANIFEST.open("w", newline="") as f:

    writer = csv.writer(f, delimiter="\t")
    writer.writerow(fields)
    writer.writerows(rows)

# Human-readable copy of latest selections.
selection_csv = OUTROOT / "selected_nodes.tsv"

with selection_csv.open("w", newline="") as f:

    writer = csv.writer(f, delimiter="\t")
    writer.writerow(fields)
    writer.writerows(rows)

print("\n========================================")
print("NODE SELECTION COMPLETE")
print("========================================")
print(f"Genes examined: {gene_count}")
print(f"Foreground comparisons: {len(rows)}")
print(f"Manifest: {MANIFEST}")
print(f"Selection table: {selection_csv}")

PY

    TOTAL=$(( $(wc -l < "$MANIFEST") - 1 ))

    if (( TOTAL == 0 )); then
        echo "ERROR: No valid foreground nodes"
        exit 1
    fi

    echo "Submitting $TOTAL independent gene/node tasks"

    sbatch \
        --array="0-$((TOTAL-1))%12" \
        --export="ALL,MANIFEST=$MANIFEST" \
        "$SCRIPT" worker

    exit 0
fi

# ============================================================
# 3. WORKER MODE
# ============================================================

if [[ "$MODE" == "worker" ]]; then

    module purge
    module load mamba/latest
    source activate pyenv

    PYTHON="$(command -v python3)"

    [[ -x "$CODEML" ]] || {
        echo "ERROR: codeml missing: $CODEML"
        exit 1
    }

    : "${MANIFEST:?Missing manifest}"
    : "${SLURM_ARRAY_TASK_ID:?Missing task ID}"

    # The manifest contains one header row.
    LINE=$((SLURM_ARRAY_TASK_ID + 2))

    ENTRY=$(sed -n "${LINE}p" "$MANIFEST")

    [[ -n "$ENTRY" ]] || {
        echo "ERROR: No entry for task"
        exit 1
    }

    IFS=$'\t' read -r \
        GENE FOREGROUND NODE MEMBERS TYPE DESC \
        ALN_FILE TREE_FILE FTREE <<< "$ENTRY"

    OUT_DIR="$OUTROOT/$GENE/$FOREGROUND"

    RUN_NULL="$OUT_DIR/null"
    RUN_ALT="$OUT_DIR/alt"

    mkdir -p "$RUN_NULL" "$RUN_ALT"

    echo "=========================================="
    echo "Gene: $GENE"
    echo "Foreground: $FOREGROUND"
    echo "Node: $NODE"
    echo "Clade/fallback: $MEMBERS"
    echo "Foreground descendants: $DESC"
    echo "=========================================="

    for f in "$ALN_FILE" "$TREE_FILE" "$FTREE"; do
        [[ -s "$f" ]] || {
            echo "ERROR: Input missing: $f"
            exit 1
        }
    done

    # ========================================================
    # 4. RUN CODEML MODEL
    # ========================================================

    run_model() {

        local MODEL="$1"
        local RUN_DIR="$2"
        local FIX_OMEGA="$3"

        local CTL="$RUN_DIR/${MODEL}.ctl"
        local OUTPUT="${GENE}_${FOREGROUND}_${MODEL}.mlc"

        local LOG="$RUN_DIR/${MODEL}.log"
        local FLAG="$RUN_DIR/success.flag"

        # Generate control content
        local TMP
        TMP=$(mktemp "$RUN_DIR/.ctl.XXXXXX")

        cat > "$TMP" <<EOF
      seqfile = $ALN_FILE
     treefile = $FTREE
      outfile = $OUTPUT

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
        omega = 1

    cleandata = 1
        ncatG = 10
   Small_Diff = .5e-6
        method = 0
EOF

        if [[ ! -f "$CTL" ]] ||
           ! cmp -s "$TMP" "$CTL"; then
            mv -f "$TMP" "$CTL"
        else
            rm -f "$TMP"
        fi

        # Resume only complete, current results
        if [[ "${RESUME:-1}" == "1" ]] &&
           [[ -f "$FLAG" ]] &&
           [[ -s "$RUN_DIR/$OUTPUT" ]] &&
           [[ "$RUN_DIR/$OUTPUT" -nt "$ALN_FILE" ]] &&
           [[ "$RUN_DIR/$OUTPUT" -nt "$TREE_FILE" ]] &&
           [[ "$RUN_DIR/$OUTPUT" -nt "$FTREE" ]] &&
           [[ "$RUN_DIR/$OUTPUT" -nt "$CTL" ]]; then

            echo "SKIP completed $MODEL"
            return 0
        fi

        rm -f "$RUN_DIR/$OUTPUT" "$FLAG"

        echo "[$(date)] Running $MODEL"

        if (
            cd "$RUN_DIR"
            "$CODEML" "${MODEL}.ctl" > "$LOG" 2>&1
        ); then

            if [[ -s "$RUN_DIR/$OUTPUT" ]] &&
               grep -q 'lnL(ntime' "$RUN_DIR/$OUTPUT"; then

                touch "$FLAG"
                echo "SUCCESS: $MODEL"
                return 0
            fi
        fi

        echo "FAILED: $MODEL"
        echo "Check: $LOG"
        return 1
    }

    # ========================================================
    # 5. NULL AND ALTERNATIVE
    # ========================================================

    NULL_OK=0
    ALT_OK=0

    run_model "BSnull" "$RUN_NULL" 1 && NULL_OK=1

    run_model "BSalt" "$RUN_ALT" 0 && ALT_OK=1

    # ========================================================
    # 6. PER-NODE LRT
    # ========================================================

    "$PYTHON" - \
        "$GENE" "$FOREGROUND" "$NODE" \
        "$RUN_NULL/${GENE}_${FOREGROUND}_BSnull.mlc" \
        "$RUN_ALT/${GENE}_${FOREGROUND}_BSalt.mlc" \
        "$NULL_OK" "$ALT_OK" \
        "$OUT_DIR/lrt_result.tsv" <<'PY'

import csv
import re
import sys
import math
from pathlib import Path

gene, foreground, node = sys.argv[1:4]

null_file = Path(sys.argv[4])
alt_file = Path(sys.argv[5])

null_ok = sys.argv[6] == "1"
alt_ok = sys.argv[7] == "1"

outfile = Path(sys.argv[8])

lnl_pattern = re.compile(
    r"lnL\(ntime.*?\):\s*"
    r"([-+]?(?:\d+\.?\d*|\.\d+)"
    r"(?:[Ee][-+]?\d+)?)"
)

def lnL(path):

    if not path.is_file():
        return None

    match = lnl_pattern.search(
        path.read_text(errors="ignore")
    )

    if not match:
        return None

    value = float(match.group(1))
    return value if math.isfinite(value) else None


l0 = lnL(null_file) if null_ok else None
l1 = lnL(alt_file) if alt_ok else None

stat = None
p_mix = None

status = "INCOMPLETE"

if l0 is not None and l1 is not None:

    raw_stat = 2 * (l1 - l0)

    if raw_stat < -0.01:
        status = "CHECK_OPTIMIZATION"
    else:
        stat = max(raw_stat, 0)

        p_mix = 0.5 * math.erfc(
            math.sqrt(stat / 2)
        )

        status = "OK"


def fmt(value):
    return (
        "NA" if value is None
        else f"{value:.8f}"
    )


with outfile.open("w", newline="") as f:

    w = csv.writer(f, delimiter="\t")

    w.writerow([
        "gene",
        "foreground",
        "node",
        "lnL_null",
        "lnL_alt",
        "stat_2deltaLL",
        "p_mixture_half_chi2_df1",
        "sig_5pct",
        "status"
    ])

    w.writerow([
        gene,
        foreground,
        f"node_{node}",
        fmt(l0),
        fmt(l1),
        fmt(stat),
        fmt(p_mix),
        "NA" if p_mix is None else (
            "YES" if p_mix < 0.05 else "NO"
        ),
        status
    ])

print(f"Gene: {gene}")
print(f"Foreground: {foreground}")
print(f"Node: {node}")
print(f"Null lnL: {fmt(l0)}")
print(f"Alt lnL: {fmt(l1)}")
print(f"LRT: {fmt(stat)}")
print(f"P-value: {fmt(p_mix)}")
print(f"Status: {status}")
print(f"Saved: {outfile}")

PY

    if (( NULL_OK != 1 || ALT_OK != 1 )); then
        exit 1
    fi

    exit 0
fi

# ============================================================
# 7. COMBINE RESULTS
# ============================================================

if [[ "$MODE" == "summarize" ]]; then

    python3 - "$OUTROOT" <<'PY'

import csv
import sys
from pathlib import Path

root = Path(sys.argv[1])

files = sorted(
    root.glob("*/*/lrt_result.tsv")
)

rows = []

for path in files:

    with path.open() as f:
        rows.extend(
            csv.DictReader(f, delimiter="\t")
        )

if not rows:
    raise SystemExit("No results found")

out = root / "selected_history_ModelA_LRT.csv"

columns = [
    "gene",
    "foreground",
    "node",
    "lnL_null",
    "lnL_alt",
    "stat_2deltaLL",
    "p_mixture_half_chi2_df1",
    "sig_5pct",
    "status"
]

with out.open("w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=columns
    )

    writer.writeheader()
    writer.writerows(rows)

print(f"Combined comparisons: {len(rows)}")
print(f"Output: {out}")

PY

    exit 0
fi

echo "Usage:"
echo "  bash $SCRIPT submit"
echo "  bash $SCRIPT summarize"

exit 1

