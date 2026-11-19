
#!/usr/bin/env python3

import re
import csv
from pathlib import Path

# ============================================================
# SETTINGS
# ============================================================

ROOT = Path(__file__).resolve().parent

OUT = ROOT / "select_foreground_lnL_by_gene.csv"

# ============================================================
# REGEX
# ============================================================

# codeml.log:
# lnL = -1156.180850
RX_LOG_FINAL = re.compile(
    r"^\s*lnL\s*=\s*"
    r"([-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?)\s*$",
    re.MULTILINE
)

# results.mlc:
# lnL(ntime: 53 np: 58): -1156.180850
RX_MLC = re.compile(
    r"lnL\s*\([^)]*\)\s*:\s*"
    r"([-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?)"
)

# ============================================================
# EXTRACT lnL
# ============================================================

def extract_lnl(path):

    if not path.is_file():
        return None

    if path.stat().st_size == 0:
        return None

    text = path.read_text(errors="ignore")

    hits = RX_LOG_FINAL.findall(text)

    if hits:
        return float(hits[-1])

    hits = RX_MLC.findall(text)

    if hits:
        return float(hits[-1])

    return None


# ============================================================
# FIND lnL IN ALT / NULL
# ============================================================

def find_lnl(run_dir):

    candidates = [
        run_dir / "codeml.log",
        run_dir / "results.mlc"
    ]

    for path in candidates:

        val = extract_lnl(path)

        if val is not None:
            return val, str(path)

    return None, ""


# ============================================================
# FIND ALL FOREGROUND COMPARISONS
# ============================================================

def get_foreground_directories(gene_dir):

    foregrounds = {}

    for directory in gene_dir.iterdir():

        if not directory.is_dir():
            continue

        # Remove trailing carriage returns (^M)
        fg = directory.name.strip()

        # Only directories containing model runs
        if not (
            (directory / "alt").is_dir()
            or (directory / "null").is_dir()
        ):
            continue

        foregrounds.setdefault(fg, []).append(directory)

    return foregrounds


# ============================================================
# MAIN
# ============================================================

rows = []
conflicts = []

for gene_dir in sorted(ROOT.iterdir()):

    if not gene_dir.is_dir():
        continue

    gene = gene_dir.name

    foreground_dirs = get_foreground_directories(
        gene_dir
    )

    if not foreground_dirs:
        continue

    print(f"\nProcessing gene: {gene}")

    for foreground in sorted(foreground_dirs):

        directories = foreground_dirs[foreground]

        candidates = []

        for fg_dir in directories:

            alt_lnl, alt_source = find_lnl(
                fg_dir / "alt"
            )

            null_lnl, null_source = find_lnl(
                fg_dir / "null"
            )

            candidates.append({
                "directory": fg_dir,
                "alt_lnl": alt_lnl,
                "null_lnl": null_lnl,
                "alt_source": alt_source,
                "null_source": null_source
            })

        # Prefer complete lnL pairs.
        # Prefer directory without ^M if equally complete.
        candidates.sort(
            key=lambda x: (
                -sum(
                    v is not None
                    for v in [
                        x["alt_lnl"],
                        x["null_lnl"]
                    ]
                ),
                x["directory"].name != foreground,
                str(x["directory"])
            )
        )

        best = candidates[0]

        alt_lnl = best["alt_lnl"]
        null_lnl = best["null_lnl"]

        # Check for disagreement across duplicate folders
        for other in candidates[1:]:

            if (
                alt_lnl is not None
                and other["alt_lnl"] is not None
                and abs(alt_lnl - other["alt_lnl"]) > 1e-5
            ):
                conflicts.append(
                    (gene, foreground, "alt",
                     str(best["directory"]),
                     str(other["directory"]))
                )

            if (
                null_lnl is not None
                and other["null_lnl"] is not None
                and abs(null_lnl - other["null_lnl"]) > 1e-5
            ):
                conflicts.append(
                    (gene, foreground, "null",
                     str(best["directory"]),
                     str(other["directory"]))
                )

        rows.append({
            "gene": gene,
            "foreground": foreground,
            "ModelA_lnL": (
                "" if alt_lnl is None else alt_lnl
            ),
            "null_lnL": (
                "" if null_lnl is None else null_lnl
            ),
            "ModelA_source": best["alt_source"],
            "null_source": best["null_source"],
        })

        print(
            f"  {foreground}: "
            f"alt={alt_lnl}, null={null_lnl}"
        )


# ============================================================
# WRITE OUTPUT
# ============================================================

fields = [
    "gene",
    "foreground",
    "ModelA_lnL",
    "null_lnL",
    "ModelA_source",
    "null_source"
]

with OUT.open("w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields
    )

    writer.writeheader()
    writer.writerows(rows)


# ============================================================
# SUMMARY
# ============================================================

missing = [
    r for r in rows
    if r["ModelA_lnL"] == ""
    or r["null_lnL"] == ""
]

print("\n" + "=" * 65)
print("FINAL SUMMARY")
print("=" * 65)

print(f"Genes processed: {len(set(r['gene'] for r in rows))}")
print(f"Total gene-foreground combinations: {len(rows)}")
print(f"Complete lnL pairs: {len(rows) - len(missing)}")
print(f"Missing lnL pairs: {len(missing)}")
print(f"Duplicate-folder conflicts: {len(conflicts)}")

if missing:

    print("\nMissing lnL values:")

    for r in missing[:30]:

        print(
            r["gene"],
            r["foreground"],
            "alt=", r["ModelA_lnL"],
            "null=", r["null_lnL"]
        )

if conflicts:

    print("\nWARNING: Conflicting duplicate-folder results:")

    for c in conflicts:
        print(*c, sep="\t")

print(f"\nSaved: {OUT}")

