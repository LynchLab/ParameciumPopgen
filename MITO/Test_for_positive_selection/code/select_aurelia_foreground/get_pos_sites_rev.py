
#!/usr/bin/env python3
"""Extract confident BEB sites for significant select_foreground branch-site tests."""

from pathlib import Path
import csv
import re

# ============================================================
# SETTINGS
# ============================================================

ROOT = Path(__file__).resolve().parent

LRT_FILE = ROOT / "select_foreground_lrt_results.csv"

THRESHOLD = 0.95
ALPHA = 0.05

OUT_SITES = ROOT / "BEB_confident_positive_sites.csv"
OUT_GROUPED = ROOT / "BEB_sites_grouped.csv"
OUT_SUMMARY = ROOT / "BEB_confident_positive_sites_summary.csv"

# ============================================================
# REGEX
# ============================================================

SITE_RE = re.compile(
    r"^\s*(\d+)\s+([A-Za-z*?\-])\s+"
    r"(\d+(?:\.\d+)?)(\*{0,2})(?=\s|$)"
)

HEADER_RE = re.compile(
    r"Positive\s+sites\s+for\s+foreground\s+lineages\s+"
    r"Prob\s*\(\s*(?:w|ω)\s*>\s*1\s*\)\s*:",
    re.I,
)

END_RE = re.compile(
    r"^(?:The grid|Parameters|Naive Empirical Bayes|"
    r"Bayes Empirical Bayes|Time used|Detailed output|"
    r"List of extant)",
    re.I,
)

# ============================================================
# READ SIGNIFICANT LRT TARGETS
# ============================================================

def read_targets():

    if not LRT_FILE.is_file():
        raise FileNotFoundError(
            f"Missing LRT input: {LRT_FILE}"
        )

    with LRT_FILE.open(newline="") as fh:

        reader = csv.DictReader(fh)

        required = {"gene", "foreground", "adjp"}

        if not required.issubset(reader.fieldnames or []):
            raise ValueError(
                "LRT CSV must have gene, foreground, adjp columns"
            )

        targets = {}

        for row in reader:

            try:
                adjp = float(row["adjp"])
            except (ValueError, TypeError):
                continue

            # Keep only Holm-adjusted significant tests
            if not (0 <= adjp < ALPHA):
                continue

            gene = row["gene"].strip()
            fg = row["foreground"].strip()

            key = (gene, fg)

            if key in targets:
                raise ValueError(
                    f"Duplicate significant LRT row: {gene}/{fg}"
                )

            targets[key] = row

    return targets


# ============================================================
# FIND ALTERNATIVE MODEL MLC FILES
#
# New directory structure:
#
# select_foreground/
#   atp9/
#     caud_vs_aurelia/
#       alt/
#         results.mlc
#       null/
#         results.mlc
#
# Also handles trailing carriage returns (^M)
# ============================================================

def candidate_mlc_files(gene, fg):

    gene_dir = ROOT / gene

    if not gene_dir.is_dir():
        return []

    found = []

    for d in gene_dir.iterdir():

        if not d.is_dir():
            continue

        # Normalize ^M when matching foreground
        if d.name.strip() != fg:
            continue

        mlc = d / "alt" / "results.mlc"

        if mlc.is_file() and mlc.stat().st_size > 0:
            found.append(mlc)

    # Prefer directory without ^M
    return sorted(
        found,
        key=lambda p: (
            p.parent.parent.name != fg,
            str(p)
        )
    )


# ============================================================
# EXTRACT BEB SITES FROM RESULTS.MLC
# ============================================================

def extract_beb(mlc):

    text = mlc.read_text(errors="replace")

    beb = re.search(
        r"Bayes\s+Empirical\s+Bayes",
        text,
        re.I
    )

    if not beb:
        return [], "NO_BEB_SECTION"

    header = HEADER_RE.search(
        text,
        beb.end()
    )

    if not header:
        return [], "NO_POSITIVE_SITE_TABLE"

    sites = []
    started = False

    for line in text[header.end():].splitlines():

        stripped = line.strip()

        if END_RE.match(stripped):
            break

        match = SITE_RE.match(line)

        if match:

            started = True

            pos, aa, prob, stars = match.groups()

            sites.append((
                int(pos),
                aa,
                float(prob),
                stars
            ))

        elif (
            started
            and stripped
            and not stripped.startswith(("(", "#"))
        ):
            # Avoid reading unrelated sections
            break

    if sites:
        return sites, "OK"

    return [], "NO_BEB_SITES_FOUND"


# ============================================================
# WRITE CSV
# ============================================================

def write_csv(path, fields, rows):

    with path.open("w", newline="") as fh:

        writer = csv.DictWriter(
            fh,
            fieldnames=fields
        )

        writer.writeheader()
        writer.writerows(rows)


# ============================================================
# MAIN
# ============================================================

def main():

    targets = read_targets()

    sites_out = []
    grouped_out = []
    summary_out = []

    for (gene, fg), lrt_row in sorted(targets.items()):

        candidates = candidate_mlc_files(
            gene,
            fg
        )

        # ----------------------------------------------------
        # MISSING MLC
        # ----------------------------------------------------

        if not candidates:

            summary_out.append({
                "gene": gene,
                "foreground": fg,
                "LRT": lrt_row.get("LRT", ""),
                "p": lrt_row.get("p", ""),
                "adjp": lrt_row["adjp"],
                "mlc_file": "",
                "n_BEB_sites_total": 0,
                "n_confident_sites_PP_ge_0_95": 0,
                "status": "NO_MLC_FOUND"
            })

            print(
                f"WARNING: {gene}/{fg}: "
                "no alt/results.mlc"
            )

            continue

        # ----------------------------------------------------
        # EXTRACT BEB
        # ----------------------------------------------------

        mlc = candidates[0]

        all_sites, status = extract_beb(mlc)

        # ----------------------------------------------------
        # CHECK DUPLICATE ^M DIRECTORIES
        # ----------------------------------------------------

        if len(candidates) > 1:

            for other in candidates[1:]:

                other_sites, other_status = extract_beb(other)

                if (other_sites, other_status) != (
                    all_sites,
                    status
                ):

                    status = "CONFLICTING_DUPLICATE_MLC"

                    print(
                        f"WARNING: conflicting duplicate MLC "
                        f"for {gene}/{fg}: "
                        f"{mlc} vs {other}"
                    )

                    break

        # ----------------------------------------------------
        # FILTER CONFIDENT BEB SITES
        # ----------------------------------------------------

        confident = [
            s for s in all_sites
            if s[2] >= THRESHOLD
        ]

        if status == "OK" and not confident:
            status = "NO_CONFIDENT_BEB_SITES"

        # Do not accept conflicting duplicate results
        if status == "CONFLICTING_DUPLICATE_MLC":
            confident = []

        # ----------------------------------------------------
        # INDIVIDUAL SITE RESULTS
        # ----------------------------------------------------

        for pos, aa, pp, stars in confident:

            sites_out.append({
                "gene": gene,
                "foreground": fg,
                "site": pos,
                "aa": aa,
                "BEB_PP_w_gt_1": pp,
                "stars": stars,
                "confidence": (
                    "PP>=0.99"
                    if pp >= 0.99
                    else "PP>=0.95"
                ),
                "LRT": lrt_row.get("LRT", ""),
                "p": lrt_row.get("p", ""),
                "adjp": lrt_row["adjp"],
                "mlc_file": str(mlc)
            })

        # ----------------------------------------------------
        # GROUPED BEB SITES
        # ----------------------------------------------------

        if confident:

            grouped_out.append({
                "gene": gene,
                "foreground": fg,
                "Sites Under selection": ", ".join(
                    f"{pos} {aa} {pp:.3f}{stars}"
                    for pos, aa, pp, stars in confident
                ),
                "n_sites": len(confident)
            })

        # ----------------------------------------------------
        # SUMMARY
        # ----------------------------------------------------

        summary_out.append({
            "gene": gene,
            "foreground": fg,
            "LRT": lrt_row.get("LRT", ""),
            "p": lrt_row.get("p", ""),
            "adjp": lrt_row["adjp"],
            "mlc_file": str(mlc),
            "n_BEB_sites_total": len(all_sites),
            "n_confident_sites_PP_ge_0_95": len(confident),
            "status": status
        })

        print(
            f"{gene}/{fg}: "
            f"{len(confident)} confident sites "
            f"[{status}]"
        )

    # ========================================================
    # WRITE INDIVIDUAL SITES
    # ========================================================

    write_csv(
        OUT_SITES,
        [
            "gene",
            "foreground",
            "site",
            "aa",
            "BEB_PP_w_gt_1",
            "stars",
            "confidence",
            "LRT",
            "p",
            "adjp",
            "mlc_file"
        ],
        sites_out
    )

    # ========================================================
    # WRITE GROUPED SITES
    # ========================================================

    write_csv(
        OUT_GROUPED,
        [
            "gene",
            "foreground",
            "Sites Under selection",
            "n_sites"
        ],
        grouped_out
    )

    # ========================================================
    # WRITE SUMMARY
    # ========================================================

    write_csv(
        OUT_SUMMARY,
        [
            "gene",
            "foreground",
            "LRT",
            "p",
            "adjp",
            "mlc_file",
            "n_BEB_sites_total",
            "n_confident_sites_PP_ge_0_95",
            "status"
        ],
        summary_out
    )

    # ========================================================
    # FINAL SUMMARY
    # ========================================================

    print("\n" + "=" * 65)
    print("FINAL SUMMARY")
    print("=" * 65)

    print(
        f"Significant LRT combinations: {len(targets)}"
    )

    print(
        f"Combinations with confident BEB sites: "
        f"{len(grouped_out)}"
    )

    print(
        f"Confident BEB sites: {len(sites_out)}"
    )

    print("\nOutputs:")

    print(OUT_SITES)
    print(OUT_GROUPED)
    print(OUT_SUMMARY)


if __name__ == "__main__":
    main()

