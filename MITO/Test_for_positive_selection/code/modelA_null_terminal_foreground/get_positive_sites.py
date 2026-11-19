#!/usr/bin/env python3

from pathlib import Path
import re
import csv
import sys

# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------

ROOT = Path(".").resolve()

# Confident BEB positive-selection threshold
THRESHOLD = 0.95

OUT_CSV = ROOT / "BEB_confident_positive_sites.csv"
OUT_SUMMARY = ROOT / "BEB_confident_positive_sites_summary.csv"

# gene foreground list
# This handles both:
#   gene    caud
#   gene    mult_vs_aurelia
TARGET_TEXT = """
ymf67	caud
cox1	caud
cox1	burs
ymf76	sexa
nadh5	tetr
rpL2	dode
ymf76	caud
rpL2	tred
ymf66	deca
ymf66	calk
rpS19	jenn
ymf68	foki
ymf84	foki
nadh5	caud
nadh5	burs
ymf76	foki
yejR	burs
ymf78	caud
"""

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

site_re = re.compile(
    r"^\s*(\d+)\s+([A-Za-z\*\-?])\s+([0-9]*\.?[0-9]+)(\*{0,2})"
)

def parse_targets(text):
    """
    Parse whitespace-delimited gene/foreground pairs.
    """
    toks = text.split()
    if len(toks) % 2 != 0:
        raise ValueError(f"Odd number of tokens in target list: {len(toks)}")

    pairs = []
    for i in range(0, len(toks), 2):
        pairs.append((toks[i], toks[i + 1]))

    # remove duplicates but preserve order
    seen = set()
    out = []
    for gene, fg in pairs:
        key = (gene, fg)
        if key not in seen:
            seen.add(key)
            out.append(key)
    return out


def foreground_aliases(fg):
    """
    Support both new species folders and older contrast folders.
    Example:
      caud -> caud, caud_vs_aurelia
      mult_vs_aurelia -> mult_vs_aurelia, mult
    """
    aliases = [fg]

    if fg.endswith("_vs_aurelia"):
        aliases.append(fg.replace("_vs_aurelia", ""))
    else:
        aliases.append(f"{fg}_vs_aurelia")

    # unique
    out = []
    for a in aliases:
        if a not in out:
            out.append(a)
    return out


def find_alt_mlc_files(gene, fg):
    """
    Look for .mlc files in both folder structures:

    New:
      gene/ModelA/foreground/*.mlc

    Old:
      gene/contrast/alt/*.mlc
    """
    gdir = ROOT / gene
    if not gdir.is_dir():
        return []

    aliases = foreground_aliases(fg)
    files = []

    # Direct candidate paths
    for a in aliases:
        candidate_dirs = [
            gdir / "ModelA" / a,
            gdir / a / "alt",
            gdir / a / "ModelA",
        ]

        for d in candidate_dirs:
            if d.is_dir():
                files.extend(sorted(d.glob("*.mlc")))

    # Fallback recursive search
    if not files:
        for p in sorted(gdir.rglob("*.mlc")):
            parts = set(p.parts)

            # skip null files
            low_path = str(p).lower()
            if "null" in low_path or "bsnull" in low_path:
                continue

            # require ModelA/ALT-like file/path
            if not (
                "modela" in low_path
                or "/alt/" in low_path
                or "bsalt" in low_path
            ):
                continue

            if any(a in parts for a in aliases):
                files.append(p)

    # remove duplicates
    unique = []
    seen = set()
    for f in files:
        if f not in seen:
            seen.add(f)
            unique.append(f)

    return unique


def extract_beb_sites(mlc_file):
    """
    Extract sites from BEB section only.
    Returns all BEB sites from the section.
    """
    txt = mlc_file.read_text(errors="ignore")

    beb_match = re.search(r"Bayes Empirical Bayes.*", txt, flags=re.I)
    if not beb_match:
        return []

    sub = txt[beb_match.start():]

    pos_match = re.search(
        r"Positive sites for foreground lineages\s+Prob\(w>1\)\s*:",
        sub,
        flags=re.I
    )

    if not pos_match:
        return []

    block = sub[pos_match.end():]

    sites = []
    for line in block.splitlines():
        line_strip = line.strip()

        # stop when we clearly leave the site block
        if line_strip.startswith("The grid") or line_strip.startswith("Parameters"):
            break
        if line_strip.startswith("Naive Empirical Bayes"):
            break
        if line_strip.startswith("Bayes Empirical Bayes") and sites:
            break

        m = site_re.match(line)
        if not m:
            continue

        site, aa, prob, stars = m.groups()
        prob = float(prob)

        if prob >= 0.99:
            confidence = "PP>=0.99"
            star_call = "**"
        elif prob >= 0.95:
            confidence = "PP>=0.95"
            star_call = "*"
        else:
            confidence = "below_0.95"
            star_call = stars

        sites.append({
            "site": int(site),
            "aa": aa,
            "prob": prob,
            "stars": stars if stars else star_call,
            "confidence": confidence,
        })

    return sites


# ------------------------------------------------------------
# Main
# ------------------------------------------------------------

targets = parse_targets(TARGET_TEXT)

site_rows = []
summary_rows = []

for gene, fg in targets:
    mlc_files = find_alt_mlc_files(gene, fg)

    if not mlc_files:
        summary_rows.append({
            "gene": gene,
            "foreground": fg,
            "mlc_file": "",
            "n_BEB_sites_total": 0,
            "n_confident_sites_PP_ge_0.95": 0,
            "status": "NO_MLC_FOUND"
        })
        continue

    # usually there should be one; if multiple, parse all
    any_beb = False
    n_total = 0
    n_conf = 0

    for mlc in mlc_files:
        sites = extract_beb_sites(mlc)

        if sites:
            any_beb = True

        n_total += len(sites)

        for s in sites:
            if s["prob"] >= THRESHOLD:
                n_conf += 1

                site_rows.append({
                    "gene": gene,
                    "foreground": fg,
                    "site": s["site"],
                    "aa": s["aa"],
                    "BEB_PP_w_gt_1": f"{s['prob']:.6f}",
                    "stars": s["stars"],
                    "confidence": s["confidence"],
                    "mlc_file": str(mlc)
                })

        summary_rows.append({
            "gene": gene,
            "foreground": fg,
            "mlc_file": str(mlc),
            "n_BEB_sites_total": len(sites),
            "n_confident_sites_PP_ge_0.95": sum(1 for s in sites if s["prob"] >= THRESHOLD),
            "status": "OK" if sites else "NO_BEB_SITES_FOUND"
        })

    if not any_beb:
        print(f"WARNING: no BEB sites found for {gene} {fg}")


# Write confident site CSV
with OUT_CSV.open("w", newline="") as f:
    fieldnames = [
        "gene",
        "foreground",
        "site",
        "aa",
        "BEB_PP_w_gt_1",
        "stars",
        "confidence",
        "mlc_file"
    ]
    w = csv.DictWriter(f, fieldnames=fieldnames)
    w.writeheader()
    w.writerows(site_rows)

# Write summary CSV
with OUT_SUMMARY.open("w", newline="") as f:
    fieldnames = [
        "gene",
        "foreground",
        "mlc_file",
        "n_BEB_sites_total",
        "n_confident_sites_PP_ge_0.95",
        "status"
    ]
    w = csv.DictWriter(f, fieldnames=fieldnames)
    w.writeheader()
    w.writerows(summary_rows)

print(f"Saved confident BEB sites: {OUT_CSV}")
print(f"Saved summary: {OUT_SUMMARY}")
print(f"Total target pairs: {len(targets)}")
print(f"Total confident BEB sites PP >= {THRESHOLD}: {len(site_rows)}")
