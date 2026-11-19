
#!/usr/bin/env python3

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# ============================================================
# 1. DIRECTORIES
# ============================================================

BASE = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/dn_ds/"
    "revision/dnds_results_rev/ancestral"
)

MAPFILE = BASE / (
    "closest_internal_node_mito_all_icode3_for_pairwise.csv"
)

RST_CANDIDATES = ("rst", "rst1")

OUTNAME = "closest_node_codonprob_by_site.csv"

# ============================================================
# 2. REGULAR EXPRESSIONS
# ============================================================

RE_NODES_RANGE = re.compile(
    r"Nodes\s+(\d+)\s+to\s+(\d+)\s+are\s+ancestral",
    re.IGNORECASE
)

RE_SECTION_HDR = re.compile(
    r"Prob of best state at each node,\s*listed by site",
    re.IGNORECASE
)

RE_NEXT_SECTION = re.compile(
    r"^\s*\(\s*\d+\s*\)",
    re.MULTILINE
)

RE_SITE_START = re.compile(
    r"^\s*(\d+)\s+(\d+)\b"
)

RE_CODON_PROB = re.compile(
    r"([ACGT\-]{3})\s+[A-Z*]\s+"
    r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)"
    r"(?:[eE][-+]?\d+)?)"
)

# ============================================================
# 3. CONVERT NODE IDS
# ============================================================

def parse_node_id(value: str) -> Optional[int]:
    """
    Accept:
        node_38
        38
        38.0

    Return integer node ID.
    """

    if value is None:
        return None

    value = str(value).strip()

    if not value:
        return None

    if value.lower().startswith("node_"):
        value = value[5:]

    try:
        number = float(value)

        if not number.is_integer():
            return None

        return int(number)

    except ValueError:
        return None


# ============================================================
# 4. LOAD SPECIES -> CLOSEST ANCESTRAL NODE MAPPING
# ============================================================

def load_map(
    path: Path
) -> Dict[str, List[Tuple[str, int]]]:

    if not path.exists():
        raise FileNotFoundError(
            f"Mapping CSV not found: {path}"
        )

    by_gene = {}

    invalid = 0
    total = 0

    with path.open(newline="") as f:

        reader = csv.DictReader(f)

        required = {
            "gene",
            "species",
            "internal_node"
        }

        if not required.issubset(reader.fieldnames or []):
            raise ValueError(
                "Mapping CSV must contain: "
                "gene,species,internal_node"
            )

        for row in reader:

            total += 1

            gene = (row.get("gene") or "").strip()
            species = (row.get("species") or "").strip()
            node_raw = (row.get("internal_node") or "").strip()

            if not gene or not species:
                invalid += 1
                continue

            node = parse_node_id(node_raw)

            if node is None:
                print(
                    f"WARNING: Invalid node: "
                    f"{gene} / {species} / {node_raw}",
                    file=sys.stderr
                )
                invalid += 1
                continue

            by_gene.setdefault(gene, []).append(
                (species, node)
            )

    print("========================================")
    print("MAPPING SUMMARY")
    print("========================================")
    print(f"Input rows: {total}")
    print(f"Valid genes: {len(by_gene)}")
    print(
        "Valid species/node mappings:",
        sum(len(v) for v in by_gene.values())
    )
    print(f"Invalid rows: {invalid}")

    if not by_gene:
        raise RuntimeError(
            "No valid mappings found in CSV"
        )

    return by_gene


# ============================================================
# 5. FIND RST FILE
# ============================================================

def find_rst(gdir: Path) -> Optional[Path]:

    for filename in RST_CANDIDATES:

        path = gdir / filename

        if path.is_file() and path.stat().st_size > 0:
            return path

    for path in sorted(gdir.iterdir()):

        if (
            path.is_file()
            and path.name.lower().startswith("rst")
            and path.stat().st_size > 0
        ):
            return path

    return None


# ============================================================
# 6. EXTRACT ANCESTRAL NODE RANGE
# ============================================================

def parse_nodes_range(txt: str) -> Tuple[int, int]:

    match = RE_NODES_RANGE.search(txt)

    if not match:
        raise RuntimeError(
            "Could not find: "
            "'Nodes X to Y are ancestral'"
        )

    first_node = int(match.group(1))
    last_node = int(match.group(2))

    if last_node < first_node:
        raise RuntimeError(
            f"Invalid node range: "
            f"{first_node}-{last_node}"
        )

    return first_node, last_node


# ============================================================
# 7. EXTRACT PER-SITE PROBABILITY SECTION
# ============================================================

def slice_prob_section(txt: str) -> str:

    match = RE_SECTION_HDR.search(txt)

    if not match:
        raise RuntimeError(
            "Missing 'Prob of best state at each node' "
            "section"
        )

    start = match.end()

    next_match = RE_NEXT_SECTION.search(
        txt,
        pos=start
    )

    end = (
        next_match.start()
        if next_match
        else len(txt)
    )

    return txt[start:end]


# ============================================================
# 8. PARSE RST
# ============================================================

def parse_rst(
    rst_path: Path
) -> Tuple[
    int,
    int,
    Dict[int, List[Tuple[str, float]]]
]:

    txt = rst_path.read_text(
        encoding="utf-8",
        errors="ignore"
    )

    first_node, last_node = parse_nodes_range(txt)

    n_nodes = last_node - first_node + 1

    section = slice_prob_section(txt)

    lines = section.splitlines()

    site_map = {}

    i = 0

    while i < len(lines):

        line = lines[i]

        match = RE_SITE_START.match(line)

        if not match:
            i += 1
            continue

        site_num = int(match.group(1))

        chunk = line.strip()

        j = i + 1

        while j < len(lines):

            if (
                RE_SITE_START.match(lines[j])
                or RE_NEXT_SECTION.match(lines[j])
            ):
                break

            chunk += " " + lines[j].strip()

            j += 1

        # Extract codon/probability for all ancestral nodes
        blocks = RE_CODON_PROB.findall(chunk)

        values = []

        for codon, prob_string in blocks[:n_nodes]:

            values.append((
                codon,
                float(prob_string)
            ))

        # Pad missing node values
        while len(values) < n_nodes:
            values.append(("", float("nan")))

        site_map[site_num] = values

        i = j

    if not site_map:
        raise RuntimeError(
            "No ancestral site probabilities parsed"
        )

    return first_node, last_node, site_map


# ============================================================
# 9. MAIN ANALYSIS
# ============================================================

def main():

    mappings = load_map(MAPFILE)

    written = 0
    skipped = 0

    for gene, species_nodes in sorted(mappings.items()):

        print("\n========================================")
        print(f"GENE: {gene}")
        print("========================================")

        gene_dir = BASE / gene

        if not gene_dir.is_dir():

            print(
                f"SKIP: Gene directory missing: {gene_dir}",
                file=sys.stderr
            )

            skipped += 1
            continue

        rst_file = find_rst(gene_dir)

        if rst_file is None:

            print(
                f"SKIP: No rst/rst1 for {gene}",
                file=sys.stderr
            )

            skipped += 1
            continue

        try:

            first_node, last_node, site_map = parse_rst(
                rst_file
            )

        except Exception as error:

            print(
                f"SKIP: Cannot parse {gene}: {error}",
                file=sys.stderr
            )

            skipped += 1
            continue

        print(f"RST file: {rst_file.name}")
        print(
            f"Ancestral node range: "
            f"{first_node}-{last_node}"
        )

        # ----------------------------------------------------
        # Select species whose node exists in this RST
        # ----------------------------------------------------

        valid_pairs = []

        for species, node in species_nodes:

            if first_node <= node <= last_node:

                valid_pairs.append(
                    (species, node)
                )

            else:

                print(
                    f"WARNING: {gene} / {species} "
                    f"node_{node} outside range "
                    f"{first_node}-{last_node}"
                )

        if not valid_pairs:

            print(
                f"SKIP: No valid species/node mappings "
                f"for {gene}"
            )

            skipped += 1
            continue

        # ----------------------------------------------------
        # Create output header
        # ----------------------------------------------------

        header = ["site"]

        for species, node in valid_pairs:

            header.append(
                f"{species}-{node} Node"
            )

        # ----------------------------------------------------
        # Write all sites
        # ----------------------------------------------------

        out_csv = gene_dir / OUTNAME

        with out_csv.open("w", newline="") as f:

            writer = csv.writer(f)

            writer.writerow(header)

            for site in sorted(site_map):

                node_values = site_map[site]

                row = [site]

                for species, node in valid_pairs:

                    idx = node - first_node

                    if 0 <= idx < len(node_values):

                        codon, prob = node_values[idx]

                        if codon and prob == prob:
                            row.append(
                                f"{codon} {prob:.6f}"
                            )
                        else:
                            row.append("")

                    else:

                        row.append("")

                writer.writerow(row)

        written += 1

        print(
            f"SUCCESS: {gene} | "
            f"sites={len(site_map)} | "
            f"species={len(valid_pairs)}"
        )

        print(f"Output: {out_csv}")

    # ========================================================
    # 10. FINAL SUMMARY
    # ========================================================

    print("\n========================================")
    print("ANALYSIS COMPLETE")
    print("========================================")

    print(f"Genes with output: {written}")
    print(f"Genes skipped: {skipped}")

    print(f"Output filename: {OUTNAME}")

    if written == 0:
        sys.exit(
            "ERROR: No output files were generated"
        )


if __name__ == "__main__":
    main()

