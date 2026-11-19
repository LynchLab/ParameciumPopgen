
#!/usr/bin/env python3

from pathlib import Path
from collections import Counter, defaultdict
import csv
import sys

ROOT = Path(__file__).resolve().parent

MAPPING = ROOT / "BEB_to_protein_position_map.tsv"

OUTPUT_SITES = ROOT / "selected_sites_deeptmhmm_topology.tsv"
OUTPUT_COUNTS = ROOT / "selected_sites_topology_counts.tsv"
OUTPUT_ERRORS = ROOT / "deeptmhmm_mapping_errors.tsv"

TOPOLOGY_LABELS = {
    "M": "Transmembrane",
    "I": "Inside",
    "O": "Outside",
    "S": "Signal_peptide",
    "P": "Periplasmic",
}

# ============================================================
# READ FASTA
# ============================================================

def read_fasta(path):

    records = {}
    name = None
    sequence = []

    for line in path.read_text().splitlines():

        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):

            if name is not None:
                if name in records:
                    raise ValueError(
                        f"Duplicate FASTA header: {name}"
                    )
                records[name] = "".join(sequence)

            name = line[1:].split()[0]
            sequence = []

        else:
            if name is None:
                raise ValueError("Sequence before FASTA header")
            sequence.append(line)

    if name is not None:
        if name in records:
            raise ValueError(
                f"Duplicate FASTA header: {name}"
            )
        records[name] = "".join(sequence)

    return records


# ============================================================
# READ DEEPTMHMM 3-LINE OUTPUT
# ============================================================

def read_topologies(path):

    lines = [
        line.strip()
        for line in path.read_text().splitlines()
        if line.strip()
    ]

    if len(lines) % 3 != 0:
        raise ValueError(
            "DeepTMHMM output is not a valid 3-line format"
        )

    records = {}

    for i in range(0, len(lines), 3):

        header = lines[i]

        if not header.startswith(">"):
            raise ValueError(
                f"Expected header at line {i + 1}"
            )

        name = header[1:].split()[0]

        sequence = lines[i + 1]
        topology = lines[i + 2]

        if len(sequence) != len(topology):
            raise ValueError(
                f"{name}: topology length does not "
                "match protein length"
            )

        if name in records:
            raise ValueError(
                f"Duplicate DeepTMHMM sequence: {name}"
            )

        records[name] = {
            "sequence": sequence,
            "topology": topology
        }

    return records


# ============================================================
# WRITE TSV
# ============================================================

def write_tsv(path, rows, columns):

    with path.open("w", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=columns,
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(rows)


# ============================================================
# MAIN
# ============================================================

def main():

    if not MAPPING.is_file():
        raise FileNotFoundError(MAPPING)

    with MAPPING.open(newline="") as f:
        mapping_rows = list(
            csv.DictReader(f, delimiter="\t")
        )

    print("=" * 65)
    print("DEEPTMHMM SELECTED SITE TOPOLOGY ANALYSIS")
    print("=" * 65)
    print(f"Mapping rows: {len(mapping_rows)}")

    # Group rows by exact FASTA path.
    grouped = defaultdict(list)

    for row in mapping_rows:
        grouped[row["fasta_file"]].append(row)

    results = []
    errors = []

    for fasta_path, rows in sorted(grouped.items()):

        gene = rows[0]["gene"]
        foreground = rows[0]["foreground"]
        species = rows[0]["species"]

        print()
        print("-" * 60)
        print(f"Processing: {gene}/{foreground}/{species}")
        print("-" * 60)

        faa = Path(fasta_path)

        topology_path = (
            faa.parent
            / "deeptmhmm_out"
            / "biolib_results"
            / "predicted_topologies.3line"
        )

        try:

            if not faa.is_file():
                raise FileNotFoundError(faa)

            if not topology_path.is_file():
                raise FileNotFoundError(topology_path)

            fasta_records = read_fasta(faa)
            topology_records = read_topologies(topology_path)

            header = rows[0]["fasta_header"]

            if header not in fasta_records:
                raise ValueError(
                    f"FASTA header missing: {header}"
                )

            if header not in topology_records:
                raise ValueError(
                    f"DeepTMHMM header missing: {header}"
                )

            protein = fasta_records[header]

            predicted_protein = (
                topology_records[header]["sequence"]
            )

            topology = (
                topology_records[header]["topology"]
            )

            # Verify the submitted protein is exactly
            # the sequence used for topology prediction.
            if protein != predicted_protein:
                raise ValueError(
                    "FASTA sequence does not match "
                    "DeepTMHMM predicted sequence"
                )

            if len(protein) != len(topology):
                raise ValueError(
                    "Protein and topology lengths differ"
                )

            # Validate every site before committing any
            # results for this protein.
            local_results = []

            for row in rows:

                position = int(row["protein_position"])

                if not (1 <= position <= len(protein)):
                    raise ValueError(
                        f"Protein position {position} "
                        f"outside length {len(protein)}"
                    )

                observed_aa = protein[position - 1]

                expected_aa = row["species_AA"]

                if observed_aa != expected_aa:
                    raise ValueError(
                        f"Residue mismatch at position "
                        f"{position}: FASTA={observed_aa}, "
                        f"mapping={expected_aa}"
                    )

                topology_code = topology[position - 1]

                local_results.append({

                    "gene": gene,

                    "foreground": foreground,

                    "species": species,

                    "BEB_position_filtered":
                        row["BEB_position_filtered"],

                    "BEB_reference_AA":
                        row["BEB_reference_AA"],

                    "BEB_PP":
                        row["BEB_PP"],

                    "original_alignment_codon":
                        row["original_alignment_codon"],

                    "protein_position":
                        position,

                    "species_AA":
                        observed_aa,

                    "species_AA_equals_reference":
                        row["species_AA_equals_reference"],

                    "topology_code":
                        topology_code,

                    "topology_region":
                        TOPOLOGY_LABELS.get(
                            topology_code,
                            f"Unknown_{topology_code}"
                        ),

                    "protein_length":
                        len(protein),

                    "fasta_header":
                        header
                })

            results.extend(local_results)

            counts = Counter(
                r["topology_code"]
                for r in local_results
            )

            print(f"Protein length: {len(protein)}")
            print(f"BEB sites mapped: {len(local_results)}")
            print(f"Topology distribution: {dict(counts)}")
            print("Status: VERIFIED")

        except Exception as exc:

            print(f"ERROR: {exc}")

            errors.append({
                "gene": gene,
                "foreground": foreground,
                "species": species,
                "fasta_file": str(faa),
                "topology_file": str(topology_path),
                "error": str(exc)
            })

    # ========================================================
    # WRITE PER-SITE RESULTS
    # ========================================================

    site_columns = [
        "gene",
        "foreground",
        "species",
        "BEB_position_filtered",
        "BEB_reference_AA",
        "BEB_PP",
        "original_alignment_codon",
        "protein_position",
        "species_AA",
        "species_AA_equals_reference",
        "topology_code",
        "topology_region",
        "protein_length",
        "fasta_header"
    ]

    write_tsv(
        OUTPUT_SITES,
        results,
        site_columns
    )

    # ========================================================
    # SUMMARY COUNTS PER GENE / COMPARISON
    # ========================================================

    summary_groups = defaultdict(list)

    for row in results:

        key = (
            row["gene"],
            row["foreground"],
            row["species"]
        )

        summary_groups[key].append(row)

    summary = []

    for key, rows in sorted(summary_groups.items()):

        counts = Counter(
            row["topology_code"]
            for row in rows
        )

        summary.append({

            "gene": key[0],
            "foreground": key[1],
            "species": key[2],

            "n_BEB_sites": len(rows),

            "transmembrane": counts["M"],
            "inside": counts["I"],
            "outside": counts["O"],
            "signal_peptide": counts["S"],
            "periplasmic": counts["P"],

            "other": sum(
                n
                for code, n in counts.items()
                if code not in TOPOLOGY_LABELS
            )
        })

    summary_columns = [
        "gene",
        "foreground",
        "species",
        "n_BEB_sites",
        "transmembrane",
        "inside",
        "outside",
        "signal_peptide",
        "periplasmic",
        "other"
    ]

    write_tsv(
        OUTPUT_COUNTS,
        summary,
        summary_columns
    )

    # ========================================================
    # WRITE ERROR LOG
    # ========================================================

    write_tsv(
        OUTPUT_ERRORS,
        errors,
        [
            "gene",
            "foreground",
            "species",
            "fasta_file",
            "topology_file",
            "error"
        ]
    )

    # ========================================================
    # FINAL SUMMARY
    # ========================================================

    print()
    print("=" * 65)
    print("FINAL SUMMARY")
    print("=" * 65)

    print(f"Proteins checked: {len(grouped)}")
    print(f"Proteins verified: {len(summary)}")
    print(f"BEB sites mapped: {len(results)}")
    print(f"Errors: {len(errors)}")

    print()
    print(f"Per-site output: {OUTPUT_SITES}")
    print(f"Summary counts: {OUTPUT_COUNTS}")
    print(f"Errors: {OUTPUT_ERRORS}")

    if errors:
        sys.exit(1)


if __name__ == "__main__":
    main()

