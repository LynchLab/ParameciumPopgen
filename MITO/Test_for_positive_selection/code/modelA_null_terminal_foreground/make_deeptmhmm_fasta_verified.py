
#!/usr/bin/env python3

"""
Generate verified DeepTMHMM FASTAs and BEB position mappings
for Model_A_null individual-species branch-site analyses.

ACTUAL INPUT STRUCTURE:
    Model_A_null/
        BEB_sites_grouped.csv
        nadh5/
            ModelA/
                burs/
                    *.mlc
                    rst

OUTPUT STRUCTURE:
    Model_A_null/
        deeptmhmm_verified/
            all_deeptmhmm_input.faa
            BEB_to_protein_position_map.tsv
            nadh5/
                burs/
                    burs_nadh5.faa

Uses NCBI genetic code 4.

BEB positions refer to PAML's filtered codon alignment.
Protein positions refer to the ungapped protein FASTA.

Amino-acid letters in BEB are checked against the first
PAML alignment sequence, not necessarily the foreground.
"""

from pathlib import Path
from Bio.Data import CodonTable
import csv
import re
import sys

# ============================================================
# 1. PATHS
# ============================================================

ROOT = Path(__file__).resolve().parent

INPUT = ROOT / "BEB_sites_grouped.csv"

OUTDIR = ROOT / "deeptmhmm_verified"

EXCLUDE_SPECIES = {"giga"}

# ============================================================
# 2. GENETIC CODE 4
# ============================================================

GENETIC_CODE = 4

table = CodonTable.unambiguous_dna_by_id[GENETIC_CODE]

CODON_TO_AA = dict(table.forward_table)

for codon in table.stop_codons:
    CODON_TO_AA[codon] = "*"

assert CODON_TO_AA["TGA"] == "W"
assert CODON_TO_AA["ATA"] == "I"
assert CODON_TO_AA["AGA"] == "R"
assert CODON_TO_AA["AGG"] == "R"

DNA = re.compile(r"[ACGT]{3}$")

CODON_TOKEN = re.compile(
    r"[ACGTN?\-]{3}$",
    re.I
)

SITE_RE = re.compile(
    r"^\s*(\d+)\s+([A-Z])\s+"
    r"(\d+(?:\.\d+)?)(\*{0,2})\s*$"
)

# ============================================================
# 3. READ BEB SITES
# ============================================================

def parse_beb(value):

    sites = []

    for item in str(value).split(","):

        item = item.strip()

        if not item:
            continue

        match = SITE_RE.fullmatch(item)

        if not match:
            raise ValueError(
                f"Invalid BEB entry: {item}"
            )

        pos, aa, pp, stars = match.groups()

        sites.append({
            "position": int(pos),
            "aa": aa,
            "pp": float(pp),
            "stars": stars
        })

    positions = [
        site["position"]
        for site in sites
    ]

    if len(positions) != len(set(positions)):
        raise ValueError("Duplicate BEB positions")

    return sites


# ============================================================
# 4. FIND INDIVIDUAL SPECIES CODEML OUTPUT
#
# CORRECTED:
#
# ROOT/gene/ModelA/species/*.mlc
#
# Does not assume alt/results.mlc.
# ============================================================

def find_mlc(gene, species):

    run_dir = (
        ROOT
        / gene
        / "ModelA"
        / species
    )

    if not run_dir.is_dir():

        raise FileNotFoundError(
            f"Run directory not found: {run_dir}"
        )

    mlc_files = sorted(
        file
        for file in run_dir.glob("*.mlc")
        if file.is_file()
    )

    if not mlc_files:

        raise FileNotFoundError(
            f"No .mlc file in {run_dir}"
        )

    # Prefer results.mlc if available.
    preferred = run_dir / "results.mlc"

    if preferred.is_file():
        return preferred

    if len(mlc_files) == 1:
        return mlc_files[0]

    raise ValueError(
        f"Multiple MLC files for {gene}/{species}: "
        f"{[str(f) for f in mlc_files]}. "
        "Select the correct model output explicitly."
    )


# ============================================================
# 5. READ AN ALIGNMENT BLOCK FROM MLC
#
# Supports:
#   Before deleting alignment gaps
#   After deleting gaps
#
# Expected format:
#     19  585
#     sexa  ATG AAA ...
#     tetr  ATG AAA ...
# ============================================================

def read_alignment_block(
    text,
    start_marker,
    end_marker
):

    start = re.search(
        start_marker,
        text,
        flags=re.I | re.M
    )

    if not start:
        raise ValueError(
            f"Missing section: {start_marker}"
        )

    remainder = text[start.end():]

    end = re.search(
        end_marker,
        remainder,
        flags=re.I | re.M
    )

    if not end:
        raise ValueError(
            f"Missing section end: {end_marker}"
        )

    section = remainder[:end.start()]

    lines = section.splitlines()

    nseq = None
    nt = None

    for line in lines:

        parts = line.split()

        if (
            len(parts) == 2
            and all(p.isdigit() for p in parts)
        ):

            nseq, nt = map(int, parts)
            break

    if nseq is None:
        raise ValueError(
            "Could not parse alignment dimensions"
        )

    if nt % 3:
        raise ValueError(
            f"Nucleotide length {nt} is not divisible by 3"
        )

    expected_codons = nt // 3

    records = {}

    for line in lines:

        parts = line.split()

        if len(parts) < 2:
            continue

        name = parts[0]

        codons = parts[1:]

        if len(codons) != expected_codons:
            continue

        if not all(
            CODON_TOKEN.fullmatch(c)
            for c in codons
        ):
            continue

        if name in records:
            raise ValueError(
                f"Duplicate sequence: {name}"
            )

        records[name] = [
            c.upper()
            for c in codons
        ]

    if len(records) != nseq:

        raise ValueError(
            f"Expected {nseq} sequences, "
            f"parsed {len(records)}"
        )

    return records


# ============================================================
# 6. VERIFY EXACT PAML GAP FILTERING
#
# Reconstruct columns that contain valid ACGT
# codons across ALL species.
#
# Compare reconstructed alignment against PAML.
# ============================================================

def verify_paml_filter(before, after):

    if list(before) != list(after):

        raise ValueError(
            "Sequence order differs between "
            "original and filtered alignments"
        )

    lengths = {
        len(seq)
        for seq in before.values()
    }

    if len(lengths) != 1:
        raise ValueError(
            "Original alignment lengths differ"
        )

    original_length = lengths.pop()

    keep = []

    for i in range(original_length):

        if all(
            DNA.fullmatch(before[name][i])
            for name in before
        ):
            keep.append(i)

    reconstructed = {
        name: [
            before[name][i]
            for i in keep
        ]
        for name in before
    }

    if reconstructed != after:

        raise ValueError(
            "PAML-filtered alignment cannot be "
            "reconstructed exactly. "
            "BEB coordinate mapping is unsafe."
        )

    return keep


# ============================================================
# 7. TRANSLATE ORIGINAL CODON ALIGNMENT
#
# Genetic code: NCBI 4
#
# Full codon gaps: removed
# Internal ambiguous codons: X
# Terminal unknown codons: removed
# Terminal stop codon: removed
# Internal stop codons: error
#
# Returns:
#   ungapped protein
#   original alignment index -> protein position
#   ambiguous positions
# ============================================================

def make_protein(codons):

    last_valid = max(
        (
            i
            for i, codon in enumerate(codons)
            if DNA.fullmatch(codon)
        ),
        default=-1
    )

    residues = []

    position_map = {}

    unknown = []

    for i, codon in enumerate(codons):

        # Full alignment gap
        if codon == "---":
            continue

        # Remove unresolved terminal padding
        if (
            i > last_valid
            and not DNA.fullmatch(codon)
        ):
            continue

        if DNA.fullmatch(codon):

            aa = CODON_TO_AA[codon]

        else:

            aa = "X"
            unknown.append(i + 1)

        residues.append(aa)

        position_map[i] = len(residues)

    # Remove a genuine terminal stop codon
    if residues and residues[-1] == "*":

        final_position = len(residues)

        residues.pop()

        position_map = {
            i: p
            for i, p in position_map.items()
            if p != final_position
        }

    # Internal stops are not acceptable
    if "*" in residues:

        raise ValueError(
            "Internal stop codon found "
            "in translated protein"
        )

    return (
        "".join(residues),
        position_map,
        unknown
    )


# ============================================================
# 8. WRITE FASTA
# ============================================================

def write_fasta(handle, header, protein):

    handle.write(f">{header}\n")

    for i in range(0, len(protein), 80):

        handle.write(
            protein[i:i + 80] + "\n"
        )


# ============================================================
# 9. WRITE TSV
# ============================================================

def write_tsv(path, rows, fields):

    with path.open("w", newline="") as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t"
        )

        writer.writeheader()

        writer.writerows(rows)


# ============================================================
# 10. MAIN
# ============================================================

def main():

    if not INPUT.is_file():

        raise FileNotFoundError(INPUT)

    OUTDIR.mkdir(
        parents=True,
        exist_ok=True
    )

    with INPUT.open(newline="") as f:

        targets = list(csv.DictReader(f))

    mapping_rows = []

    fasta_records = []

    failures = []

    skipped = []

    print("=" * 70)
    print("MODEL_A_NULL: VERIFIED DEEPTMHMM FASTA GENERATION")
    print("=" * 70)

    print(f"NCBI genetic code: {GENETIC_CODE}")
    print(f"Input CSV: {INPUT}")
    print(f"Output: {OUTDIR}")

    # ========================================================
    # PROCESS EACH GENE / FOREGROUND SPECIES
    # ========================================================

    for row in targets:

        gene = row["gene"].strip()

        species = row["foreground"].strip()

        print()
        print("-" * 65)
        print(f"Processing {gene}/{species}")
        print("-" * 65)

        if species in EXCLUDE_SPECIES:

            print(f"SKIPPING excluded species: {species}")

            skipped.append(
                (gene, species)
            )

            continue

        try:

            # ------------------------------------------------
            # BEB sites from current CSV
            # ------------------------------------------------

            sites = parse_beb(
                row["Sites Under selection"]
            )

            if not sites:

                print("No BEB sites")

                skipped.append(
                    (gene, species)
                )

                continue

            # ------------------------------------------------
            # Locate correct ModelA .mlc file
            # ------------------------------------------------

            mlc = find_mlc(
                gene,
                species
            )

            print(f"MLC: {mlc}")

            text = mlc.read_text(
                errors="replace"
            )

            # ------------------------------------------------
            # Extract original alignment
            # ------------------------------------------------

            before = read_alignment_block(
                text,
                r"Before deleting alignment gaps",
                r"After deleting gaps"
            )

            # ------------------------------------------------
            # Extract filtered alignment
            # ------------------------------------------------

            after = read_alignment_block(
                text,
                r"After deleting gaps[^\n]*",
                r"Printing out site pattern counts"
            )

            # ------------------------------------------------
            # Verify PAML filtering exactly
            # ------------------------------------------------

            keep = verify_paml_filter(
                before,
                after
            )

            original_codons = len(
                next(iter(before.values()))
            )

            filtered_codons = len(keep)

            print(
                f"Original codons: {original_codons}"
            )

            print(
                f"Filtered codons: {filtered_codons}"
            )

            print(
                "PAML filtering: VERIFIED"
            )

            # ------------------------------------------------
            # Validate BEB reference amino acids
            #
            # PAML BEB AA refers to its first sequence,
            # not automatically the foreground species.
            # ------------------------------------------------

            first_name = next(iter(after))

            first_sequence_codons = after[first_name]

            for site in sites:

                pos = site["position"]

                if not (
                    1 <= pos <= filtered_codons
                ):

                    raise ValueError(
                        f"BEB site {pos} exceeds "
                        f"filtered length {filtered_codons}"
                    )

                codon = first_sequence_codons[pos - 1]

                reference_aa = CODON_TO_AA[codon]

                if reference_aa != site["aa"]:

                    raise ValueError(
                        f"BEB reference mismatch at "
                        f"position {pos}: "
                        f"reported {site['aa']}, "
                        f"MLC first sequence "
                        f"{first_name} has {reference_aa}"
                    )

            print(
                f"BEB reference validation: "
                f"{len(sites)}/{len(sites)} matched"
            )

            # ------------------------------------------------
            # Extract the ACTUAL foreground species
            # ------------------------------------------------

            if species not in before:

                raise ValueError(
                    f"Foreground species {species} "
                    f"not found. Available: "
                    f"{list(before)}"
                )

            protein, posmap, unknown = make_protein(
                before[species]
            )

            if not protein:

                raise ValueError(
                    "Empty translated protein"
                )

            print(
                f"Foreground protein: "
                f"{species}, {len(protein)} aa"
            )

            print(
                f"Ambiguous original codons: "
                f"{len(unknown)}"
            )

            # ------------------------------------------------
            # Map BEB positions to ungapped protein
            # ------------------------------------------------

            fasta_header = (
                f"{species}_{gene}"
            )

            faa = (
                OUTDIR
                / gene
                / species
                / f"{fasta_header}.faa"
            )

            local_rows = []

            for site in sites:

                beb_pos = site["position"]

                # Filtered BEB coordinate
                # -> zero-based original alignment index
                original_index = keep[beb_pos - 1]

                # Original alignment index
                # -> one-based ungapped protein position
                protein_pos = posmap.get(
                    original_index
                )

                if protein_pos is None:

                    raise ValueError(
                        f"BEB site {beb_pos} could not "
                        "be mapped to ungapped protein"
                    )

                if not (
                    1 <= protein_pos <= len(protein)
                ):

                    raise ValueError(
                        "Mapped protein position "
                        "outside sequence"
                    )

                foreground_aa = protein[
                    protein_pos - 1
                ]

                if foreground_aa == "X":

                    raise ValueError(
                        f"BEB site {beb_pos} maps "
                        "to ambiguous amino acid X"
                    )

                # Different amino acids between first
                # PAML sequence and foreground species
                # are biologically possible.
                aa_matches = (
                    foreground_aa == site["aa"]
                )

                local_rows.append({

                    "gene": gene,

                    "foreground": species,

                    "species": species,

                    "BEB_position_filtered":
                        beb_pos,

                    "BEB_reference_AA":
                        site["aa"],

                    "BEB_PP":
                        site["pp"],

                    "BEB_stars":
                        site["stars"],

                    "first_sequence_in_MLC":
                        first_name,

                    "original_alignment_codon":
                        original_index + 1,

                    "protein_position":
                        protein_pos,

                    "species_AA":
                        foreground_aa,

                    "species_AA_equals_reference":
                        aa_matches,

                    "fasta_header":
                        fasta_header,

                    "fasta_file":
                        str(faa),

                    "original_alignment_codons":
                        original_codons,

                    "filtered_alignment_codons":
                        filtered_codons,

                    "protein_length":
                        len(protein),

                    "ambiguous_original_positions":
                        ",".join(
                            map(str, unknown)
                        )
                })

            # ------------------------------------------------
            # Write FASTA only after ALL checks passed
            # ------------------------------------------------

            faa.parent.mkdir(
                parents=True,
                exist_ok=True
            )

            with faa.open("w") as f:

                write_fasta(
                    f,
                    fasta_header,
                    protein
                )

            mapping_rows.extend(local_rows)

            fasta_records.append(
                (fasta_header, protein)
            )

            print(
                f"SUCCESS: {len(local_rows)} "
                "BEB sites mapped"
            )

            print(f"FASTA: {faa}")

        except Exception as e:

            failure = (
                f"{gene}/{species}: {e}"
            )

            failures.append(failure)

            print(
                f"ERROR: {failure}",
                file=sys.stderr
            )

    # ========================================================
    # OUTPUT: COMBINED FASTA
    # ========================================================

    combined = (
        OUTDIR
        / "all_deeptmhmm_input.faa"
    )

    with combined.open("w") as f:

        for header, protein in fasta_records:

            write_fasta(
                f,
                header,
                protein
            )

    # ========================================================
    # OUTPUT: BEB POSITION MAPPING
    # ========================================================

    fields = [
        "gene",
        "foreground",
        "species",
        "BEB_position_filtered",
        "BEB_reference_AA",
        "BEB_PP",
        "BEB_stars",
        "first_sequence_in_MLC",
        "original_alignment_codon",
        "protein_position",
        "species_AA",
        "species_AA_equals_reference",
        "fasta_header",
        "fasta_file",
        "original_alignment_codons",
        "filtered_alignment_codons",
        "protein_length",
        "ambiguous_original_positions",
    ]

    mapping_file = (
        OUTDIR
        / "BEB_to_protein_position_map.tsv"
    )

    write_tsv(
        mapping_file,
        mapping_rows,
        fields
    )

    # ========================================================
    # FINAL SUMMARY
    # ========================================================

    print()
    print("=" * 70)
    print("FINAL SUMMARY")
    print("=" * 70)

    print(
        f"Input combinations: {len(targets)}"
    )

    print(
        f"FASTA records written: "
        f"{len(fasta_records)}"
    )

    print(
        f"BEB positions mapped: "
        f"{len(mapping_rows)}"
    )

    print(
        f"Skipped combinations: "
        f"{len(skipped)}"
    )

    print(
        f"Failures: {len(failures)}"
    )

    print(
        f"Combined FASTA: {combined}"
    )

    print(
        f"Position map: {mapping_file}"
    )

    if failures:

        print()
        print("FAILED RUNS:")

        for failure in failures:
            print(f"  {failure}")

        sys.exit(1)


if __name__ == "__main__":
    main()

