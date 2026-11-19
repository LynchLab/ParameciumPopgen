
#!/usr/bin/env python3

"""Create full ungapped proteins and verified BEB-to-protein maps.

Run from select_foreground directory (script should be saved there).
Requires Biopython; source MLC must include Before/After deleting gaps blocks.
"""

from pathlib import Path
from Bio.Data import CodonTable
import argparse
import csv
import re
import sys

ROOT = Path(__file__).resolve().parent

DNA = re.compile(r"[ACGT]{3}$")
TOKEN = re.compile(r"[ACGTN?\-]{3}$", re.I)

SITE = re.compile(
    r"^\s*(\d+)\s+([A-Z])\s+"
    r"(\d+(?:\.\d+)?)(\*{0,2})\s*$"
)

# Aurelia species labels
AURELIA = [
    "sexa", "tetr", "psch", "tria", "prim_A",
    "quad", "biau", "deca", "dode", "nova",
    "octa", "pent", "tred", "quin",
    "prim_B", "calk",
]

# Non-aurelia comparison sequences
COMPARISON = {
    "mult_foki_vs_aurelia": ["mult", "foki"],
    "caud_vs_aurelia": ["caud_A", "caud_B", "caud"],
    "sexa_vs_aurelia": ["sexa"],
    "jennsonn_vs_aurelia": ["jenn", "sonn"],
}

# ============================================================
# NCBI GENETIC CODE 4
# PAML icode = 3
# ============================================================

CODE = CodonTable.unambiguous_dna_by_id[4]

CODON_TO_AA = {
    **CODE.forward_table,
    **{c: "*" for c in CODE.stop_codons}
}


# ============================================================
# PARSE BEB SITES
# ============================================================

def parse_beb(value):

    result = []

    for text in str(value).split(","):

        text = text.strip()

        if not text:
            continue

        m = SITE.fullmatch(text)

        if not m:
            raise ValueError(
                f"Invalid BEB entry: {text!r}"
            )

        n, aa, pp, stars = m.groups()

        result.append((
            int(n),
            aa,
            float(pp),
            stars
        ))

    if len({x[0] for x in result}) != len(result):
        raise ValueError("Duplicate BEB positions")

    return result


# ============================================================
# READ CODEML ALIGNMENT BLOCK
# ============================================================

def read_alignment_block(text, marker, end_marker):

    start = re.search(
        marker,
        text,
        flags=re.I
    )

    if not start:
        raise ValueError(
            f"Missing alignment marker: {marker}"
        )

    end = re.search(
        end_marker,
        text[start.end():],
        flags=re.I
    )

    if not end:
        raise ValueError(
            f"Missing end marker for {marker}"
        )

    section = text[
        start.end():start.end() + end.start()
    ]

    lines = section.splitlines()

    records = {}

    expected_nseq = None
    expected_nt = None

    # Read alignment dimensions
    for line in lines:

        fields = line.split()

        if (
            len(fields) == 2
            and all(x.isdigit() for x in fields)
        ):

            expected_nseq, expected_nt = map(
                int,
                fields
            )

            break

    if expected_nseq is None or expected_nt % 3:
        raise ValueError(
            "Missing or invalid alignment dimensions"
        )

    # Extract codon sequences
    for line in lines:

        fields = line.split()

        if len(fields) < 2:
            continue

        name = fields[0]
        codons = fields[1:]

        if (
            all(TOKEN.fullmatch(c) for c in codons)
            and len(codons) == expected_nt // 3
        ):

            if name in records:
                raise ValueError(
                    f"Duplicate record: {name}"
                )

            records[name] = [
                c.upper()
                for c in codons
            ]

    if len(records) != expected_nseq:

        raise ValueError(
            f"Expected {expected_nseq} sequences, "
            f"found {len(records)}. "
            "Check MLC block formatting."
        )

    return records


# ============================================================
# FIND CODEML RUN
# ============================================================

def find_run(gene, fg):

    base = ROOT / gene

    if not base.is_dir():
        raise ValueError(
            f"Gene directory not found: {base}"
        )

    candidates = [
        d
        for d in base.iterdir()
        if (
            d.is_dir()
            and d.name.strip() == fg
            and (d / "alt" / "results.mlc").is_file()
        )
    ]

    if len(candidates) != 1:

        raise ValueError(
            f"Expected one MLC for {gene}/{fg}, "
            f"found {len(candidates)}: {candidates}"
        )

    return candidates[0]


# ============================================================
# VERIFY PAML GAP FILTERING
#
# Reconstruct the exact codon columns retained
# in PAML's "After deleting gaps" alignment.
# ============================================================

def verify_filter(before, after):

    if list(before) != list(after):

        raise ValueError(
            "Before and After sequence names/order differ"
        )

    n = len(next(iter(before.values())))

    keep = [
        i
        for i in range(n)
        if all(
            DNA.fullmatch(before[s][i])
            for s in before
        )
    ]

    expected = {
        s: [
            before[s][i]
            for i in keep
        ]
        for s in before
    }

    if expected != after:

        raise ValueError(
            "Filtered alignment is NOT reproduced "
            "by removing columns with gaps/ambiguous "
            "codons. No coordinate mapping produced."
        )

    return keep


# ============================================================
# GENERATE UNGAPPED PROTEIN
#
# One original codon is translated into one amino acid.
# Gap-only codons (---) are removed.
# Terminal unknown codons are removed.
# Internal ambiguous codons become X.
#
# Returns:
#   protein sequence
#   original codon -> protein position mapping
#   ambiguous original positions
# ============================================================

def make_protein(original_codons):

    valid_codons = set(CODON_TO_AA)

    last_known = max(
        (
            i
            for i, c in enumerate(original_codons)
            if c in valid_codons
        ),
        default=-1
    )

    protein = []
    positions = {}
    unknown = []

    for i, codon in enumerate(original_codons):

        # Remove alignment gap codons
        if codon == "---":
            continue

        # Remove unknown terminal codons
        if (
            i > last_known
            and not DNA.fullmatch(codon)
        ):
            continue

        # Translate with NCBI genetic code 4
        if DNA.fullmatch(codon):

            aa = CODON_TO_AA[codon]

            if aa == "*":
                raise ValueError(
                    f"Stop codon at original aligned "
                    f"codon {i+1}"
                )

        else:

            aa = "X"
            unknown.append(i + 1)

        protein.append(aa)

        # Original zero-based alignment coordinate
        # -> one-based protein coordinate
        positions[i] = len(protein)

    return (
        "".join(protein),
        positions,
        unknown
    )


# ============================================================
# WRITE FASTA
# ============================================================

def write_fasta(path, name, seq):

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with path.open("w") as f:

        f.write(f">{name}\n")

        for i in range(0, len(seq), 80):
            f.write(seq[i:i+80] + "\n")


# ============================================================
# WRITE TSV
# ============================================================

def write_tsv(path, rows, cols):

    with path.open("w", newline="") as f:

        w = csv.DictWriter(
            f,
            fieldnames=cols,
            delimiter="\t"
        )

        w.writeheader()
        w.writerows(rows)


# ============================================================
# MAIN
# ============================================================

def main():

    ap = argparse.ArgumentParser(
        description=__doc__
    )

    ap.add_argument(
        "--species",
        default="tetr",
        help="Aurelia reference (default: tetr)"
    )

    ap.add_argument(
        "--all-aurelia",
        action="store_true",
        help="Generate all available aurelia species"
    )

    ap.add_argument(
        "--include-comparison",
        action="store_true",
        help="Also generate non-aurelia comparison proteins"
    )

    args = ap.parse_args()

    if args.species not in AURELIA:

        ap.error(
            "--species must be an aurelia label: "
            + ", ".join(AURELIA)
        )

    csv_path = ROOT / "BEB_sites_grouped.csv"

    output = ROOT / "deeptmhmm_verified"

    output.mkdir(exist_ok=True)

    with csv_path.open(newline="") as f:

        targets = list(
            csv.DictReader(f)
        )

    mapped = []
    proteins = []
    failures = 0

    # ========================================================
    # PROCESS EACH GENE / FOREGROUND
    # ========================================================

    for row in targets:

        gene = row["gene"].strip()
        fg = row["foreground"].strip()

        print(f"\nProcessing {gene}/{fg}")

        try:

            sites = parse_beb(
                row["Sites Under selection"]
            )

            mlc = (
                find_run(gene, fg)
                / "alt"
                / "results.mlc"
            )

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
            # Extract PAML filtered alignment
            # ------------------------------------------------

            after = read_alignment_block(
                text,
                r"After deleting gaps[^\n]*",
                r"Printing out site pattern counts"
            )

            # ------------------------------------------------
            # Verify exact filtered alignment
            # ------------------------------------------------

            keep = verify_filter(
                before,
                after
            )

            print(
                f"  Verified: "
                f"{len(next(iter(before.values())))} "
                f"original codons -> "
                f"{len(keep)} filtered codons"
            )

            if max(
                (x[0] for x in sites),
                default=0
            ) > len(keep):

                raise ValueError(
                    "BEB position outside filtered "
                    "codon alignment"
                )

            # ------------------------------------------------
            # Verify BEB amino acids against first sequence
            # ------------------------------------------------

            first = next(iter(after))

            first_aa = [
                CODON_TO_AA[c]
                for c in after[first]
            ]

            mismatch = [
                (pos, aa, first_aa[pos-1])
                for pos, aa, _, _ in sites
                if first_aa[pos-1] != aa
            ]

            if mismatch:

                raise ValueError(
                    "BEB letters disagree with first "
                    f"MLC sequence ({first}): "
                    f"{mismatch[:10]}"
                )

            print(
                f"  Verified all {len(sites)} "
                f"BEB amino-acid letters against {first}"
            )

            # ------------------------------------------------
            # Select species
            # ------------------------------------------------

            selected = (
                [s for s in AURELIA if s in before]
                if args.all_aurelia
                else [args.species]
            )

            if args.include_comparison:

                selected += [
                    s
                    for s in COMPARISON.get(fg, [])
                    if (
                        s in before
                        and s not in selected
                    )
                ]

            if (
                not selected
                or any(s not in before for s in selected)
            ):

                raise ValueError(
                    "Selected species missing from "
                    f"alignment: {selected}"
                )

            # ------------------------------------------------
            # Generate FASTAs and coordinate maps
            # ------------------------------------------------

            for species in selected:

                protein, posmap, unknown = make_protein(
                    before[species]
                )

                if not protein:

                    raise ValueError(
                        f"Empty protein: {species}"
                    )

                name = (
                    f"{gene}_{fg}_{species}"
                ).replace("/", "_")

                out = (
                    output
                    / gene
                    / fg
                    / species
                    / f"{name}.faa"
                )

                local_rows = []

                for (
                    bebpos,
                    reported,
                    pp,
                    stars
                ) in sites:

                    # Filtered BEB position
                    # -> original alignment codon index
                    alignment_index = keep[bebpos - 1]

                    # Original alignment index
                    # -> ungapped protein position
                    protein_position = posmap.get(
                        alignment_index
                    )

                    aa = (
                        protein[protein_position - 1]
                        if protein_position
                        else None
                    )

                    if aa is None or aa == "X":

                        raise ValueError(
                            f"Unmappable BEB site "
                            f"{bebpos} in {species}"
                        )

                    local_rows.append({

                        "gene": gene,

                        "foreground": fg,

                        "species": species,

                        "BEB_position_filtered": bebpos,

                        "BEB_reference_AA": reported,

                        "BEB_PP": pp,

                        "original_alignment_codon":
                            alignment_index + 1,

                        "protein_position":
                            protein_position,

                        "species_AA": aa,

                        "species_AA_equals_reference":
                            aa == reported,

                        "fasta_header": name,

                        "fasta_file": str(out),

                        "original_alignment_codons":
                            len(before[species]),

                        "filtered_alignment_codons":
                            len(keep),

                        "protein_length":
                            len(protein),

                        "ambiguous_original_positions":
                            ",".join(
                                map(str, unknown)
                            )

                    })

                # Write the ungapped protein FASTA
                write_fasta(
                    out,
                    name,
                    protein
                )

                proteins.append(
                    (name, protein)
                )

                mapped.extend(
                    local_rows
                )

                print(
                    f"  Wrote {out} "
                    f"({len(protein)} aa; "
                    f"{len(local_rows)} verified mappings)"
                )

        except Exception as exc:

            failures += 1

            print(
                f"  ERROR: {exc}",
                file=sys.stderr
            )

    # ========================================================
    # WRITE POSITION MAPPING
    # ========================================================

    cols = [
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
        "fasta_header",
        "fasta_file",
        "original_alignment_codons",
        "filtered_alignment_codons",
        "protein_length",
        "ambiguous_original_positions",
    ]

    write_tsv(
        output / "BEB_to_protein_position_map.tsv",
        mapped,
        cols
    )

    # ========================================================
    # WRITE COMBINED FASTA
    # ========================================================

    with (
        output / "all_deeptmhmm_input.faa"
    ).open("w") as f:

        for name, seq in proteins:

            f.write(f">{name}\n")

            for i in range(
                0,
                len(seq),
                80
            ):

                f.write(
                    seq[i:i+80] + "\n"
                )

    # ========================================================
    # FINAL SUMMARY
    # ========================================================

    print()
    print("=" * 65)
    print("FINAL SUMMARY")
    print("=" * 65)

    print(f"Proteins generated: {len(proteins)}")

    print(
        f"Mapped BEB rows: {len(mapped)}"
    )

    print(f"Failures: {failures}")

    print(f"Output: {output}")

    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()

