#!/usr/bin/env python3

from pathlib import Path
from Bio import SeqIO
from Bio.Data import CodonTable


BASE = Path(
    "/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/"
    "Ravina/additonal_species_identification/nucleotide_diversity/"
    "protein_coding/new_nuc_div_rev"
)


# ============================================================
# PARAMECIUM MITOCHONDRIAL CODE
# NCBI transl_table = 4
# ============================================================

table = CodonTable.unambiguous_dna_by_id[4]

STOP_CODONS = set(
    table.stop_codons
)

BASES = [
    "A",
    "T",
    "G",
    "C",
]


# ============================================================
# CODON DEGENERACY
# ============================================================

def codon_degeneracy(codon: str):

    """
    Return degeneracy for each of the 3 codon positions.

    Example output:

        [1, 1, 4]

    means:

        position 1 = 1-fold
        position 2 = 1-fold
        position 3 = 4-fold

    Invalid/gap/ambiguous/stop codons:

        [0, 0, 0]
    """

    codon = codon.upper()

    if len(codon) != 3:
        return [0, 0, 0]

    if any(
        base not in BASES
        for base in codon
    ):
        return [0, 0, 0]

    if codon in STOP_CODONS:
        return [0, 0, 0]

    aa = table.forward_table.get(
        codon
    )

    if aa is None:
        return [0, 0, 0]

    degeneracy = []

    for position in range(3):

        same_aa = 0

        for base in BASES:

            new_codon = list(
                codon
            )

            new_codon[
                position
            ] = base

            new_codon = "".join(
                new_codon
            )

            if new_codon in STOP_CODONS:
                continue

            aa2 = table.forward_table.get(
                new_codon
            )

            if aa2 == aa:
                same_aa += 1

        degeneracy.append(
            same_aa
        )

    return degeneracy


# ============================================================
# GENE NAME
# ============================================================

def gene_name_from_fasta(path):

    name = path.name

    if name.endswith(
        "_codon_aligned.fna"
    ):

        return name.replace(
            "_codon_aligned.fna",
            ""
        )

    return path.stem


# ============================================================
# PROCESS ONE CODON ALIGNMENT DIRECTORY
# ============================================================

def process_directory(
    codon_dir: Path,
    output_dir: Path,
    label: str
):

    if not codon_dir.is_dir():

        print(
            f"[SKIP] Missing: "
            f"{codon_dir}"
        )

        return

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    fasta_files = sorted(
        codon_dir.glob(
            "*_codon_aligned.fna"
        )
    )

    if not fasta_files:

        print(
            f"[SKIP] No codon alignments in "
            f"{codon_dir}"
        )

        return

    print()
    print("=" * 90)
    print(label)
    print(
        f"Codon input : {codon_dir}"
    )
    print(
        f"Output      : {output_dir}"
    )
    print(
        f"Genes       : {len(fasta_files)}"
    )
    print("=" * 90)


    for fpath in fasta_files:

        gene = gene_name_from_fasta(
            fpath
        )

        try:

            records = list(
                SeqIO.parse(
                    str(fpath),
                    "fasta"
                )
            )

        except Exception as e:

            print(
                f"⚠️ {gene}: could not read "
                f"FASTA ({e})"
            )

            continue


        if not records:

            print(
                f"⚠️ {gene}: empty FASTA"
            )

            continue


        # ====================================================
        # IMPORTANT:
        # This preserves your original method:
        # degeneracy is determined using FIRST sequence.
        # ====================================================

        record = records[0]

        seq = str(
            record.seq
        ).upper()

        deg_string = []


        for i in range(
            0,
            len(seq),
            3
        ):

            codon = seq[
                i:i + 3
            ]

            if len(codon) < 3:
                break

            deg = codon_degeneracy(
                codon
            )

            deg_string.extend(
                str(x)
                for x in deg
            )


        out_path = (
            output_dir
            /
            f"{gene}.txt"
        )


        with open(
            out_path,
            "w"
        ) as out:

            out.write(
                "".join(
                    deg_string
                )
                + "\n"
            )


        print(
            f"✅ {gene:<15} "
            f"alignment_bp={len(seq):5d} "
            f"deg_sites={len(deg_string):5d}"
        )


# ============================================================
# MAIN
# ============================================================

def main():

    species_list = [

        "biaurelia",
        "bursaria",
        "caudatum_clade_A",
        "caudatum_clade_B",
        "fokini",
        "multi",
        "pquin",
        "primaurelia_clade_A",
        "primaurelia_clade_B",
        "quadecaurelia",
        "sexaurelia",
        "tetraurelia",
        "triaurelia",
        "tribursaria"

    ]


    for species in species_list:

        species_dir = (
            BASE
            / species
        )

        process_directory(

            codon_dir=(
                species_dir
                / "codon_alignment"
            ),

            output_dir=(
                species_dir
                / "degeneracy_result"
            ),

            label=species
        )


    print()
    print("=" * 90)
    print(
        "✅ ALL DEGENERACY FILES COMPLETED"
    )
    print("=" * 90)


if __name__ == "__main__":
    main()
