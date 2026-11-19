#!/usr/bin/env python3

from pathlib import Path
from Bio import SeqIO
import subprocess
import shutil


# ============================================================
# CONFIGURATION
# ============================================================

BASE = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/"
    "pn_ps_new/new_pnps_rev"
)

THREADS = 16

SPECIES = [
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


# ============================================================
# CHECK MAFFT
# ============================================================

if shutil.which("mafft") is None:

    raise SystemExit(
        "ERROR: MAFFT is not available in PATH."
    )


# ============================================================
# IDENTIFY GENE FASTA DIRECTORY
# ============================================================

def get_input_directory(species_dir):

    folders = [

        folder for folder in species_dir.iterdir()

        if folder.is_dir()

        and (
            folder.name == "gene_fasta"
            or folder.name.startswith("gene_fasta_clade_")
        )

    ]

    if len(folders) != 1:

        raise ValueError(
            "Expected one gene FASTA directory in {}, "
            "found {}".format(species_dir, len(folders))
        )

    return folders[0]


# ============================================================
# ALIGN INDIVIDUAL GENE
# ============================================================

def align_gene(fasta, output_dir, log_dir):

    records = list(
        SeqIO.parse(str(fasta), "fasta")
    )

    if len(records) < 2:

        print(
            "[SKIPPED] {}: fewer than two sequences".format(
                fasta.name
            )
        )

        return None

    input_ids = [rec.id for rec in records]

    if len(input_ids) != len(set(input_ids)):

        raise ValueError(
            "Duplicate sequence IDs: {}".format(fasta)
        )

    # Output files

    outfile = (
        output_dir /
        "{}_aligned.faa".format(fasta.stem)
    )

    logfile = (
        log_dir /
        "{}_mafft.log".format(fasta.stem)
    )

    temporary = (
        output_dir /
        "{}_aligned.faa.tmp".format(fasta.stem)
    )


    # ========================================================
    # MAFFT PROTEIN ALIGNMENT
    # ========================================================

    cmd = [
        "mafft",
        "--amino",
        "--auto",
        "--thread", str(THREADS),
        "--inputorder",
        str(fasta)
    ]

    try:

        with open(str(temporary), "w") as fout, \
             open(str(logfile), "w") as ferr:

            subprocess.run(
                cmd,
                stdout=fout,
                stderr=ferr,
                check=True
            )


        # ====================================================
        # VALIDATE ALIGNMENT
        # ====================================================

        aligned_records = list(
            SeqIO.parse(str(temporary), "fasta")
        )

        aligned_ids = [
            rec.id for rec in aligned_records
        ]

        if aligned_ids != input_ids:

            raise ValueError(
                "Sequence IDs or order changed: {}".format(
                    fasta.name
                )
            )

        aligned_lengths = {
            len(rec.seq)
            for rec in aligned_records
        }

        if len(aligned_lengths) != 1:

            raise ValueError(
                "Unequal alignment lengths: {}".format(
                    fasta.name
                )
            )

        # Verify original protein sequences are retained

        for original, aligned in zip(
            records, aligned_records
        ):

            original_seq = (
                str(original.seq)
                .upper()
                .replace("-", "")
            )

            aligned_seq = (
                str(aligned.seq)
                .upper()
                .replace("-", "")
            )

            if original_seq != aligned_seq:

                raise ValueError(
                    "Protein sequence changed: {}".format(
                        original.id
                    )
                )


        # ====================================================
        # SAVE VALIDATED ALIGNMENT
        # ====================================================

        temporary.replace(outfile)

        alignment_length = next(
            iter(aligned_lengths)
        )

        print(
            "[ALIGNED] {:<18} Samples={:<4} Length={} aa".format(
                fasta.stem,
                len(aligned_records),
                alignment_length
            )
        )

        return {
            "Gene": fasta.stem,
            "Sequences": len(aligned_records),
            "Alignment_length": alignment_length,
            "Status": "success"
        }

    except Exception:

        if temporary.exists():
            temporary.unlink()

        raise


# ============================================================
# ALIGN ALL SPECIES AND CLADES
# ============================================================

summary_rows = []

failed = []

total_aligned = 0
total_skipped = 0

for species in SPECIES:

    species_dir = BASE / species

    print("\n" + "=" * 90)
    print("PROCESSING:", species)
    print("=" * 90)

    if not species_dir.is_dir():

        print("[MISSING]", species_dir)

        failed.append(
            (species, "ALL", "Missing species directory")
        )

        continue

    try:

        input_dir = get_input_directory(
            species_dir
        )

    except ValueError as e:

        print("[ERROR]", e)

        failed.append(
            (species, "ALL", str(e))
        )

        continue


    # ========================================================
    # OUTPUT DIRECTORIES
    # ========================================================

    output_dir = species_dir / "mafft_aligned"

    log_dir = output_dir / "logs"

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    log_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    fasta_files = sorted(
        input_dir.glob("*.faa")
    )

    print("Input directory :", input_dir)
    print("Output directory:", output_dir)
    print("Genes found     :", len(fasta_files))

    if not fasta_files:

        print("[WARNING] No FAA files found")

        failed.append(
            (species, "ALL", "No FAA files")
        )

        continue


    # ========================================================
    # RUN MAFFT FOR EACH GENE
    # ========================================================

    species_aligned = 0

    for fasta in fasta_files:

        try:

            result = align_gene(
                fasta,
                output_dir,
                log_dir
            )

            if result is None:

                total_skipped += 1

                continue

            summary_rows.append({

                "Species": species,

                **result

            })

            species_aligned += 1

            total_aligned += 1

        except Exception as e:

            print(
                "[FAILED] {} {}: {}".format(
                    species,
                    fasta.name,
                    str(e)
                )
            )

            failed.append(
                (
                    species,
                    fasta.name,
                    str(e)
                )
            )

    print(
        "\nCompleted {}: {}/{} genes aligned".format(
            species,
            species_aligned,
            len(fasta_files)
        )
    )


# ============================================================
# SAVE ALIGNMENT SUMMARY
# ============================================================

summary_file = BASE / "mafft_alignment_summary.tsv"

with open(str(summary_file), "w") as out:

    out.write(
        "Species\tGene\tSequences\t"
        "Alignment_length\tStatus\n"
    )

    for row in summary_rows:

        out.write(
            "{Species}\t{Gene}\t{Sequences}\t"
            "{Alignment_length}\t{Status}\n".format(
                **row
            )
        )


# ============================================================
# FINAL SUMMARY
# ============================================================

print("\n" + "=" * 90)
print("FINAL MAFFT ALIGNMENT SUMMARY")
print("=" * 90)

print(
    "{:<30} {:>15}".format(
        "Species/clade",
        "Genes aligned"
    )
)

print("-" * 50)

for species in SPECIES:

    count = sum(
        row["Species"] == species
        for row in summary_rows
    )

    print(
        "{:<30} {:>15}".format(
            species,
            count
        )
    )

print("-" * 50)

print("Total genes aligned:", total_aligned)
print("Total genes skipped:", total_skipped)
print("Total failures     :", len(failed))

print("\nSummary file:", summary_file)


# ============================================================
# REPORT FAILURES
# ============================================================

if failed:

    failure_file = BASE / "mafft_failed_genes.tsv"

    with open(str(failure_file), "w") as out:

        out.write("Species\tGene\tError\n")

        for species, gene, error in failed:

            out.write(
                "{}\t{}\t{}\n".format(
                    species,
                    gene,
                    error
                )
            )

    print("\nFailed genes:")

    for species, gene, error in failed:

        print(species, gene, error)

    print("\nFailure report:", failure_file)

    raise SystemExit(1)


print("\nALL MAFFT ALIGNMENTS COMPLETED")
print("=" * 90)
