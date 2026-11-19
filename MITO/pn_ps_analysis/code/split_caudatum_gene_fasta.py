#!/usr/bin/env python3

from pathlib import Path
from Bio import SeqIO
from collections import defaultdict
import csv


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification"
)

PNPS_ROOT = ROOT / "pn_ps_new"

OLD_BASE = PNPS_ROOT / "new_pnps_revision"

NEW_BASE = PNPS_ROOT / "new_pnps_rev"


# ============================================================
# FINAL CLADE ASSIGNMENT FILE
# ============================================================

ASSIGNMENT_FILE = (
    ROOT /
    "raw_fasta" /
    "corrected_clades_final" /
    "all_samples" /
    "caudatum_final_clade_assignments.tsv"
)


# ============================================================
# INPUT GENE FASTA DIRECTORIES
# ============================================================

OLD_A = (
    OLD_BASE /
    "caudatum_clade_A" /
    "gene_fasta_clade_A"
)

OLD_B = (
    OLD_BASE /
    "caudatum_clade_B" /
    "gene_fasta_clade_B"
)

# Original unsplit Caudatum protein FASTAs.
# Used to recover samples missing from the old clade files,
# particularly WL5-7B.

ORIGINAL_DIR = (
    PNPS_ROOT /
    "caudatum" /
    "gene_fasta"
)


# ============================================================
# OUTPUT DIRECTORIES
# ============================================================

OUT_A = (
    NEW_BASE /
    "caudatum_clade_A" /
    "gene_fasta"
)

OUT_B = (
    NEW_BASE /
    "caudatum_clade_B" /
    "gene_fasta"
)

SUMMARY_FILE = (
    NEW_BASE /
    "caudatum_final_gene_fasta_summary.tsv"
)

SAMPLE_SUMMARY_FILE = (
    NEW_BASE /
    "caudatum_final_gene_sample_summary.tsv"
)

MISSING_FILE = (
    NEW_BASE /
    "caudatum_final_missing_protein_samples.tsv"
)


# ============================================================
# EXPECTED SAMPLE COUNTS
# ============================================================

EXPECTED_A = 27
EXPECTED_B = 38


# ============================================================
# CLEAN SAMPLE ID
# ============================================================

def clean_sample_name(sample):

    suffix = "__caudatum"

    if sample.endswith(suffix):

        sample = sample[:-len(suffix)]

    return sample


# ============================================================
# READ FINAL SAMPLE ASSIGNMENTS
# ============================================================

def read_assignments():

    if not ASSIGNMENT_FILE.is_file():

        raise FileNotFoundError(
            ASSIGNMENT_FILE
        )

    clade_a = set()
    clade_b = set()
    excluded = set()
    unassigned = set()

    with open(ASSIGNMENT_FILE) as handle:

        reader = csv.DictReader(
            handle,
            delimiter="\t"
        )

        for row in reader:

            sample = clean_sample_name(
                row["Sample"].strip()
            )

            clade = row["Clade"].strip()

            status = row["Status"].strip()

            if status == "included":

                if clade == "A":

                    clade_a.add(sample)

                elif clade == "B":

                    clade_b.add(sample)

                else:

                    raise ValueError(
                        f"Invalid clade: {row}"
                    )

            elif status == "excluded":

                excluded.add(sample)

            else:

                unassigned.add(sample)

    if unassigned:

        raise ValueError(
            f"Unresolved assignments: {unassigned}"
        )

    if clade_a & clade_b:

        raise ValueError(
            "Overlapping clade assignments"
        )

    if (clade_a | clade_b) & excluded:

        raise ValueError(
            "Excluded samples present in clade assignments"
        )

    if len(clade_a) != EXPECTED_A:

        raise ValueError(
            f"Expected {EXPECTED_A} Clade A samples, "
            f"found {len(clade_a)}"
        )

    if len(clade_b) != EXPECTED_B:

        raise ValueError(
            f"Expected {EXPECTED_B} Clade B samples, "
            f"found {len(clade_b)}"
        )

    return clade_a, clade_b, excluded


# ============================================================
# LOAD CLADE MEMBERSHIP
# ============================================================

CAUDATUM_A, CAUDATUM_B, EXCLUDED = (
    read_assignments()
)

EXCLUDED.update({

    "C026",
    "caudatum_C026",
    "SWL_1-29"

})


# ============================================================
# VALIDATE IMPORTANT SAMPLES
# ============================================================

TRANSFERRED = {

    "NF4",
    "NF23",
    "SF_9",
    "NF_13",
    "SF_4",
    "NF_3",
    "NF_20",
    "WL5-7B"

}

if not TRANSFERRED.issubset(CAUDATUM_B):

    raise ValueError(
        "Transferred samples missing from Clade B: "
        f"{TRANSFERRED - CAUDATUM_B}"
    )

if TRANSFERRED & CAUDATUM_A:

    raise ValueError(
        "Incorrectly assigned samples in Clade A"
    )

if "C139" not in CAUDATUM_B:

    raise ValueError(
        "C139 missing from Clade B"
    )

if (CAUDATUM_A | CAUDATUM_B) & EXCLUDED:

    raise ValueError(
        "Excluded samples present in final clades"
    )


# ============================================================
# VALIDATE INPUT DIRECTORIES
# ============================================================

for folder in [OLD_A, OLD_B]:

    if not folder.is_dir():

        raise FileNotFoundError(folder)

if ORIGINAL_DIR.is_dir():

    print(
        "[FOUND] Original unsplit gene FASTAs:",
        ORIGINAL_DIR
    )

else:

    print(
        "[WARNING] Original unsplit gene FASTA "
        "directory not found:",
        ORIGINAL_DIR
    )

    print(
        "[WARNING] Samples absent from the old "
        "clade files may not be recovered."
    )


# ============================================================
# PREVENT MIXING WITH OLD OUTPUTS
# ============================================================

for folder in [OUT_A.parent, OUT_B.parent]:

    if folder.exists() and any(folder.iterdir()):

        raise RuntimeError(
            f"Output directory is not empty: {folder}\n"
            "Back up the existing directory before running."
        )


# ============================================================
# FIND ALL GENES
# ============================================================

genes = set()

for folder in [OLD_A, OLD_B, ORIGINAL_DIR]:

    if folder.is_dir():

        genes.update(

            f.stem

            for f in folder.glob("*.faa")

        )

genes = sorted(genes)

if not genes:

    raise RuntimeError(
        "No protein FASTA files found"
    )


# ============================================================
# PRINT CONFIGURATION
# ============================================================

print("\n" + "=" * 100)

print("CORRECTED CAUDATUM PROTEIN FASTA SEGREGATION")

print("=" * 100)

print("Old Clade A :", OLD_A)
print("Old Clade B :", OLD_B)
print("Original    :", ORIGINAL_DIR)

print("New Clade A :", OUT_A)
print("New Clade B :", OUT_B)

print("Clade A expected samples:", len(CAUDATUM_A))
print("Clade B expected samples:", len(CAUDATUM_B))

print("Excluded samples:", sorted(EXCLUDED))

print("Total genes:", len(genes))

print("=" * 100)


# ============================================================
# LOAD PROTEIN RECORDS FOR ONE GENE
# ============================================================

def load_gene(gene):

    records = {}

    sources = {}

    # The old folder names are deliberately ignored
    # when determining actual clade membership.

    for folder in [OLD_A, OLD_B]:

        fasta = folder / f"{gene}.faa"

        if not fasta.exists():

            continue

        seen_in_file = set()

        for record in SeqIO.parse(
            str(fasta),
            "fasta"
        ):

            sample = clean_sample_name(
                record.id
            )

            if sample in seen_in_file:

                raise ValueError(
                    f"{gene}: duplicate sample "
                    f"{sample} within {fasta}"
                )

            seen_in_file.add(sample)

            if len(record.seq) == 0:

                raise ValueError(
                    f"{gene}: empty sequence for {sample}"
                )

            if sample in records:

                old_seq = str(
                    records[sample].seq
                ).upper()

                new_seq = str(
                    record.seq
                ).upper()

                if old_seq != new_seq:

                    raise ValueError(
                        f"{gene}: conflicting protein "
                        f"sequences for {sample}\n"
                        f"Old source: {sources[sample]}\n"
                        f"New source: {fasta}"
                    )

            else:

                records[sample] = record

                sources[sample] = str(fasta)


    # ========================================================
    # RECOVER MISSING SAMPLES FROM ORIGINAL UNSPLIT FASTAS
    # ========================================================

    original_fasta = (
        ORIGINAL_DIR /
        f"{gene}.faa"
    )

    recovered = set()

    if original_fasta.exists():

        seen_original = set()

        for record in SeqIO.parse(
            str(original_fasta),
            "fasta"
        ):

            sample = clean_sample_name(
                record.id
            )

            if sample in seen_original:

                raise ValueError(
                    f"{gene}: duplicate sample {sample} "
                    f"in {original_fasta}"
                )

            seen_original.add(sample)

            if sample not in (
                CAUDATUM_A | CAUDATUM_B
            ):

                continue

            if sample in records:

                continue

            if len(record.seq) == 0:

                raise ValueError(
                    f"{gene}: empty recovered sequence "
                    f"for {sample}"
                )

            records[sample] = record

            sources[sample] = str(original_fasta)

            recovered.add(sample)

    return records, recovered


# ============================================================
# PREPARE ALL GENE ASSIGNMENTS
# ============================================================

gene_results = {}

summary_rows = []

sample_genes_a = defaultdict(set)
sample_genes_b = defaultdict(set)

all_unassigned = set()

print("\n" + "=" * 100)

print("PROCESSING GENES")

print("=" * 100)


for gene in genes:

    records, recovered = load_gene(gene)

    records_a = []

    records_b = []

    excluded_gene_samples = set()

    unassigned_gene_samples = set()

    # Sorting preserves a deterministic sequence order.

    for sample in sorted(records):

        record = records[sample]

        if sample in CAUDATUM_A:

            records_a.append(record)

            sample_genes_a[sample].add(gene)

        elif sample in CAUDATUM_B:

            records_b.append(record)

            sample_genes_b[sample].add(gene)

        elif sample in EXCLUDED:

            excluded_gene_samples.add(sample)

        else:

            unassigned_gene_samples.add(sample)

            all_unassigned.add(sample)


    # ========================================================
    # VALIDATE GENE MEMBERSHIP
    # ========================================================

    ids_a = {

        clean_sample_name(r.id)

        for r in records_a

    }

    ids_b = {

        clean_sample_name(r.id)

        for r in records_b

    }

    if ids_a & ids_b:

        raise ValueError(
            f"{gene}: overlapping sample membership"
        )

    if not ids_a.issubset(CAUDATUM_A):

        raise ValueError(
            f"{gene}: incorrect Clade A membership"
        )

    if not ids_b.issubset(CAUDATUM_B):

        raise ValueError(
            f"{gene}: incorrect Clade B membership"
        )

    if (ids_a | ids_b) & EXCLUDED:

        raise ValueError(
            f"{gene}: excluded samples retained"
        )

    gene_results[gene] = (

        records_a,

        records_b

    )

    summary_rows.append({

        "Gene": gene,

        "Total_input_samples": len(records),

        "Clade_A_samples": len(records_a),

        "Clade_B_samples": len(records_b),

        "Missing_A_samples":
            len(CAUDATUM_A - ids_a),

        "Missing_B_samples":
            len(CAUDATUM_B - ids_b),

        "Recovered_samples":
            ";".join(sorted(recovered)),

        "Excluded_samples":
            ";".join(sorted(excluded_gene_samples)),

        "Unassigned_samples":
            ";".join(sorted(unassigned_gene_samples))

    })

    print(

        f"{gene:<15} "

        f"A={len(records_a):3d}  "

        f"B={len(records_b):3d}  "

        f"Recovered={len(recovered):3d}  "

        f"Excluded={len(excluded_gene_samples):3d}"

    )

    if recovered:

        print(
            "    Recovered:",
            ", ".join(sorted(recovered))
        )


# ============================================================
# CHECK UNASSIGNED PROTEIN SAMPLES
# ============================================================

if all_unassigned:

    raise ValueError(
        "Unassigned protein samples found: "
        f"{sorted(all_unassigned)}"
    )


# ============================================================
# SAMPLE COVERAGE ACROSS ALL GENES
# ============================================================

observed_a = set(sample_genes_a)

observed_b = set(sample_genes_b)

missing_a = CAUDATUM_A - observed_a

missing_b = CAUDATUM_B - observed_b


# ============================================================
# CREATE OUTPUT DIRECTORIES
# ============================================================

OUT_A.mkdir(
    parents=True,
    exist_ok=True
)

OUT_B.mkdir(
    parents=True,
    exist_ok=True
)


# ============================================================
# WRITE SEGREGATED PROTEIN FASTAS
# ============================================================

written_a = 0

written_b = 0

for gene, result in gene_results.items():

    records_a, records_b = result

    if records_a:

        outfile_a = (
            OUT_A /
            f"{gene}.faa"
        )

        SeqIO.write(
            records_a,
            str(outfile_a),
            "fasta"
        )

        written_a += 1

    if records_b:

        outfile_b = (
            OUT_B /
            f"{gene}.faa"
        )

        SeqIO.write(
            records_b,
            str(outfile_b),
            "fasta"
        )

        written_b += 1


# ============================================================
# VALIDATE WRITTEN FASTAS
# ============================================================

for folder, expected in [

    (OUT_A, CAUDATUM_A),

    (OUT_B, CAUDATUM_B)

]:

    for fasta in folder.glob("*.faa"):

        records = list(
            SeqIO.parse(
                str(fasta),
                "fasta"
            )
        )

        ids = [

            clean_sample_name(r.id)

            for r in records

        ]

        if len(ids) != len(set(ids)):

            raise ValueError(
                f"Duplicate samples in output: {fasta}"
            )

        incorrect = set(ids) - expected

        if incorrect:

            raise ValueError(
                f"Incorrect output membership in {fasta}: "
                f"{incorrect}"
            )


# ============================================================
# SAVE PER-GENE SUMMARY
# ============================================================

fields = [

    "Gene",

    "Total_input_samples",

    "Clade_A_samples",

    "Clade_B_samples",

    "Missing_A_samples",

    "Missing_B_samples",

    "Recovered_samples",

    "Excluded_samples",

    "Unassigned_samples"

]

with open(
    SUMMARY_FILE,
    "w",
    newline=""
) as out:

    writer = csv.DictWriter(

        out,

        fieldnames=fields,

        delimiter="\t"

    )

    writer.writeheader()

    writer.writerows(summary_rows)


# ============================================================
# SAVE PER-SAMPLE GENE COUNTS
# ============================================================

with open(
    SAMPLE_SUMMARY_FILE,
    "w",
    newline=""
) as out:

    writer = csv.writer(
        out,
        delimiter="\t"
    )

    writer.writerow([

        "Sample",

        "Clade",

        "Number_of_genes",

        "Genes",

        "Status"

    ])

    for clade, expected, sample_genes in [

        ("A", CAUDATUM_A, sample_genes_a),

        ("B", CAUDATUM_B, sample_genes_b)

    ]:

        for sample in sorted(expected):

            gene_set = sample_genes.get(
                sample,
                set()
            )

            writer.writerow([

                sample,

                clade,

                len(gene_set),

                ";".join(sorted(gene_set)),

                "present" if gene_set else "missing"

            ])


# ============================================================
# SAVE MISSING SAMPLE REPORT
# ============================================================

with open(
    MISSING_FILE,
    "w",
    newline=""
) as out:

    writer = csv.writer(
        out,
        delimiter="\t"
    )

    writer.writerow([

        "Sample",

        "Clade",

        "Status"

    ])

    for sample in sorted(missing_a):

        writer.writerow([

            sample,

            "A",

            "no_protein_sequences"

        ])

    for sample in sorted(missing_b):

        writer.writerow([

            sample,

            "B",

            "no_protein_sequences"

        ])


# ============================================================
# FINAL SUMMARY
# ============================================================

print("\n" + "=" * 100)

print("FINAL PROTEIN FASTA SUMMARY")

print("=" * 100)

print("CLADE A")

print("Expected samples :", len(CAUDATUM_A))

print("Observed samples :", len(observed_a))

print("Gene FASTA files :", written_a)

print("Missing samples  :", sorted(missing_a))

print()

print("CLADE B")

print("Expected samples :", len(CAUDATUM_B))

print("Observed samples :", len(observed_b))

print("Gene FASTA files :", written_b)

print("Missing samples  :", sorted(missing_b))

print()

print(
    "Total expected samples:",
    len(CAUDATUM_A) + len(CAUDATUM_B)
)

print(
    "Total observed samples:",
    len(observed_a) + len(observed_b)
)

print(
    "WL5-7B protein genes:",
    len(sample_genes_b.get("WL5-7B", set()))
)

print(
    "C139 protein genes:",
    len(sample_genes_b.get("C139", set()))
)

print()

print("Clade A output:", OUT_A)

print("Clade B output:", OUT_B)

print("Gene summary  :", SUMMARY_FILE)

print("Sample summary:", SAMPLE_SUMMARY_FILE)

print("Missing report:", MISSING_FILE)

print("=" * 100)

if missing_a or missing_b:

    print(
        "[WARNING] Some genome samples have "
        "no available protein sequences."
    )

    print(
        "Check the missing sample report "
        "before downstream analysis."
    )

    raise SystemExit(1)

print("CAUDATUM GENE FASTA SEGREGATION COMPLETE")

print("=" * 100)
