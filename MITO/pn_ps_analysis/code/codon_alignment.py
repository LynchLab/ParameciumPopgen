#!/usr/bin/env python3

from pathlib import Path
from collections import defaultdict, Counter

from Bio import SeqIO
from Bio.Seq import Seq


# ============================================================
# CONFIGURATION
# ============================================================

BASE = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification"
)

SPECIES_ROOT = BASE / "pn_ps_new/new_pnps_rev"

NUC_DIR = BASE / "nucleotide_orf"

PROTEIN_ALIGNMENT_DIR = "mafft_aligned"

CODON_ALIGNMENT_DIR = "codon_alignment"

GENETIC_CODE = 4

STOP_CODONS = {"TAA", "TAG"}


# ============================================================
# SPECIES AND CLADES
# ============================================================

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
# PARSE NUCLEOTIDE FASTA FILENAMES
# ============================================================

def parse_sample_species_gene(filename):

    """
    Accept both:

    sample__species_gene.fna
        -> sample, species, gene

    sample_gene.fna
        -> sample, "", gene

    Examples:

    WCL_2-4__caudatum_cox1.fna
        -> WCL_2-4, caudatum, cox1

    caudatum_43c3d_cox1.fna
        -> caudatum_43c3d, "", cox1
    """

    if not filename.endswith(".fna"):

        return None, None, None

    stem = filename[:-4]

    if "__" in stem:

        sample, rest = stem.split("__", 1)

        if "_" in rest:

            species, gene = rest.split("_", 1)

        else:

            species = ""

            gene = rest

        return sample, species, gene

    else:

        if "_" not in stem:

            return None, None, None

        sample, gene = stem.rsplit("_", 1)

        return sample, "", gene


# ============================================================
# CLEAN NUCLEOTIDE SEQUENCES
# ============================================================

def clean_nuc(seq, sample_name, gene):

    """
    Retain the original cleaning methodology:

    1. Convert to uppercase.
    2. Replace U with T.
    3. Remove gaps and whitespace.
    4. Trim incomplete terminal codons.
    5. Append TAA if a terminal stop is missing.
    """

    s = (
        str(seq)
        .upper()
        .replace("U", "T")
        .replace("-", "")
    )

    s = "".join(s.split())

    if not s:

        raise ValueError(
            "Empty nucleotide sequence: {}:{}".format(
                sample_name,
                gene
            )
        )

    rem = len(s) % 3

    if rem != 0:

        print(
            "[WARN] {}:{} nucleotide length {} "
            "not divisible by 3; trimming {} bases".format(
                sample_name,
                gene,
                len(s),
                rem
            )
        )

        s = s[:len(s) - rem]

    last = s[-3:] if len(s) >= 3 else ""

    if last not in STOP_CODONS:

        print(
            "[INFO] {}:{} missing terminal stop "
            "({}); appending TAA".format(
                sample_name,
                gene,
                last or "NA"
            )
        )

        s += "TAA"

    return s


# ============================================================
# READ GLOBAL NUCLEOTIDE ORFS
# ============================================================

def read_nuc_dict(nuc_dir):

    """
    Build nucleotide dictionaries using complete sample IDs.

    Examples:

    nuc_dict["WCL_2-4__caudatum"]["cox1"]

    nuc_dict["caudatum_43c3d"]["cox1"]

    This avoids mixing samples from different species
    that might have identical short sample names.
    """

    nuc_dict = defaultdict(dict)

    total_files = 0

    duplicate_files = 0

    failed_files = 0

    sample_folders = sorted(

        p for p in nuc_dir.iterdir()

        if p.is_dir()

    )

    for sample_folder in sample_folders:

        for fna in sorted(sample_folder.glob("*.fna")):

            sample, species, gene = (
                parse_sample_species_gene(fna.name)
            )

            if sample is None:

                print(
                    "[WARN] Unparsable filename:",
                    fna.name
                )

                failed_files += 1

                continue

            if species:

                sample_id = "{}__{}".format(
                    sample,
                    species
                )

            else:

                sample_id = sample

            try:

                rec = SeqIO.read(
                    str(fna),
                    "fasta"
                )

                seq = clean_nuc(
                    rec.seq,
                    sample_id,
                    gene
                )

                if gene in nuc_dict[sample_id]:

                    previous = nuc_dict[sample_id][gene]

                    if previous != seq:

                        raise ValueError(
                            "Conflicting nucleotide sequences "
                            "for {}:{}".format(
                                sample_id,
                                gene
                            )
                        )

                    duplicate_files += 1

                    continue

                nuc_dict[sample_id][gene] = seq

                total_files += 1

            except Exception as e:

                print(
                    "[ERROR] {}: {}".format(
                        fna,
                        e
                    )
                )

                failed_files += 1

    print("\n" + "=" * 80)

    print("NUCLEOTIDE ORF SUMMARY")

    print("=" * 80)

    print("Sample folders       :", len(sample_folders))

    print("Samples loaded       :", len(nuc_dict))

    print("Nucleotide ORFs      :", total_files)

    print("Identical duplicates :", duplicate_files)

    print("Failed files         :", failed_files)

    return nuc_dict


# ============================================================
# CREATE SAMPLE NAME LOOKUP
# ============================================================

def build_sample_lookup(nuc_dict):

    """
    Map short sample names to complete nucleotide IDs.

    Short-name matching is permitted only when unique.
    """

    lookup = defaultdict(set)

    for sample_id in nuc_dict:

        short_name = sample_id.split("__")[0]

        lookup[short_name].add(sample_id)

    return lookup


# ============================================================
# FIND CORRESPONDING NUCLEOTIDE SEQUENCE
# ============================================================

def find_nucleotide(
    header,
    gene,
    nuc_dict,
    sample_lookup
):

    # First try the complete protein sequence ID.

    if (
        header in nuc_dict
        and gene in nuc_dict[header]
    ):

        return nuc_dict[header][gene]


    # Fallback to the short sample ID.

    short_name = header.split("__")[0]

    matches = []

    for sample_id in sample_lookup.get(
        short_name,
        set()
    ):

        if gene not in nuc_dict[sample_id]:

            continue

        # Do not match explicitly different species.

        if "__" in header and "__" in sample_id:

            header_species = header.split("__", 1)[1]

            nuc_species = sample_id.split("__", 1)[1]

            if header_species != nuc_species:

                continue

        matches.append(sample_id)

    if len(matches) == 1:

        return nuc_dict[matches[0]][gene]

    if len(matches) > 1:

        raise ValueError(
            "Ambiguous nucleotide match for {}:{}".format(
                header,
                gene
            )
        )

    return None


# ============================================================
# PROJECT PROTEIN ALIGNMENT ONTO NUCLEOTIDE CODONS
# ============================================================

def protein_to_codon_aln(
    prot_seq,
    nuc_seq,
    sample_id,
    gene
):

    """
    Each amino acid consumes one nucleotide codon.

    Protein alignment gap:
        - -> ---

    Terminal stop codon:
        Reserved and appended at the end.

    Expected codon alignment length:

        3 * protein alignment length + 3
    """

    protein = str(prot_seq).upper()

    codons = [

        nuc_seq[i:i + 3]

        for i in range(0, len(nuc_seq), 3)

    ]

    terminal_stop = codons[-1]

    coding_codons = codons[:-1]

    ungapped_protein = protein.replace("-", "")

    # MAFFT protein inputs normally exclude terminal stops.

    if "*" in ungapped_protein:

        raise ValueError(
            "Stop symbol present in protein alignment: "
            "{}:{}".format(sample_id, gene)
        )

    n_protein = len(ungapped_protein)

    n_codons = len(coding_codons)


    # ========================================================
    # VALIDATE PROTEIN AND NUCLEOTIDE LENGTHS
    # ========================================================

    if n_protein != n_codons:

        raise ValueError(
            "{}:{} protein length={} aa, "
            "nucleotide coding length={} codons".format(
                sample_id,
                gene,
                n_protein,
                n_codons
            )
        )


    # ========================================================
    # VALIDATE TRANSLATION
    # ========================================================

    coding_nuc = "".join(coding_codons)

    translated = str(

        Seq(coding_nuc).translate(
            table=GENETIC_CODE
        )

    )

    mismatches = []

    for pos, (aa, translated_aa) in enumerate(

        zip(ungapped_protein, translated),

        start=1

    ):

        # Ambiguous amino acids cannot be checked exactly.

        if aa in {"X", "B", "Z", "J", "?"}:

            continue

        if translated_aa == "X":

            continue

        # Allow alternative initiation codons at first site.

        if pos == 1 and aa == "M":

            first_codon = coding_codons[0]

            from Bio.Data import CodonTable

            start_codons = (

                CodonTable.unambiguous_dna_by_id[
                    GENETIC_CODE
                ].start_codons

            )

            if first_codon in start_codons:

                continue

        if aa != translated_aa:

            mismatches.append(
                (pos, aa, translated_aa)
            )

    if mismatches:

        preview = ", ".join(

            "{}:{}>{}".format(pos, aa, translated_aa)

            for pos, aa, translated_aa in mismatches[:10]

        )

        raise ValueError(
            "{}:{} has {} translation mismatches: {}".format(
                sample_id,
                gene,
                len(mismatches),
                preview
            )
        )


    # ========================================================
    # PROJECT CODONS
    # ========================================================

    out = []

    ci = 0

    for aa in protein:

        if aa == "-":

            out.append("---")

        else:

            out.append(coding_codons[ci])

            ci += 1

    if ci != len(coding_codons):

        raise ValueError(
            "Not all nucleotide codons consumed: "
            "{}:{}".format(sample_id, gene)
        )


    # Append terminal stop codon.

    out.append(terminal_stop)

    codon_alignment = "".join(out)

    expected_length = (

        len(protein) * 3 + 3

    )

    if len(codon_alignment) != expected_length:

        raise ValueError(
            "Incorrect codon alignment length: "
            "{}:{}".format(sample_id, gene)
        )

    return codon_alignment


# ============================================================
# VALIDATE CODON ALIGNMENT
# ============================================================

def validate_codon_alignment(
    path_fna,
    expected_n,
    expected_length
):

    records = list(

        SeqIO.parse(
            str(path_fna),
            "fasta"
        )

    )

    bad_len = []

    bad_stop = []

    bad_gap = []

    all_gap = []

    if len(records) != expected_n:

        raise ValueError(
            "Incorrect sequence count in {}".format(
                path_fna
            )
        )

    ids = [

        rec.id

        for rec in records

    ]

    if len(ids) != len(set(ids)):

        raise ValueError(
            "Duplicate sequence IDs in {}".format(
                path_fna
            )
        )

    for rec in records:

        seq = str(rec.seq).upper()

        if len(seq) != expected_length:

            bad_len.append(rec.id)

        if len(seq) % 3 != 0:

            bad_len.append(rec.id)

        if set(seq) == {"-"}:

            all_gap.append(rec.id)

            continue

        last = seq[-3:]

        if last not in STOP_CODONS:

            bad_stop.append(
                (rec.id, last)
            )

        for i in range(0, len(seq), 3):

            codon = seq[i:i + 3]

            if "-" in codon and codon != "---":

                bad_gap.append(
                    (rec.id, i + 1, codon)
                )

    if bad_len or bad_stop or bad_gap:

        raise ValueError(
            "{} validation failed: "
            "bad length={}, bad stop={}, "
            "partial codon gaps={}".format(
                path_fna.name,
                len(bad_len),
                len(bad_stop),
                len(bad_gap)
            )
        )

    print(
        "[CHECK] {} | Sequences={} | "
        "Length={} bp | All-gap rows={}".format(
            path_fna.name,
            len(records),
            expected_length,
            len(all_gap)
        )
    )

    return len(all_gap)


# ============================================================
# PROCESS ONE GENE
# ============================================================

def process_gene(
    species,
    prot_path,
    out_dir,
    nuc_dict,
    sample_lookup,
    issue_rows
):

    gene = prot_path.name.replace(
        "_aligned.faa",
        ""
    )

    out_path = (
        out_dir /
        "{}_codon_aligned.fna".format(gene)
    )

    temp_path = (
        out_dir /
        "{}_codon_aligned.fna.tmp".format(gene)
    )

    protein_records = list(

        SeqIO.parse(
            str(prot_path),
            "fasta"
        )

    )

    if not protein_records:

        raise ValueError(
            "Empty protein alignment: {}".format(
                prot_path
            )
        )

    protein_lengths = {

        len(rec.seq)

        for rec in protein_records

    }

    if len(protein_lengths) != 1:

        raise ValueError(
            "Unequal protein alignment lengths: {}".format(
                prot_path
            )
        )

    protein_length = next(
        iter(protein_lengths)
    )

    expected_length = (

        protein_length * 3 + 3

    )

    codon_records = []

    n_success = 0

    n_missing = 0

    n_mismatch = 0


    # ========================================================
    # PROCESS EACH SAMPLE
    # ========================================================

    for rec in protein_records:

        header = rec.id

        try:

            nuc_seq = find_nucleotide(
                header,
                gene,
                nuc_dict,
                sample_lookup
            )

            if nuc_seq is None:

                n_missing += 1

                message = "Missing nucleotide ORF"

                print(
                    "[MISSING] {}:{}:{}".format(
                        species,
                        gene,
                        header
                    )
                )

                issue_rows.append({

                    "Species": species,

                    "Gene": gene,

                    "Sample": header,

                    "Status": "missing_nucleotide",

                    "Reason": message

                })

                codon_seq = "-" * expected_length

            else:

                codon_seq = protein_to_codon_aln(
                    rec.seq,
                    nuc_seq,
                    header,
                    gene
                )

                n_success += 1

        except Exception as e:

            n_mismatch += 1

            print(
                "[MISMATCH] {}:{}:{}: {}".format(
                    species,
                    gene,
                    header,
                    e
                )
            )

            issue_rows.append({

                "Species": species,

                "Gene": gene,

                "Sample": header,

                "Status": "projection_failed",

                "Reason": str(e)

            })

            # Preserve the sample ID but mask invalid sequence.

            codon_seq = "-" * expected_length

        rec.seq = Seq(codon_seq)

        codon_records.append(rec)


    # ========================================================
    # SAVE CODON ALIGNMENT
    # ========================================================

    try:

        SeqIO.write(
            codon_records,
            str(temp_path),
            "fasta"
        )

        n_all_gap = validate_codon_alignment(
            temp_path,
            len(protein_records),
            expected_length
        )

        temp_path.replace(out_path)

    except Exception:

        if temp_path.exists():

            temp_path.unlink()

        raise

    print(
        "[SAVED] {:<15} Total={} Valid={} "
        "Missing={} Mismatch={} Length={} bp".format(
            gene,
            len(protein_records),
            n_success,
            n_missing,
            n_mismatch,
            expected_length
        )
    )

    return {

        "Species": species,

        "Gene": gene,

        "Total_samples": len(protein_records),

        "Valid_samples": n_success,

        "Missing_nucleotide": n_missing,

        "Projection_mismatch": n_mismatch,

        "All_gap_samples": n_all_gap,

        "Protein_alignment_length": protein_length,

        "Codon_alignment_length": expected_length

    }


# ============================================================
# PROCESS ONE SPECIES OR CLADE
# ============================================================

def process_species(
    species_dir,
    nuc_dict,
    sample_lookup,
    summary_rows,
    issue_rows,
    failed_genes
):

    species = species_dir.name

    prot_dir = (

        species_dir /
        PROTEIN_ALIGNMENT_DIR

    )

    if not prot_dir.is_dir():

        print(
            "[ERROR] Missing protein alignment directory:",
            prot_dir
        )

        failed_genes.append(

            (species, "ALL", "Missing alignment directory")

        )

        return

    out_dir = (

        species_dir /
        CODON_ALIGNMENT_DIR

    )

    out_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    prot_files = sorted(

        prot_dir.glob("*_aligned.faa")

    )

    if not prot_files:

        print(
            "[ERROR] No aligned protein files in",
            prot_dir
        )

        failed_genes.append(

            (species, "ALL", "No aligned protein files")

        )

        return

    print("\n" + "=" * 100)

    print("PROCESSING:", species)

    print("=" * 100)

    print("Input directory :", prot_dir)

    print("Output directory:", out_dir)

    print("Genes found     :", len(prot_files))

    for prot_path in prot_files:

        try:

            row = process_gene(
                species,
                prot_path,
                out_dir,
                nuc_dict,
                sample_lookup,
                issue_rows
            )

            summary_rows.append(row)

        except Exception as e:

            print(
                "[FAILED] {}:{}: {}".format(
                    species,
                    prot_path.name,
                    e
                )
            )

            failed_genes.append(

                (
                    species,
                    prot_path.name,
                    str(e)
                )

            )


# ============================================================
# WRITE TSV FILE
# ============================================================

def write_tsv(
    outfile,
    columns,
    rows
):

    with open(str(outfile), "w") as out:

        out.write(
            "\t".join(columns) + "\n"
        )

        for row in rows:

            values = [

                str(row.get(col, ""))
                .replace("\t", " ")
                .replace("\n", " ")

                for col in columns

            ]

            out.write(
                "\t".join(values) + "\n"
            )


# ============================================================
# MAIN
# ============================================================

def main():

    if not SPECIES_ROOT.is_dir():

        raise SystemExit(
            "Missing species root: {}".format(
                SPECIES_ROOT
            )
        )

    if not NUC_DIR.is_dir():

        raise SystemExit(
            "Missing nucleotide ORF directory: {}".format(
                NUC_DIR
            )
        )

    print("=" * 100)

    print("PROTEIN-GUIDED CODON ALIGNMENT")

    print("=" * 100)

    print("Species root :", SPECIES_ROOT)

    print("Nucleotide ORF:", NUC_DIR)

    print("Genetic code :", GENETIC_CODE)

    print("\nReading nucleotide sequences ...")

    nuc_dict = read_nuc_dict(NUC_DIR)

    if not nuc_dict:

        raise SystemExit(
            "No nucleotide ORFs successfully loaded"
        )

    sample_lookup = build_sample_lookup(
        nuc_dict
    )

    summary_rows = []

    issue_rows = []

    failed_genes = []


    # ========================================================
    # PROCESS ALL 14 DATASETS
    # ========================================================

    for species in SPECIES:

        species_dir = (

            SPECIES_ROOT /
            species

        )

        if not species_dir.is_dir():

            print(
                "[MISSING SPECIES]",
                species_dir
            )

            failed_genes.append(

                (
                    species,
                    "ALL",
                    "Missing species directory"
                )

            )

            continue

        process_species(
            species_dir,
            nuc_dict,
            sample_lookup,
            summary_rows,
            issue_rows,
            failed_genes
        )


    # ========================================================
    # SAVE COMBINED SUMMARY
    # ========================================================

    summary_file = (

        SPECIES_ROOT /
        "codon_alignment_summary.tsv"

    )

    summary_columns = [

        "Species",

        "Gene",

        "Total_samples",

        "Valid_samples",

        "Missing_nucleotide",

        "Projection_mismatch",

        "All_gap_samples",

        "Protein_alignment_length",

        "Codon_alignment_length"

    ]

    write_tsv(
        summary_file,
        summary_columns,
        summary_rows
    )


    # ========================================================
    # SAVE SAMPLE-LEVEL ISSUES
    # ========================================================

    issue_file = (

        SPECIES_ROOT /
        "codon_alignment_sample_issues.tsv"

    )

    issue_columns = [

        "Species",

        "Gene",

        "Sample",

        "Status",

        "Reason"

    ]

    write_tsv(
        issue_file,
        issue_columns,
        issue_rows
    )


    # ========================================================
    # SAVE FAILED GENES
    # ========================================================

    failed_file = (

        SPECIES_ROOT /
        "codon_alignment_failed_genes.tsv"

    )

    failed_rows = [

        {

            "Species": species,

            "Gene": gene,

            "Reason": reason

        }

        for species, gene, reason in failed_genes

    ]

    write_tsv(
        failed_file,
        ["Species", "Gene", "Reason"],
        failed_rows
    )


    # ========================================================
    # FINAL SUMMARY
    # ========================================================

    print("\n" + "=" * 110)

    print("FINAL CODON ALIGNMENT SUMMARY")

    print("=" * 110)

    print(

        "{:<25} {:>8} {:>12} {:>12} {:>12}".format(

            "Species",

            "Genes",

            "Valid ORFs",

            "Missing ORFs",

            "Mismatches"

        )

    )

    print("-" * 80)

    for species in SPECIES:

        rows = [

            row

            for row in summary_rows

            if row["Species"] == species

        ]

        print(

            "{:<25} {:>8} {:>12} {:>12} {:>12}".format(

                species,

                len(rows),

                sum(
                    row["Valid_samples"]
                    for row in rows
                ),

                sum(
                    row["Missing_nucleotide"]
                    for row in rows
                ),

                sum(
                    row["Projection_mismatch"]
                    for row in rows
                )

            )

        )

    print("-" * 80)

    print(
        "Total genes processed:",
        len(summary_rows)
    )

    print(
        "Total valid ORFs:",
        sum(
            row["Valid_samples"]
            for row in summary_rows
        )
    )

    print(
        "Total missing ORFs:",
        sum(
            row["Missing_nucleotide"]
            for row in summary_rows
        )
    )

    print(
        "Total projection mismatches:",
        sum(
            row["Projection_mismatch"]
            for row in summary_rows
        )
    )

    print(
        "Total failed genes:",
        len(failed_genes)
    )

    print("\nSummary:", summary_file)

    print("Sample issues:", issue_file)

    print("Failed genes:", failed_file)

    if failed_genes:

        print("\nCompleted with gene-level failures.")

        raise SystemExit(1)

    if issue_rows:

        print(
            "\nCompleted with sample-level issues. "
            "Review the issue report before calculating pN/pS."
        )

    else:

        print("\nALL CODON ALIGNMENTS COMPLETED")

    print("=" * 110)


if __name__ == "__main__":

    main()
