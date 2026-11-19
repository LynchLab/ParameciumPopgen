#!/usr/bin/env python3

import re
from pathlib import Path
from collections import Counter

import pandas as pd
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

BASE_RAW_DIR = BASE / "raw_fasta"

BASE_REF_DIR = BASE / "reference_annotation"

REF_ANNOT_FILE = (
    BASE_REF_DIR / "reference_annotation.tsv"
)


# ============================================================
# OUTPUT DIRECTORY
# ============================================================

OUT_ROOT = BASE_REF_DIR / "clade_revision_corrected"

OUT_ROOT.mkdir(parents=True, exist_ok=True)


# ============================================================
# DATASET CONFIGURATION
# ============================================================

DATASETS = {

    "biaurelia": {
        "species": "biaurelia",
        "raw_dir": "biaurelia_fasta",
        "aln_dir": "biaurelia_fasta",
        "reference": None,
        "expected_n": 33,
    },

    "bursaria": {
        "species": "bursaria",
        "raw_dir": "bursaria_fasta",
        "aln_dir": "bursaria_fasta",
        "reference": None,
        "expected_n": 34,
    },

    "caud_A": {
        "species": "caudatum",
        "raw_dir": "caudatum_fasta",
        "aln_dir": "caud_A",
        "reference": "WCL_2-4__caudatum",
        "expected_n": 35,
    },

    "caud_B": {
        "species": "caudatum",
        "raw_dir": "caudatum_fasta",
        "aln_dir": "caud_B",
        "reference": "caudatum_43c3d",
        "expected_n": 30,
    },

    "multi": {
        "species": "multi",
        "raw_dir": "multi_fasta",
        "aln_dir": "multi_fasta",
        "reference": None,
        "expected_n": 8,
    },

    "pfoki": {
        "species": "pfoki",
        "raw_dir": "pfoki_fasta",
        "aln_dir": "pfoki_fasta",
        "reference": None,
        "expected_n": 38,
    },

    "pquin": {
        "species": "pquin",
        "raw_dir": "pquin_fasta",
        "aln_dir": "pquin_fasta",
        "reference": None,
        "expected_n": 10,
    },

    "prima_A": {
        "species": "primaurelia",
        "raw_dir": "primaurelia_fasta",
        "aln_dir": "prima_A",
        "reference": "C124__primaurelia",
        "expected_n": 23,
    },

    "prima_B": {
        "species": "primaurelia",
        "raw_dir": "primaurelia_fasta",
        "aln_dir": "prima_B",
        "reference": "LP7-1__primaurelia",
        "expected_n": 27,
    },

    "quadecaurelia": {
        "species": "quadecaurelia",
        "raw_dir": "quadecaurelia_fasta",
        "aln_dir": "quadecaurelia_fasta",
        "reference": None,
        "expected_n": 2,
    },

    "sexaurelia": {
        "species": "sexaurelia",
        "raw_dir": "sexaurelia_fasta",
        "aln_dir": "sexaurelia_fasta",
        "reference": None,
        "expected_n": 18,
    },

    "tetraurelia": {
        "species": "tetraurelia",
        "raw_dir": "tetraurelia_fasta",
        "aln_dir": "tetraurelia_fasta",
        "reference": None,
        "expected_n": 24,
    },

    "triaurelia": {
        "species": "triaurelia",
        "raw_dir": "triaurelia_fasta",
        "aln_dir": "triaurelia_fasta",
        "reference": None,
        "expected_n": 13,
    },

    "tribursaria": {
        "species": "tribursaria",
        "raw_dir": "tribursaria_fasta",
        "aln_dir": "tribursaria_fasta",
        "reference": None,
        "expected_n": 8,
    },
}


# ============================================================
# REFERENCE ALIGNMENT ID OVERRIDES
# ============================================================

ALIGNMENT_REF_ID_OVERRIDE = {

    "biaurelia": "mito_biau_14",

}


CATEGORIES = [
    "protein_coding",
    "rRNA",
    "tRNA",
    "intergenic"
]


# ============================================================
# HELPER FUNCTIONS
# ============================================================

def clean_name(value):

    value = str(value).strip()

    value = re.sub(
        r"[^A-Za-z0-9_.-]+",
        "_",
        value
    )

    return value.strip("_")


def normalize_sample(value):

    value = str(value).strip()

    if value.endswith("_orf"):
        value = value[:-4]

    return value


def canonical_sample(value, species):

    value = normalize_sample(value)

    suffix = f"__{species}"

    if value.endswith(suffix):
        value = value[:-len(suffix)]

    return value


def reverse_complement(seq):

    return str(
        Seq(seq).reverse_complement()
    )


def gene_class(gene, feature_type):

    gene = str(gene).lower()

    feature = str(feature_type).lower()

    if "trna" in gene or "trna" in feature:
        return "tRNA"

    if "rrna" in gene or "rrna" in feature:
        return "rRNA"

    return "protein_coding"


# ============================================================
# READ ANNOTATION FILE
# ============================================================

def read_annotation():

    with open(REF_ANNOT_FILE) as f:
        header = f.readline()

    if "\t" in header:
        sep = "\t"

    elif "," in header:
        sep = ","

    else:
        sep = r"\s+"

    df = pd.read_csv(
        REF_ANNOT_FILE,
        sep=sep,
        engine="python"
    )

    df.columns = df.columns.str.strip()

    required = {
        "species",
        "sample",
        "gene_name",
        "start",
        "end",
        "strand",
        "feature_type"
    }

    missing = required - set(df.columns)

    if missing:

        raise ValueError(
            f"Missing annotation columns: "
            f"{sorted(missing)}"
        )

    df["species"] = (
        df["species"].astype(str).str.strip()
    )

    df["sample"] = (
        df["sample"].astype(str).str.strip()
    )

    df["normalized_sample"] = (
        df["sample"].apply(normalize_sample)
    )

    df = df.rename(columns={
        "gene_name": "gene",
        "start": "gene_start",
        "end": "gene_stop"
    })

    for col in ["gene_start", "gene_stop"]:

        df[col] = pd.to_numeric(
            df[col],
            errors="coerce"
        )

    df["strand"] = (
        df["strand"].astype(str).str.strip()
    )

    return df


# ============================================================
# FIND WHOLE-GENOME ALIGNMENT
# ============================================================

def find_alignment(config):

    aln_dir = (
        BASE_RAW_DIR /
        config["aln_dir"] /
        "oriented_like_reference" /
        "mafft"
    )

    files = sorted(
        aln_dir.glob("*oriented_aligned.fasta")
    )

    if len(files) != 1:

        raise ValueError(
            f"Expected exactly one whole-genome "
            f"alignment in {aln_dir}; "
            f"found {len(files)}"
        )

    return files[0]


# ============================================================
# READ ALIGNMENT
# ============================================================

def read_alignment(alignment_file):

    records = list(
        SeqIO.parse(
            str(alignment_file),
            "fasta"
        )
    )

    if not records:

        raise ValueError(
            f"Empty alignment: {alignment_file}"
        )

    ids = [
        record.id for record in records
    ]

    if len(ids) != len(set(ids)):

        raise ValueError(
            "Duplicate sequence IDs in alignment"
        )

    seqs = {
        record.id: str(record.seq).upper()
        for record in records
    }

    lengths = {
        len(seq) for seq in seqs.values()
    }

    if len(lengths) != 1:

        raise ValueError(
            "Sequences have different alignment lengths"
        )

    return seqs


# ============================================================
# SELECT CLADE-SPECIFIC REFERENCE
# ============================================================

def select_reference(
    dataset,
    config,
    annotation,
    seqs
):

    species = config["species"]

    sdf = annotation[
        annotation["species"] == species
    ].copy()

    if sdf.empty:

        raise ValueError(
            f"No annotation found for {species}"
        )

    sdf["canonical_sample"] = (
        sdf["normalized_sample"].apply(
            lambda x: canonical_sample(x, species)
        )
    )

    samples = sorted(
        sdf["normalized_sample"].unique()
    )

    requested = config.get("reference")

    # --------------------------------------------------------
    # Explicit reference
    # --------------------------------------------------------

    if requested is not None:

        target = canonical_sample(
            requested,
            species
        )

        candidates = sdf[
            sdf["canonical_sample"] == target
        ]

    # --------------------------------------------------------
    # Optional prefix-based reference selection
    # --------------------------------------------------------

    elif config.get("reference_prefix"):

        prefix = config["reference_prefix"]

        alignment_samples = {
            canonical_sample(sid, species)
            for sid in seqs
        }

        candidates = sdf[
            sdf["canonical_sample"].str.startswith(prefix)
            &
            sdf["canonical_sample"].isin(alignment_samples)
        ]

    # --------------------------------------------------------
    # Existing reference for other species
    # --------------------------------------------------------

    else:

        candidates = sdf.copy()

    references = sorted(
        candidates["normalized_sample"].unique()
    )

    if len(references) != 1:

        print(
            "Available annotation samples:",
            samples
        )

        print(
            "Candidate references:",
            references
        )

        raise ValueError(
            f"{dataset}: expected exactly one "
            "annotated reference sample. "
            "Specify the exact reference in DATASETS."
        )

    reference = references[0]

    ref_ann = candidates[
        candidates["normalized_sample"] == reference
    ].copy()

    ref_ann = ref_ann.drop_duplicates(
        subset=[
            "gene",
            "gene_start",
            "gene_stop",
            "strand",
            "feature_type"
        ]
    )

    return reference, ref_ann


# ============================================================
# FIND ORIGINAL REFERENCE FASTA
# ============================================================

def find_reference_fasta(reference, config):

    raw_dir = (
        BASE_RAW_DIR /
        config["raw_dir"]
    )

    exact = raw_dir / f"{reference}.fasta"

    if exact.exists():
        return exact

    species = config["species"]

    canonical = canonical_sample(
        reference,
        species
    )

    files = [
        f for f in raw_dir.glob("*.fasta")
        if canonical_sample(
            f.stem,
            species
        ) == canonical
    ]

    if len(files) != 1:

        raise FileNotFoundError(
            f"Cannot uniquely identify original "
            f"reference FASTA for {reference}"
        )

    return files[0]


# ============================================================
# READ ORIGINAL REFERENCE SEQUENCE
# ============================================================

def read_reference(fasta_file):

    records = list(
        SeqIO.parse(
            str(fasta_file),
            "fasta"
        )
    )

    if len(records) != 1:

        raise ValueError(
            f"Expected a single reference sequence: "
            f"{fasta_file}"
        )

    record = records[0]

    sequence = str(record.seq).upper()

    if "-" in sequence:

        raise ValueError(
            "Original reference FASTA contains gaps"
        )

    return record.id, sequence


# ============================================================
# IDENTIFY REFERENCE IN ALIGNMENT
# ============================================================

def get_alignment_ref_id(
    dataset,
    reference,
    raw_ref_id,
    config,
    seqs
):

    override = ALIGNMENT_REF_ID_OVERRIDE.get(
        dataset
    )

    if override is not None:

        if override not in seqs:

            raise ValueError(
                f"Reference override {override} "
                "not found in alignment"
            )

        return override

    species = config["species"]

    targets = {
        canonical_sample(reference, species),
        canonical_sample(raw_ref_id, species)
    }

    candidates = [
        sid for sid in seqs
        if canonical_sample(sid, species) in targets
    ]

    if len(candidates) != 1:

        print("Available alignment IDs:")

        for sid in seqs:
            print("  ", sid)

        raise ValueError(
            f"{dataset}: reference {reference} "
            "not uniquely identified in alignment"
        )

    return candidates[0]


# ============================================================
# VALIDATE REFERENCE COORDINATES AND ORIENTATION
# ============================================================

def validate_reference(
    seqs,
    ref_id,
    ref_sequence
):

    aligned_ref = seqs[ref_id]

    ungapped_ref = aligned_ref.replace("-", "")

    # Reference orientation matches annotation

    if ungapped_ref == ref_sequence:

        return seqs

    # Reference orientation is reversed

    if reverse_complement(ungapped_ref) == ref_sequence:

        print(
            "[WARNING] Reference is reverse-complemented "
            "relative to annotation."
        )

        print(
            "[ACTION] Reorienting all aligned sequences "
            "to annotation coordinates."
        )

        return {
            sid: reverse_complement(seq)
            for sid, seq in seqs.items()
        }

    raise ValueError(
        "Ungapped aligned reference does not match "
        "the annotated reference sequence in either "
        "orientation. Cannot safely transfer coordinates."
    )


# ============================================================
# MAP REFERENCE POSITIONS TO ALIGNMENT COLUMNS
# ============================================================

def build_ref_mapping(aligned_ref):

    mapping = {}

    ref_pos = 0

    for aln_col, base in enumerate(aligned_ref):

        if base != "-":

            ref_pos += 1

            mapping[ref_pos] = aln_col

    return mapping


# ============================================================
# PREPARE REFERENCE ANNOTATION
# ============================================================

def prepare_annotation(df, genome_length):

    df = df.copy()

    df["start"] = df[
        ["gene_start", "gene_stop"]
    ].min(axis=1)

    df["end"] = df[
        ["gene_start", "gene_stop"]
    ].max(axis=1)

    invalid = (

        df["gene_start"].isna()

        |

        df["gene_stop"].isna()

        |

        (df["start"] < 1)

        |

        (df["end"] > genome_length)

        |

        (df["start"] % 1 != 0)

        |

        (df["end"] % 1 != 0)

        |

        (~df["strand"].isin(["+", "-"]))

    )

    if invalid.any():

        print(
            df.loc[invalid].to_string(index=False)
        )

        raise ValueError(
            "Invalid reference annotation coordinates "
            "or strand values."
        )

    df["start"] = df["start"].astype(int)

    df["end"] = df["end"].astype(int)

    df["feature_class"] = [
        gene_class(gene, feature)

        for gene, feature in zip(
            df["gene"],
            df["feature_type"]
        )
    ]

    df = df.sort_values(
        ["start", "end", "gene"]
    ).reset_index(drop=True)

    return df


# ============================================================
# BUILD POSITION-WISE ANNOTATION
# ============================================================

def build_position_annotation(
    dataset,
    ann,
    ref_sequence,
    outdir
):

    genome_length = len(ref_sequence)

    pos_classes = [
        set() for _ in range(genome_length)
    ]

    pos_genes = [
        set() for _ in range(genome_length)
    ]

    pos_strands = [
        set() for _ in range(genome_length)
    ]

    for _, row in ann.iterrows():

        gene = str(row["gene"])

        cls = row["feature_class"]

        strand = row["strand"]

        start = int(row["start"])

        end = int(row["end"])

        for pos in range(start, end + 1):

            idx = pos - 1

            pos_classes[idx].add(cls)

            pos_genes[idx].add(gene)

            pos_strands[idx].add(strand)

    # Unannotated reference positions are intergenic

    for idx in range(genome_length):

        if not pos_classes[idx]:

            pos_classes[idx].add("intergenic")

    position_df = pd.DataFrame({

        "position_1based":
            range(1, genome_length + 1),

        "base":
            list(ref_sequence),

        "feature_class":
            [";".join(sorted(x)) for x in pos_classes],

        "gene":
            [";".join(sorted(x)) for x in pos_genes],

        "strand":
            [";".join(sorted(x)) for x in pos_strands],

    })

    position_df.to_csv(
        outdir / f"{dataset}_position_annotation.tsv",
        sep="\t",
        index=False
    )

    counts = Counter(
        position_df["feature_class"]
    )

    summary = pd.DataFrame([

        {
            "category": category,
            "n_positions": n
        }

        for category, n in sorted(counts.items())

    ])

    summary.to_csv(
        outdir /
        f"{dataset}_position_annotation_summary.tsv",
        sep="\t",
        index=False
    )

    return position_df


# ============================================================
# SAVE EXTRACTED REGION FASTA
# ============================================================

def write_region(
    seqs,
    mapping,
    start,
    end,
    strand,
    outfile
):

    # Map only reference nucleotide positions.
    # Columns containing insertions relative to the
    # reference are not included.

    cols = [
        mapping[p]
        for p in range(start, end + 1)
    ]

    with open(outfile, "w") as out:

        for sid, seq in seqs.items():

            subseq = "".join(
                seq[col] for col in cols
            )

            if strand == "-":

                subseq = reverse_complement(subseq)

            out.write(f">{sid}\n")

            for i in range(0, len(subseq), 80):

                out.write(
                    subseq[i:i + 80] + "\n"
                )

    return len(cols)


# ============================================================
# EXTRACT PROTEIN-CODING AND RNA GENES
# ============================================================

def extract_genes(
    ann,
    seqs,
    mapping,
    region_dir
):

    rows = []

    gene_names = [
        clean_name(g)
        for g in ann["gene"]
    ]

    name_counts = Counter(gene_names)

    for _, row in ann.iterrows():

        gene = str(row["gene"])

        category = row["feature_class"]

        start = int(row["start"])

        end = int(row["end"])

        strand = row["strand"]

        name = clean_name(gene)

        # Avoid overwriting duplicated gene names

        if name_counts[name] > 1:

            name = f"{name}_{start}_{end}_{strand}"

        outfile = (
            region_dir /
            category /
            f"{name}.fasta"
        )

        if outfile.exists():

            raise ValueError(
                f"Duplicate region filename: {outfile}"
            )

        aln_length = write_region(
            seqs,
            mapping,
            start,
            end,
            strand,
            outfile
        )

        rows.append({

            "region_name": name,

            "region_type": category,

            "gene": gene,

            "strand": strand,

            "ref_start": start,

            "ref_end": end,

            "ref_length_bp": end - start + 1,

            "alignment_columns": aln_length,

            "n_sequences": len(seqs),

            "outfile": str(outfile)

        })

    return rows


# ============================================================
# EXTRACT INTERGENIC REGIONS
# ============================================================

def extract_intergenic(
    position_df,
    seqs,
    mapping,
    region_dir
):

    rows = []

    classes = (
        position_df["feature_class"].tolist()
    )

    genes = (
        position_df["gene"].tolist()
    )

    genome_length = len(classes)

    idx = 0

    while idx < genome_length:

        if classes[idx] != "intergenic":

            idx += 1

            continue

        start_idx = idx

        while (
            idx < genome_length
            and classes[idx] == "intergenic"
        ):

            idx += 1

        end_idx = idx - 1

        start = start_idx + 1

        end = end_idx + 1

        left_gene = (

            clean_name(genes[start_idx - 1])

            if start_idx > 0

            else "START"

        )

        right_gene = (

            clean_name(genes[idx])

            if idx < genome_length

            else "END"

        )

        region_name = (
            f"IG_{left_gene}__{right_gene}"
            f"_{start}_{end}"
        )

        outfile = (
            region_dir /
            "intergenic" /
            f"{region_name}.fasta"
        )

        aln_length = write_region(
            seqs,
            mapping,
            start,
            end,
            "+",
            outfile
        )

        rows.append({

            "region_name": region_name,

            "region_type": "intergenic",

            "gene": "",

            "strand": "",

            "ref_start": start,

            "ref_end": end,

            "ref_length_bp": end - start + 1,

            "alignment_columns": aln_length,

            "n_sequences": len(seqs),

            "outfile": str(outfile)

        })

    return rows


# ============================================================
# PROCESS ONE DATASET
# ============================================================

def process_dataset(
    dataset,
    config,
    annotation
):

    print("\n" + "=" * 90)

    print("PROCESSING:", dataset)

    print("=" * 90)


    # --------------------------------------------------------
    # FIND AND READ WHOLE-GENOME ALIGNMENT
    # --------------------------------------------------------

    alignment_file = find_alignment(config)

    seqs = read_alignment(alignment_file)

    n_samples = len(seqs)

    expected_n = config["expected_n"]

    if n_samples != expected_n:

        print(
            f"[WARNING] Expected {expected_n} samples, "
            f"found {n_samples}"
        )

    print("Alignment file:", alignment_file)

    print("Number of samples:", n_samples)


    # --------------------------------------------------------
    # SELECT REFERENCE ANNOTATION
    # --------------------------------------------------------

    reference, ref_ann = select_reference(
        dataset,
        config,
        annotation,
        seqs
    )

    reference_fasta = find_reference_fasta(
        reference,
        config
    )

    raw_ref_id, ref_sequence = read_reference(
        reference_fasta
    )

    ref_id = get_alignment_ref_id(
        dataset,
        reference,
        raw_ref_id,
        config,
        seqs
    )


    # --------------------------------------------------------
    # VALIDATE REFERENCE SEQUENCE
    # --------------------------------------------------------

    seqs = validate_reference(
        seqs,
        ref_id,
        ref_sequence
    )

    mapping = build_ref_mapping(
        seqs[ref_id]
    )

    genome_length = len(ref_sequence)

    aln_length = len(seqs[ref_id])

    if len(mapping) != genome_length:

        raise ValueError(
            "Reference coordinate mapping failed"
        )


    # --------------------------------------------------------
    # VALIDATE GENE COORDINATES
    # --------------------------------------------------------

    ref_ann = prepare_annotation(
        ref_ann,
        genome_length
    )

    print("Reference sample:", reference)

    print("Reference FASTA:", reference_fasta)

    print("Reference alignment ID:", ref_id)

    print("Alignment:", alignment_file)

    print("Number of samples:", n_samples)

    print("Reference length:", genome_length)

    print("Alignment length:", aln_length)

    print("Annotated features:", len(ref_ann))


    # --------------------------------------------------------
    # CREATE OUTPUT DIRECTORIES
    # --------------------------------------------------------

    outdir = OUT_ROOT / dataset

    if outdir.exists():

        raise FileExistsError(
            f"Output directory already exists: {outdir}. "
            "Use a fresh output directory to prevent "
            "mixing old and new region FASTAs."
        )

    outdir.mkdir(parents=True)

    region_dir = (
        outdir / "per_region_alignment"
    )

    for category in CATEGORIES:

        (region_dir / category).mkdir(
            parents=True,
            exist_ok=True
        )


    # --------------------------------------------------------
    # SAVE SELECTED REFERENCE ANNOTATION
    # --------------------------------------------------------

    ref_ann.to_csv(
        outdir / f"{dataset}_clean_annotation.tsv",
        sep="\t",
        index=False
    )


    # --------------------------------------------------------
    # GENERATE POSITION-WISE ANNOTATION
    # --------------------------------------------------------

    position_df = build_position_annotation(
        dataset,
        ref_ann,
        ref_sequence,
        outdir
    )


    # --------------------------------------------------------
    # EXTRACT ALL ANNOTATED GENES
    # --------------------------------------------------------

    gene_rows = extract_genes(
        ref_ann,
        seqs,
        mapping,
        region_dir
    )


    # --------------------------------------------------------
    # EXTRACT INTERGENIC REGIONS
    # --------------------------------------------------------

    intergenic_rows = extract_intergenic(
        position_df,
        seqs,
        mapping,
        region_dir
    )


    # --------------------------------------------------------
    # SAVE REGION SUMMARY
    # --------------------------------------------------------

    summary = pd.DataFrame(
        gene_rows + intergenic_rows
    )

    summary = summary.sort_values(
        ["region_type", "ref_start", "ref_end"]
    )

    summary.to_csv(
        region_dir / "region_summary.tsv",
        sep="\t",
        index=False
    )

    region_counts = Counter(
        summary["region_type"]
    )


    # --------------------------------------------------------
    # PRINT EXTRACTION SUMMARY
    # --------------------------------------------------------

    print("\nREGIONS EXTRACTED")

    for category in CATEGORIES:

        print(
            f"{category:<20}: "
            f"{region_counts.get(category, 0)}"
        )

    print("Output directory:", outdir)


    # --------------------------------------------------------
    # RETURN DATASET SUMMARY
    # --------------------------------------------------------

    return {

        "dataset": dataset,

        "species": config["species"],

        "reference_sample": reference,

        "reference_alignment_id": ref_id,

        "alignment_directory": config["aln_dir"],

        "n_sequences": n_samples,

        "expected_n_sequences": expected_n,

        "reference_length": genome_length,

        "alignment_length": aln_length,

        "n_protein_coding":
            region_counts.get("protein_coding", 0),

        "n_rRNA":
            region_counts.get("rRNA", 0),

        "n_tRNA":
            region_counts.get("tRNA", 0),

        "n_intergenic":
            region_counts.get("intergenic", 0),

        "status": "ok"

    }


# ============================================================
# MAIN
# ============================================================

def main():

    annotation = read_annotation()

    print("=" * 100)

    print("CLADE-SPECIFIC REFERENCE REGION EXTRACTION")

    print("=" * 100)

    print("Annotation file:", REF_ANNOT_FILE)

    print("Output directory:", OUT_ROOT)

    print("Datasets expected:", len(DATASETS))

    rows = []

    failures = []


    # --------------------------------------------------------
    # PROCESS ALL DATASETS
    # --------------------------------------------------------

    for dataset, config in DATASETS.items():

        try:

            result = process_dataset(
                dataset,
                config,
                annotation
            )

            rows.append(result)

        except Exception as exc:

            print(
                f"[ERROR] {dataset}: {exc}"
            )

            failures.append({

                "dataset": dataset,

                "reason": str(exc)

            })


    # --------------------------------------------------------
    # SAVE OVERALL SUMMARY
    # --------------------------------------------------------

    if rows:

        summary = pd.DataFrame(rows)

        output = (
            OUT_ROOT /
            "ALL_DATASETS_region_extraction_summary.tsv"
        )

        summary.to_csv(
            output,
            sep="\t",
            index=False
        )

        print("\n" + "=" * 110)

        print("FINAL REGION EXTRACTION SUMMARY")

        print("=" * 110)

        display_cols = [

            "dataset",

            "reference_sample",

            "n_sequences",

            "reference_length",

            "n_protein_coding",

            "n_rRNA",

            "n_tRNA",

            "n_intergenic"

        ]

        print(
            summary[display_cols].to_string(
                index=False
            )
        )

        print("\nSaved:", output)


    # --------------------------------------------------------
    # REPORT FAILED DATASETS
    # --------------------------------------------------------

    if failures:

        failed_df = pd.DataFrame(failures)

        failed_df.to_csv(
            OUT_ROOT / "failed_datasets.tsv",
            sep="\t",
            index=False
        )

        print("\nFAILED DATASETS")

        print(
            failed_df.to_string(index=False)
        )


    # --------------------------------------------------------
    # FINAL SUMMARY
    # --------------------------------------------------------

    print("\nExpected datasets:", len(DATASETS))

    print("Successful datasets:", len(rows))

    print("Failed datasets:", len(failures))

    if failures:

        raise SystemExit(1)


if __name__ == "__main__":

    main()
