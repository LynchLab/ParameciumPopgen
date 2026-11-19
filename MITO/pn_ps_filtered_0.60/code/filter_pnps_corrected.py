#!/usr/bin/env python3

import csv
import re
from pathlib import Path
from collections import Counter

import numpy as np
import pandas as pd

from Bio import SeqIO, Align
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# ============================================================
# 1. PATHS
# ============================================================

BASE = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification"
)

DNDS = BASE / (
    "dn_ds/revision/dnds_results_rev/ancestral"
)

PNPS = BASE / "pn_ps_new/new_pnps_rev"

OUTROOT = BASE / "rev_pn_ps_sites_0.60/rev_corrected"

DNDS_SUMMARY = DNDS / "pairwise_numof_syn_nonsyn_gene.tsv"

VALIDATION = DNDS / "exact_retained_codon_validation.tsv"

THRESHOLD = 0.60

# Require ALL retained dN/dS sites to map.
MIN_MAPPING_FRACTION = 1.0

# Reject ambiguous reference-to-reference mappings.
MAX_OPTIMAL_ALIGNMENTS = 100

MASK = "NNN"


# ============================================================
# 2. SPECIES AND REFERENCE MAPPING
# ============================================================

# Format:
# PNPS folder:
#     original DNDS label,
#     PNPS reference isolate,
#     corrected species label

SPECIES = {

    "biaurelia": (
        "biau",
        "biaurelia_V1_4",
        "biau"
    ),

    "bursaria": (
        "burs",
        "SC_38_B__bursaria",
        "burs"
    ),

    "caudatum_clade_A": (
        "caud_A",
        "WCL_2-4__caudatum",
        "caud_A"
    ),

    "caudatum_clade_B": (
        "caud_B",
        "caudatum_43c3d",
        "caud_B"
    ),

    "fokini": (
        "foki",
        "NJH-SZ__Pfokini",
        "foki"
    ),

    "multi": (
        "mult",
        "multimicronucleatum_3I",
        "mult"
    ),

    "pquin": (
        "quin",
        "CL11-12__Pquin",
        "quin"
    ),

    # Primaurelia labels are reversed ONLY
    # between DNDS and PNPS.

    "primaurelia_clade_A": (
        "prim_B",
        "C124__primaurelia",
        "prim_A"
    ),

    "primaurelia_clade_B": (
        "prim_A",
        "LP7-1__primaurelia",
        "prim_B"
    ),

    "quadecaurelia": (
        "quad",
        "SL5B__quadecaurelia",
        "quad"
    ),

    "sexaurelia": (
        "sexa",
        "11_II_7__sexaurelia",
        "sexa"
    ),

    "tetraurelia": (
        "tetr",
        "290apo__tetraurelia",
        "tetr"
    ),

    "triaurelia": (
        "tria",
        "LP3-6__triaurelia",
        "tria"
    ),

    "tribursaria": (
        "tbur",
        "RL15-14b-B__bursaria",
        "tbur"
    )
}


# ============================================================
# 3. HELPER FUNCTIONS
# ============================================================

def valid_codon(codon):

    return (
        len(codon) == 3
        and all(x in "ACGT" for x in codon)
    )


def split_codons(sequence):

    seq = str(sequence).upper().replace(".", "-")

    if len(seq) % 3 != 0:

        raise ValueError(
            f"Sequence length {len(seq)} "
            "is not divisible by 3"
        )

    codons = [
        seq[i:i + 3]
        for i in range(0, len(seq), 3)
    ]

    for idx, codon in enumerate(codons, 1):

        if "-" in codon and codon != "---":

            raise ValueError(
                f"Partial codon gap at {idx}: {codon}"
            )

    return codons


def read_fasta(path):

    records = list(
        SeqIO.parse(str(path), "fasta")
    )

    if not records:

        raise ValueError(f"Empty FASTA: {path}")

    ids = [r.id for r in records]

    if len(ids) != len(set(ids)):

        raise ValueError(
            f"Duplicate FASTA IDs: {path}"
        )

    return records


def get_pnps_alignment_folder(species):

    candidates = []

    if species.endswith("_clade_A"):

        candidates.append(
            PNPS / species / "codon_alignment_clade_A"
        )

    elif species.endswith("_clade_B"):

        candidates.append(
            PNPS / species / "codon_alignment_clade_B"
        )

    candidates.append(
        PNPS / species / "codon_alignment"
    )

    for folder in candidates:

        if (
            folder.is_dir()
            and list(folder.glob("*_codon_aligned.fna"))
        ):

            return folder

    return None


def get_dnds_fasta(gene):

    candidates = [

        DNDS / gene /
        f"{gene}_all_sequences_cleaned_with_gaps.fasta",

        DNDS / gene /
        "all_sequences_cleaned_with_gaps.fasta",

        DNDS / gene / "ancestral_MLbased" /
        f"{gene}_all_sequences_cleaned_with_gaps.fasta",

        DNDS / gene / "ancestral_MLbased" /
        "all_sequences_cleaned_with_gaps.fasta"

    ]

    for p in candidates:

        if p.is_file():

            return p

    raise FileNotFoundError(
        f"No DNDS FASTA for {gene}"
    )


def find_reference(records, reference):

    matches = [
        r for r in records
        if r.id == reference
    ]

    if len(matches) != 1:

        raise ValueError(
            f"Expected one reference {reference}; "
            f"found {len(matches)}"
        )

    return matches[0]


# ============================================================
# 4. LOAD VALIDATED DNDS RESULTS
# ============================================================

def load_dnds_summary():

    df = pd.read_csv(
        DNDS_SUMMARY,
        sep="\t"
    )

    validation = pd.read_csv(
        VALIDATION,
        sep="\t"
    )

    df["Species"] = (
        df["Species"].astype(str)
        .str.replace(r"^\d+_", "", regex=True)
    )

    if df.duplicated(["Gene", "Species"]).any():

        raise ValueError(
            "Duplicate gene/species entries in DNDS summary"
        )

    if validation.duplicated(
        ["gene", "species", "node"]
    ).any():

        raise ValueError(
            "Duplicate validation entries"
        )

    if len(df) != len(validation):

        raise ValueError(
            "DNDS summary and validation row counts differ"
        )

    check = df.merge(

        validation,

        left_on=["Gene", "Species", "Node"],

        right_on=["gene", "species", "node"],

        how="left",

        validate="one_to_one"

    )

    if not check["status"].eq("PASS").all():

        raise ValueError(
            "Some DNDS comparisons are not validated"
        )

    if not check["Codons_Included"].eq(
        check["dnds_codons"]
    ).all():

        raise ValueError(
            "Retained codon counts differ from validation"
        )

    print(
        f"Loaded {len(df)} validated DNDS comparisons"
    )

    return {
        (r["Gene"], r["Species"]): r
        for _, r in df.iterrows()
    }


# ============================================================
# 5. READ ACTUAL RETAINED DNDS CODONS
# ============================================================

def read_actual_retained_sites(row, dnds_label):

    path = Path(row["Included_TSV"])

    if not path.is_absolute():

        path = DNDS / path

    if not path.is_file():

        raise FileNotFoundError(path)

    df = pd.read_csv(
        path,
        sep="\t"
    )

    included = df[
        df["Classification"].isin([
            "No change",
            "Synonymous",
            "Non-synonymous"
        ])
    ].copy()

    included["Codon_Index"] = (
        included["Codon_Index"].astype(int)
    )

    if included["Codon_Index"].duplicated().any():

        raise ValueError(
            f"Duplicate retained coordinates: {path}"
        )

    retained = set(
        included["Codon_Index"]
    )

    expected = int(row["Codons_Included"])

    if len(retained) != expected:

        raise ValueError(
            f"Retained count mismatch: "
            f"{len(retained)} vs {expected}"
        )

    if any(x < 1 for x in retained):

        raise ValueError(
            "Invalid retained coordinate"
        )

    if not retained:

        raise ValueError(
            "Zero retained DNDS codons"
        )

    codon_col = f"Codon_{dnds_label}"

    if codon_col not in included.columns:

        raise ValueError(
            f"Missing reference codon column: {codon_col}"
        )

    expected_codons = dict(zip(

        included["Codon_Index"],

        included[codon_col].astype(str).str.upper()

    ))

    return retained, expected_codons


# ============================================================
# 6. MAP DNDS TO PNPS REFERENCE COORDINATES
# ============================================================

def map_reference_codons(
    dnds_codons,
    pnps_codons,
    retained
):

    # Remove alignment gaps while preserving
    # their original alignment coordinates.
    #
    # Do NOT blindly remove ??? or NNN.
    # They may represent real but unresolved codons.

    dnds_present = [

        (i, c)

        for i, c in enumerate(dnds_codons, 1)

        if c != "---"

    ]

    pnps_present = [

        (i, c)

        for i, c in enumerate(pnps_codons, 1)

        if c != "---"

    ]

    d_tokens = [
        c for _, c in dnds_present
    ]

    p_tokens = [
        c for _, c in pnps_present
    ]

    if not d_tokens or not p_tokens:

        raise ValueError(
            "Empty reference after removing alignment gaps"
        )

    # --------------------------------------------------------
    # CASE 1: EXACT GAP-FREE REFERENCE MATCH
    # --------------------------------------------------------

    if d_tokens == p_tokens:

        mapping = {}

        for (di, dc), (pi, pc) in zip(
            dnds_present,
            pnps_present
        ):

            if (
                di in retained
                and valid_codon(dc)
                and dc == pc
            ):

                mapping[di] = pi

        return mapping, "EXACT_REFERENCE"


    # --------------------------------------------------------
    # CASE 2: CODON-LEVEL REFERENCE REALIGNMENT
    # --------------------------------------------------------

    vocabulary = {

        codon: idx

        for idx, codon in enumerate(
            sorted(set(d_tokens + p_tokens))
        )

    }

    d_encoded = np.array(

        [vocabulary[c] for c in d_tokens],

        dtype=np.int32

    )

    p_encoded = np.array(

        [vocabulary[c] for c in p_tokens],

        dtype=np.int32

    )

    # Codon substitution scoring matrix.
    #
    # Exact valid match: +4
    # Different valid codon: -5
    # Unknown codon: 0

    n = len(vocabulary)

    matrix = np.full(
        (n, n),
        -5.0,
        dtype=float
    )

    for c1, i in vocabulary.items():

        for c2, j in vocabulary.items():

            if (
                not valid_codon(c1)
                or not valid_codon(c2)
            ):

                matrix[i, j] = 0.0

            elif c1 == c2:

                matrix[i, j] = 4.0

    aligner = Align.PairwiseAligner()

    aligner.mode = "global"

    aligner.substitution_matrix = matrix

    aligner.open_gap_score = -5

    aligner.extend_gap_score = -1

    alignments = aligner.align(
        d_encoded,
        p_encoded
    )

    # Check whether all optimal alignments agree
    # on the retained codon coordinates.

    first_mapping = None

    for k, alignment in enumerate(alignments):

        if k >= MAX_OPTIMAL_ALIGNMENTS:

            raise ValueError(
                "Too many optimal reference alignments; "
                "mapping cannot be verified unambiguously"
            )

        current = {}

        d_indices, p_indices = alignment.indices

        for di, pi in zip(d_indices, p_indices):

            if di < 0 or pi < 0:

                continue

            d_pos, d_codon = dnds_present[int(di)]

            p_pos, p_codon = pnps_present[int(pi)]

            if (
                d_pos in retained
                and valid_codon(d_codon)
                and d_codon == p_codon
            ):

                current[d_pos] = p_pos

        if first_mapping is None:

            first_mapping = current

        elif first_mapping != current:

            raise ValueError(
                "Ambiguous mapping of retained codons "
                "between optimal reference alignments"
            )

    if first_mapping is None:

        raise ValueError(
            "No reference alignment obtained"
        )

    return first_mapping, "CODON_REALIGNMENT"


# ============================================================
# 7. FILTER ALL PNPS ISOLATES
# ============================================================

def filter_alignment(records, retained_positions):

    lengths = {
        len(r.seq) for r in records
    }

    if len(lengths) != 1:

        raise ValueError(
            "Unequal PNPS alignment lengths"
        )

    output = []

    for record in records:

        codons = split_codons(record.seq)

        masked = [

            codon if i in retained_positions else MASK

            for i, codon in enumerate(codons, 1)

        ]

        output.append(

            SeqRecord(

                Seq("".join(masked)),

                id=record.id,

                description=record.description

            )

        )

    return output


def write_positions(path, positions):

    with path.open("w") as f:

        for pos in sorted(positions):

            f.write(f"{pos}\n")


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
# 8. MAIN
# ============================================================

def main():

    if not PNPS.is_dir():

        raise FileNotFoundError(PNPS)

    OUTROOT.mkdir(
        parents=True,
        exist_ok=True
    )

    dnds_summary = load_dnds_summary()

    summary = []

    status_counts = Counter()

    # --------------------------------------------------------
    # Iterate through all PNPS species
    # --------------------------------------------------------

    for species, info in SPECIES.items():

        dnds_label, pnps_ref, corrected_label = info

        print("\n" + "=" * 70)

        print("PNPS species:", species)

        print("Original DNDS label:", dnds_label)

        print("Corrected label:", corrected_label)

        print("Reference isolate:", pnps_ref)

        print("=" * 70)

        input_folder = get_pnps_alignment_folder(
            species
        )

        if input_folder is None:

            print(
                f"[SKIP] Missing PNPS alignments: {species}"
            )

            summary.append({

                "species": species,

                "gene": "NA",

                "original_dnds_label": dnds_label,

                "corrected_label": corrected_label,

                "pnps_reference": pnps_ref,

                "status": "MISSING_INPUT_FOLDER",

                "reason": "No codon alignment folder"

            })

            status_counts["MISSING_INPUT_FOLDER"] += 1

            continue

        alignment_out = (

            OUTROOT / species /

            "codon_alignment_retained_0.60"

        )

        sites_out = (

            OUTROOT / species /

            "retained_sites_0.60"

        )

        alignment_out.mkdir(
            parents=True,
            exist_ok=True
        )

        sites_out.mkdir(
            parents=True,
            exist_ok=True
        )

        fasta_files = sorted(
            input_folder.glob("*_codon_aligned.fna")
        )

        # ----------------------------------------------------
        # Iterate through genes
        # ----------------------------------------------------

        for fasta in fasta_files:

            gene = fasta.name.replace(
                "_codon_aligned.fna", ""
            )

            output_fasta = alignment_out / fasta.name

            dnds_pos_file = (

                sites_out /

                f"{gene}_dnds_retained_sites.txt"

            )

            pnps_pos_file = (

                sites_out /

                f"{gene}_pnps_retained_sites.txt"

            )

            mapping_file = (

                sites_out /

                f"{gene}_site_mapping.tsv"

            )

            # Prevent stale outputs from a previous run.

            for p in [

                output_fasta,

                dnds_pos_file,

                pnps_pos_file,

                mapping_file

            ]:

                if p.exists():

                    p.unlink()

            result = {

                "species": species,

                "gene": gene,

                "original_dnds_label": dnds_label,

                "corrected_label": corrected_label,

                "pnps_reference": pnps_ref,

                "node": "",

                "match_type": "",

                "dnds_alignment_codons": 0,

                "pnps_alignment_codons": 0,

                "dnds_retained": 0,

                "pnps_mapped_retained": 0,

                "unmapped_retained": 0,

                "mapping_fraction": 0.0,

                "status": "",

                "reason": ""

            }

            try:

                # --------------------------------------------
                # Obtain validated DNDS pair
                # --------------------------------------------

                key = (gene, dnds_label)

                if key not in dnds_summary:

                    raise ValueError(
                        "No validated DNDS comparison"
                    )

                row = dnds_summary[key]

                result["node"] = row["Node"]

                retained, expected_codons = (
                    read_actual_retained_sites(
                        row, dnds_label
                    )
                )

                result["dnds_retained"] = len(
                    retained
                )

                result["unmapped_retained"] = len(
                    retained
                )

                # --------------------------------------------
                # Read original DNDS reference
                # --------------------------------------------

                dnds_fasta = get_dnds_fasta(gene)

                dnds_records = read_fasta(
                    dnds_fasta
                )

                dnds_record = find_reference(

                    dnds_records,

                    dnds_label

                )

                dnds_codons = split_codons(
                    dnds_record.seq
                )

                # Artificial numeric FASTA-header records
                # are not used as reference sequences.

                # --------------------------------------------
                # Read original PNPS reference and isolates
                # --------------------------------------------

                pnps_records = read_fasta(fasta)

                lengths = {
                    len(r.seq) for r in pnps_records
                }

                if len(lengths) != 1:

                    raise ValueError(
                        "Unequal PNPS sequence lengths"
                    )

                pnps_record = find_reference(

                    pnps_records,

                    pnps_ref

                )

                pnps_codons = split_codons(
                    pnps_record.seq
                )

                result["dnds_alignment_codons"] = (
                    len(dnds_codons)
                )

                result["pnps_alignment_codons"] = (
                    len(pnps_codons)
                )

                # --------------------------------------------
                # Confirm FASTA coordinates agree with
                # the actual corrected DNDS results
                # --------------------------------------------

                for pos, expected_codon in (
                    expected_codons.items()
                ):

                    if pos > len(dnds_codons):

                        raise ValueError(
                            f"DNDS position out of range: {pos}"
                        )

                    if (
                        dnds_codons[pos - 1]
                        != expected_codon
                    ):

                        raise ValueError(

                            f"DNDS reference mismatch at {pos}: "

                            f"{dnds_codons[pos - 1]} vs "

                            f"{expected_codon}"

                        )

                # --------------------------------------------
                # Map reference sequences
                # --------------------------------------------

                mapping, match_type = (
                    map_reference_codons(

                        dnds_codons,

                        pnps_codons,

                        retained

                    )
                )

                result["match_type"] = match_type

                mapped_dnds = retained & set(mapping)

                mapped_pnps = {
                    mapping[p]
                    for p in mapped_dnds
                }

                unmapped = retained - mapped_dnds

                fraction = (
                    len(mapped_dnds) / len(retained)
                )

                result["pnps_mapped_retained"] = (
                    len(mapped_pnps)
                )

                result["unmapped_retained"] = (
                    len(unmapped)
                )

                result["mapping_fraction"] = round(
                    fraction, 6
                )

                # --------------------------------------------
                # Write detailed mapping report
                # --------------------------------------------

                mapping_rows = []

                for dpos in sorted(retained):

                    ppos = mapping.get(dpos)

                    mapping_rows.append({

                        "gene": gene,

                        "original_dnds_label": dnds_label,

                        "corrected_label": corrected_label,

                        "dnds_codon_index": dpos,

                        "dnds_codon": dnds_codons[dpos - 1],

                        "pnps_codon_index": (
                            ppos if ppos is not None else ""
                        ),

                        "pnps_codon": (

                            pnps_codons[ppos - 1]

                            if ppos is not None else ""

                        ),

                        "status": (

                            "MAPPED"

                            if ppos is not None

                            else "UNMAPPED"

                        )

                    })

                write_tsv(

                    mapping_file,

                    mapping_rows,

                    [

                        "gene",

                        "original_dnds_label",

                        "corrected_label",

                        "dnds_codon_index",

                        "dnds_codon",

                        "pnps_codon_index",

                        "pnps_codon",

                        "status"

                    ]

                )

                # --------------------------------------------
                # Require complete one-to-one mapping
                # --------------------------------------------

                if fraction < MIN_MAPPING_FRACTION:

                    raise ValueError(

                        f"Incomplete mapping: "

                        f"{len(mapped_dnds)}/{len(retained)}"

                    )

                if len(mapped_pnps) != len(retained):

                    raise ValueError(
                        "Mapping is not one-to-one"
                    )

                # --------------------------------------------
                # Mask all non-retained alignment positions
                # --------------------------------------------

                filtered_records = filter_alignment(

                    pnps_records,

                    mapped_pnps

                )

                SeqIO.write(

                    filtered_records,

                    output_fasta,

                    "fasta"

                )

                write_positions(

                    dnds_pos_file,

                    retained

                )

                write_positions(

                    pnps_pos_file,

                    mapped_pnps

                )

                result["status"] = "COMPLETE"

                print(

                    f"[COMPLETE] {species}/{gene}: "

                    f"{len(mapped_pnps)}/{len(retained)} "

                    f"retained codons | {match_type}"

                )

            except Exception as e:

                result["status"] = "SKIPPED"

                result["reason"] = str(e)

                print(

                    f"[SKIPPED] {species}/{gene}: {e}"

                )

            summary.append(result)

            status_counts[result["status"]] += 1

    # ========================================================
    # 9. SAVE FINAL SUMMARY
    # ========================================================

    out = pd.DataFrame(summary)

    summary_path = (

        OUTROOT /

        "corrected_dnds_pnps_site_mapping_summary.tsv"

    )

    out.to_csv(

        summary_path,

        sep="\t",

        index=False

    )

    print("\n" + "=" * 70)

    print("FINAL MAPPING SUMMARY")

    print("=" * 70)

    for status, count in status_counts.items():

        print(status, count)

    complete = out[
        out["status"] == "COMPLETE"
    ]

    print(
        "\nTotal successful comparisons:",
        len(complete)
    )

    if not complete.empty:

        print(

            "Total retained DNDS codons:",

            int(complete["dnds_retained"].sum())

        )

        print(

            "Total mapped PNPS codons:",

            int(
                complete["pnps_mapped_retained"].sum()
            )

        )

    print("\nSummary:", summary_path)

    print("Output directory:", OUTROOT)


if __name__ == "__main__":

    main()
