#!/usr/bin/env python3

import csv
import re
import math
from pathlib import Path
from collections import Counter

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

BASE = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification"
)

PNPS = BASE / "pn_ps_new/new_pnps_rev"

DNDS = (
    BASE / "dn_ds/revision/"
    "dnds_results_rev/ancestral"
)

FILTERED_ROOT = DNDS / "filtered_sites"

RETAINED_ROOT = DNDS / "retained_sites_0.60"

PROB_FILE = "closest_node_codonprob_by_site.csv"

DNDS_FASTA = "all_sequences_cleaned_with_gaps.fasta"

THRESHOLD = 0.60

# Require all retained DNDS sites to map to PNPS.
MIN_MAPPING_FRACTION = 1.0

# Require actual sites used for DNDS calculation.
REQUIRE_ACTUAL_RETAINED = True

# Output directory.
OUTROOT = PNPS / "matched_dnds_sites_0.60_rev"


# ============================================================
# 2. SPECIES AND REFERENCE MAPPING
# ============================================================

# Format:
#
# PNPS directory:
# (
#     Original DNDS label,
#     PNPS reference isolate,
#     Corrected output label
# )
#
# IMPORTANT:
#
# Original DNDS:
# prim_A = LP7-1__primaurelia
# prim_B = C124__primaurelia
#
# Corrected PNPS:
# prim_A = C124__primaurelia
# prim_B = LP7-1__primaurelia
#
# Do not rename the original DNDS FASTA labels.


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
# 3. IDENTIFY PNPS ALIGNMENT DIRECTORY
# ============================================================

def get_alignment_folder(species):

    species_dir = PNPS / species

    candidates = []

    if species.endswith("_clade_A"):

        candidates.append(
            species_dir / "codon_alignment_clade_A"
        )

    elif species.endswith("_clade_B"):

        candidates.append(
            species_dir / "codon_alignment_clade_B"
        )

    candidates.append(
        species_dir / "codon_alignment"
    )

    for folder in candidates:

        if folder.is_dir():

            files = list(
                folder.glob("*_codon_aligned.fna")
            )

            if files:
                return folder

    raise FileNotFoundError(
        f"No codon alignment directory for {species}"
    )


# ============================================================
# 4. READ FASTA AND REMOVE ARTIFICIAL PHYLIP HEADER
# ============================================================

def read_fasta(path, ignore_numeric_header=False):

    if not path.is_file():

        raise FileNotFoundError(
            f"Missing FASTA: {path}"
        )

    records = []

    for record in SeqIO.parse(str(path), "fasta"):

        sequence = str(record.seq).strip()

        # ----------------------------------------------------
        # Ignore artificial records created when converting
        # the PHYLIP header into FASTA.
        #
        # Example:
        #
        # Original:
        # 41 414
        #
        # Incorrect FASTA:
        # >41
        # 41414
        # ----------------------------------------------------

        if (
            ignore_numeric_header
            and record.id.isdigit()
            and sequence.isdigit()
        ):

            print(
                f"    [INFO] Ignoring artificial FASTA "
                f"header: {record.id} ({sequence})"
            )

            continue

        records.append(record)

    if not records:

        raise ValueError(
            f"No biological sequences in {path}"
        )

    # Check duplicate identifiers.

    ids = [record.id for record in records]

    if len(ids) != len(set(ids)):

        raise ValueError(
            f"Duplicate FASTA IDs: {path}"
        )

    # Check actual biological alignment lengths.

    length_counts = Counter(
        len(record.seq)
        for record in records
    )

    if len(length_counts) != 1:

        raise ValueError(
            f"Unequal biological alignment lengths: "
            f"{path}; lengths={dict(length_counts)}"
        )

    alignment_length = next(
        iter(length_counts)
    )

    if alignment_length % 3 != 0:

        raise ValueError(
            f"Alignment length {alignment_length} "
            f"is not divisible by 3: {path}"
        )

    return records


# ============================================================
# 5. SPLIT ALIGNMENT INTO CODONS
# ============================================================

def split_codons(sequence):

    sequence = (
        str(sequence)
        .upper()
        .replace(".", "-")
    )

    if len(sequence) % 3 != 0:

        raise ValueError(
            f"Sequence length {len(sequence)} "
            "is not divisible by 3"
        )

    codons = [

        sequence[i:i + 3]

        for i in range(
            0,
            len(sequence),
            3
        )

    ]

    # Reject partial codon gaps.

    for position, codon in enumerate(
        codons,
        start=1
    ):

        if "-" in codon and codon != "---":

            raise ValueError(
                f"Partial codon gap at position "
                f"{position}: {codon}"
            )

    return codons


def valid_codon(codon):

    return (

        len(codon) == 3

        and all(
            nt in "ACGT"
            for nt in codon
        )

    )


# ============================================================
# 6. NORMALIZE DNDS PROBABILITY COLUMN HEADERS
# ============================================================

def normalize_label(header):

    header = header.strip()

    # Example:
    # prim_A-41 Node -> prim_A

    header = re.sub(
        r"\s+Node$",
        "",
        header
    )

    header = re.sub(
        r"-\d+$",
        "",
        header
    )

    header = re.sub(
        r"^\d+_",
        "",
        header
    )

    return header


# ============================================================
# 7. PARSE ANCESTRAL CODON AND PROBABILITY
# ============================================================

def parse_probability_cell(cell):

    if cell is None:

        return None, None

    parts = str(cell).strip().split()

    if len(parts) < 2:

        return None, None

    codon = parts[0].upper()

    try:

        probability = float(
            parts[-1]
        )

    except ValueError:

        return codon, None

    if (

        not math.isfinite(probability)

        or not 0.0 <= probability <= 1.0

    ):

        return codon, None

    return codon, probability


# ============================================================
# 8. READ ANCESTRAL PROBABILITY TABLE
# ============================================================

def read_probability_table(
    prob_csv,
    dnds_label
):

    if not prob_csv.is_file():

        raise FileNotFoundError(
            f"Missing probability table: {prob_csv}"
        )

    probabilities = {}

    with prob_csv.open(newline="") as f:

        reader = csv.DictReader(f)

        if not reader.fieldnames:

            raise ValueError(
                f"No CSV headers: {prob_csv}"
            )

        if "site" not in reader.fieldnames:

            raise ValueError(
                f"No site column: {prob_csv}"
            )

        matched_columns = [

            col

            for col in reader.fieldnames

            if col != "site"

            and normalize_label(col) == dnds_label

        ]

        if len(matched_columns) != 1:

            raise ValueError(

                f"Expected one probability column "

                f"for {dnds_label}; "

                f"found {matched_columns}"

            )

        column = matched_columns[0]

        for row in reader:

            site = int(row["site"])

            if site < 1:

                raise ValueError(
                    f"Invalid probability site: {site}"
                )

            if site in probabilities:

                raise ValueError(
                    f"Duplicate probability site: {site}"
                )

            ancestral_codon, probability = (
                parse_probability_cell(
                    row.get(column)
                )
            )

            probabilities[site] = (

                ancestral_codon,

                probability

            )

    return probabilities


# ============================================================
# 9. READ EXCLUDED DNDS SITES
# ============================================================

def read_filtered_sites(
    filter_file,
    dnds_label
):

    """
    Example filtered_sites/cox1.txt:

        biau 1-2-5-8
        prim_A 3-7-9
        prim_B 2-6-10

    These are excluded sites.
    Coordinates are 1-based codon positions.
    """

    if not filter_file.is_file():

        raise FileNotFoundError(
            f"Missing filtered-sites file: {filter_file}"
        )

    excluded = set()

    with filter_file.open() as f:

        for line in f:

            parts = line.strip().split()

            if not parts:

                continue

            label = parts[0]

            if label != dnds_label:

                continue

            if len(parts) < 2:

                continue

            site_string = "-".join(
                parts[1:]
            )

            for value in re.split(
                r"[-,\s]+",
                site_string
            ):

                if not value:

                    continue

                position = int(value)

                if position < 1:

                    raise ValueError(
                        f"Invalid excluded site: {position}"
                    )

                excluded.add(position)

    return excluded


# ============================================================
# 10. READ ACTUAL RETAINED DNDS SITES
# ============================================================

def read_retained_sites(path):

    if not path.is_file():

        raise FileNotFoundError(
            f"Missing retained-site file: {path}"
        )

    retained = set()

    with path.open() as f:

        for line in f:

            line = line.strip()

            if not line:

                continue

            site = int(line)

            if site < 1:

                raise ValueError(
                    f"Invalid retained site: {site}"
                )

            retained.add(site)

    return retained


# ============================================================
# 11. MAP DNDS REFERENCE TO PNPS REFERENCE
# ============================================================

def map_reference_codons(
    dnds_sequence,
    pnps_sequence
):

    """
    Map DNDS alignment codon coordinates to
    PNPS alignment codon coordinates.

    Reference sequences represent the same isolate.

    Complete gap codons are removed for sequence
    comparison, but original alignment coordinates
    are retained.

    Accept:

        1. Exact ungapped reference match.
        2. Difference limited to final codon.
        3. One extra terminal codon.

    Internal mismatches are not automatically accepted.
    """

    dnds_codons = split_codons(
        dnds_sequence
    )

    pnps_codons = split_codons(
        pnps_sequence
    )

    # Preserve original alignment coordinates.

    dnds_present = [

        (position, codon)

        for position, codon

        in enumerate(dnds_codons, 1)

        if codon != "---"

    ]

    pnps_present = [

        (position, codon)

        for position, codon

        in enumerate(pnps_codons, 1)

        if codon != "---"

    ]

    if not dnds_present or not pnps_present:

        raise ValueError(
            "Reference has no non-gap codons"
        )

    dnds_tokens = [

        codon

        for _, codon in dnds_present

    ]

    pnps_tokens = [

        codon

        for _, codon in pnps_present

    ]

    # --------------------------------------------------------
    # CASE 1: Exact reference match
    # --------------------------------------------------------

    if dnds_tokens == pnps_tokens:

        match_type = "EXACT_UNGAPPED"

    # --------------------------------------------------------
    # CASE 2: Final codon differs
    #
    # Example:
    # DNDS terminal codon = ???
    # PNPS terminal codon = TAA
    # --------------------------------------------------------

    elif (

        len(dnds_tokens) == len(pnps_tokens)

        and len(dnds_tokens) >= 2

        and dnds_tokens[:-1] == pnps_tokens[:-1]

    ):

        match_type = "TERMINAL_CODON_DIFFERENCE"

        print(

            "    [INFO] Terminal codon differs: "

            f"DNDS={dnds_tokens[-1]}, "

            f"PNPS={pnps_tokens[-1]}"

        )

        dnds_present = dnds_present[:-1]

        pnps_present = pnps_present[:-1]

    # --------------------------------------------------------
    # CASE 3: DNDS has one extra terminal codon
    # --------------------------------------------------------

    elif (

        len(dnds_tokens) == len(pnps_tokens) + 1

        and dnds_tokens[:-1] == pnps_tokens

    ):

        match_type = "DNDS_EXTRA_TERMINAL_CODON"

        print(

            "    [INFO] Extra DNDS terminal codon: "

            f"{dnds_tokens[-1]}"

        )

        dnds_present = dnds_present[:-1]

    # --------------------------------------------------------
    # CASE 4: PNPS has one extra terminal codon
    # --------------------------------------------------------

    elif (

        len(pnps_tokens) == len(dnds_tokens) + 1

        and pnps_tokens[:-1] == dnds_tokens

    ):

        match_type = "PNPS_EXTRA_TERMINAL_CODON"

        print(

            "    [INFO] Extra PNPS terminal codon: "

            f"{pnps_tokens[-1]}"

        )

        pnps_present = pnps_present[:-1]

    # --------------------------------------------------------
    # CASE 5: Internal reference sequence differences
    # --------------------------------------------------------

    else:

        first_mismatch = None

        for position, (dc, pc) in enumerate(

            zip(dnds_tokens, pnps_tokens),

            start=1

        ):

            if dc != pc:

                first_mismatch = (

                    position,

                    dc,

                    pc

                )

                break

        raise ValueError(

            "DNDS and PNPS references differ internally; "

            f"DNDS ungapped codons={len(dnds_tokens)}, "

            f"PNPS ungapped codons={len(pnps_tokens)}, "

            f"first mismatch={first_mismatch}"

        )

    if len(dnds_present) != len(pnps_present):

        raise ValueError(
            "Reference codon counts differ after matching"
        )

    # --------------------------------------------------------
    # CREATE POSITION MAP
    # --------------------------------------------------------

    mapping = {}

    for (di, dc), (pi, pc) in zip(

        dnds_present,

        pnps_present

    ):

        if dc != pc:

            raise ValueError(

                f"Unexpected reference mismatch: "

                f"DNDS {di}={dc}, PNPS {pi}={pc}"

            )

        # Map only unambiguous codons.

        if valid_codon(dc):

            mapping[di] = pi

    if len(mapping.values()) != len(set(mapping.values())):

        raise ValueError(
            "Duplicate PNPS positions in mapping"
        )

    return (

        mapping,

        match_type,

        dnds_codons,

        pnps_codons

    )


# ============================================================
# 12. IDENTIFY HIGH-CONFIDENCE DNDS CODONS
# ============================================================

def get_high_confidence_sites(

    probabilities,

    excluded_sites,

    dnds_codons

):

    """
    Retain positions satisfying:

        ancestral probability >= 0.60
        valid ancestral codon
        valid DNDS reference codon
        absent from excluded-site list
    """

    retained = set()

    for position in excluded_sites:

        if not 1 <= position <= len(dnds_codons):

            raise ValueError(

                f"Excluded site {position} "

                "outside DNDS alignment"

            )

    for position, (

        ancestral_codon,

        probability

    ) in probabilities.items():

        if position > len(dnds_codons):

            raise ValueError(

                f"Probability site {position} "

                "outside DNDS alignment"

            )

        if probability is None:

            continue

        if probability < THRESHOLD:

            continue

        if ancestral_codon is None:

            continue

        if not valid_codon(ancestral_codon):

            continue

        if position in excluded_sites:

            continue

        reference_codon = (

            dnds_codons[position - 1]

        )

        if not valid_codon(reference_codon):

            continue

        retained.add(position)

    return retained


# ============================================================
# 13. MASK NON-RETAINED PNPS CODONS
# ============================================================

def mask_alignment(

    records,

    retained_positions

):

    """
    Keep codons at retained PNPS positions.

    Replace every other codon with NNN.

    Preserve original alignment length and reading frame.
    """

    output = []

    lengths = {

        len(record.seq)

        for record in records

    }

    if len(lengths) != 1:

        raise ValueError(
            "PNPS alignment has unequal sequence lengths"
        )

    for record in records:

        codons = split_codons(
            record.seq
        )

        for position in retained_positions:

            if not 1 <= position <= len(codons):

                raise ValueError(

                    f"Retained PNPS position {position} "

                    "outside alignment"

                )

        filtered = [

            codon

            if position in retained_positions

            else "NNN"

            for position, codon

            in enumerate(codons, 1)

        ]

        output.append(

            SeqRecord(

                Seq("".join(filtered)),

                id=record.id,

                description=record.description

            )

        )

    return output


# ============================================================
# 14. OUTPUT HELPERS
# ============================================================

def write_tsv(
    path,
    rows,
    fields
):

    path.parent.mkdir(

        parents=True,

        exist_ok=True

    )

    with path.open(

        "w",

        newline=""

    ) as f:

        writer = csv.DictWriter(

            f,

            fieldnames=fields,

            delimiter="\t"

        )

        writer.writeheader()

        writer.writerows(rows)


def write_positions(
    path,
    positions
):

    path.parent.mkdir(

        parents=True,

        exist_ok=True

    )

    with path.open("w") as f:

        for position in sorted(positions):

            f.write(
                f"{position}\n"
            )


# ============================================================
# 15. MAIN
# ============================================================

def main():

    # --------------------------------------------------------
    # Validate required directories.
    # --------------------------------------------------------

    for directory in [

        PNPS,

        DNDS,

        FILTERED_ROOT

    ]:

        if not directory.is_dir():

            raise FileNotFoundError(
                f"Missing directory: {directory}"
            )

    if (

        REQUIRE_ACTUAL_RETAINED

        and not RETAINED_ROOT.is_dir()

    ):

        raise FileNotFoundError(

            f"Missing retained-site directory: "

            f"{RETAINED_ROOT}"

        )

    OUTROOT.mkdir(

        parents=True,

        exist_ok=True

    )

    summary = []

    statuses = Counter()

    total_retained = 0

    total_mapped = 0

    total_written = 0

    # Cache DNDS alignments to avoid reading each
    # gene repeatedly for every species.

    dnds_cache = {}

    # ========================================================
    # LOOP THROUGH SPECIES
    # ========================================================

    for species, (

        dnds_label,

        pnps_reference,

        corrected_label

    ) in SPECIES.items():

        print("\n" + "=" * 80)

        print("PNPS SPECIES:", species)

        print("ORIGINAL DNDS LABEL:", dnds_label)

        print("CORRECTED LABEL:", corrected_label)

        print("REFERENCE ISOLATE:", pnps_reference)

        print("=" * 80)

        try:

            input_folder = get_alignment_folder(
                species
            )

        except Exception as error:

            print(
                f"[SKIPPED SPECIES] {error}"
            )

            statuses["MISSING_SPECIES_ALIGNMENT"] += 1

            continue

        files = sorted(

            input_folder.glob(

                "*_codon_aligned.fna"

            )

        )

        print("Alignment folder:", input_folder)

        print("Number of genes:", len(files))

        alignment_out = (

            OUTROOT /

            species /

            "codon_alignment_retained_0.60"

        )

        sites_out = (

            OUTROOT /

            species /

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

        # ====================================================
        # LOOP THROUGH GENES
        # ====================================================

        for pnps_fasta in files:

            gene = pnps_fasta.name.replace(

                "_codon_aligned.fna",

                ""

            )

            output_fasta = (

                alignment_out /

                pnps_fasta.name

            )

            report_file = (

                sites_out /

                f"{gene}_site_mapping.tsv"

            )

            dnds_sites_output = (

                sites_out /

                f"{gene}_dnds_retained.txt"

            )

            pnps_sites_output = (

                sites_out /

                f"{gene}_pnps_retained.txt"

            )

            status = "SKIPPED"

            reason = ""

            match_type = ""

            retained_source = ""

            dnds_length = 0

            pnps_length = 0

            high_confidence_count = 0

            excluded_count = 0

            retained_count = 0

            mapped_count = 0

            unmapped_count = 0

            probability_conflicts = 0

            mapping_fraction = 0.0

            try:

                # Remove stale outputs from previous runs
                # for this particular gene.

                for old_file in [

                    output_fasta,

                    report_file,

                    dnds_sites_output,

                    pnps_sites_output

                ]:

                    if old_file.exists():

                        old_file.unlink()

                # --------------------------------------------
                # INPUT FILES
                # --------------------------------------------

                prob_csv = (

                    DNDS /

                    gene /

                    PROB_FILE

                )

                dnds_fasta = (

                    DNDS /

                    gene /

                    DNDS_FASTA

                )

                filter_file = (

                    FILTERED_ROOT /

                    f"{gene}.txt"

                )

                retained_file = (

                    RETAINED_ROOT /

                    gene /

                    f"{dnds_label}_retained_sites.txt"

                )

                # --------------------------------------------
                # READ PNPS ALIGNMENT
                # --------------------------------------------

                pnps_records = read_fasta(

                    pnps_fasta,

                    ignore_numeric_header=False

                )

                pnps_by_id = {

                    record.id: record

                    for record in pnps_records

                }

                # --------------------------------------------
                # READ DNDS ALIGNMENT
                #
                # IMPORTANT:
                # Ignore artificial numeric header records.
                # --------------------------------------------

                if gene not in dnds_cache:

                    dnds_records = read_fasta(

                        dnds_fasta,

                        ignore_numeric_header=True

                    )

                    dnds_cache[gene] = {

                        record.id: record

                        for record in dnds_records

                    }

                dnds_by_id = dnds_cache[gene]

                # --------------------------------------------
                # CHECK REFERENCE IDS
                # --------------------------------------------

                if pnps_reference not in pnps_by_id:

                    raise ValueError(

                        f"Missing PNPS reference: "

                        f"{pnps_reference}"

                    )

                if dnds_label not in dnds_by_id:

                    raise ValueError(

                        f"Missing DNDS reference: "

                        f"{dnds_label}"

                    )

                # --------------------------------------------
                # EXTRACT SELECTED REFERENCE SEQUENCES
                # --------------------------------------------

                dnds_reference_seq = (

                    dnds_by_id[dnds_label].seq

                )

                pnps_reference_seq = (

                    pnps_by_id[pnps_reference].seq

                )

                # --------------------------------------------
                # MAP REFERENCE COORDINATES
                # --------------------------------------------

                (

                    position_map,

                    match_type,

                    dnds_codons,

                    pnps_codons

                ) = map_reference_codons(

                    dnds_reference_seq,

                    pnps_reference_seq

                )

                dnds_length = len(
                    dnds_codons
                )

                pnps_length = len(
                    pnps_codons
                )

                # --------------------------------------------
                # READ ANCESTRAL PROBABILITY TABLE
                # --------------------------------------------

                probabilities = (

                    read_probability_table(

                        prob_csv,

                        dnds_label

                    )

                )

                # --------------------------------------------
                # READ EXISTING EXCLUDED SITES
                # --------------------------------------------

                excluded_sites = (

                    read_filtered_sites(

                        filter_file,

                        dnds_label

                    )

                )

                excluded_count = len(
                    excluded_sites
                )

                # --------------------------------------------
                # SELECT HIGH-CONFIDENCE CODONS
                # --------------------------------------------

                high_confidence = (

                    get_high_confidence_sites(

                        probabilities,

                        excluded_sites,

                        dnds_codons

                    )

                )

                high_confidence_count = len(

                    high_confidence

                )

                # --------------------------------------------
                # USE ACTUAL DNDS RETAINED CODONS
                # --------------------------------------------

                if retained_file.is_file():

                    actual_retained = (

                        read_retained_sites(

                            retained_file

                        )

                    )

                    retained_source = (

                        "ACTUAL_DNDS_RETAINED"

                    )

                    conflicts = (

                        actual_retained -

                        high_confidence

                    )

                    probability_conflicts = len(

                        conflicts

                    )

                    retained_dnds = actual_retained

                elif REQUIRE_ACTUAL_RETAINED:

                    raise FileNotFoundError(

                        f"Missing actual retained sites: "

                        f"{retained_file}"

                    )

                else:

                    retained_dnds = high_confidence

                    retained_source = (

                        "PROBABILITY_FILTER_ONLY"

                    )

                retained_count = len(

                    retained_dnds

                )

                if retained_count == 0:

                    raise ValueError(
                        "No retained DNDS codons"
                    )

                # --------------------------------------------
                # TRANSFER DNDS SITES TO PNPS
                # --------------------------------------------

                retained_pnps = set()

                mapped_dnds = set()

                detail_rows = []

                for dnds_site in sorted(
                    retained_dnds
                ):

                    pnps_site = position_map.get(

                        dnds_site

                    )

                    ancestral_codon, probability = (

                        probabilities.get(

                            dnds_site,

                            (None, None)

                        )

                    )

                    dnds_codon = ""

                    pnps_codon = ""

                    if 1 <= dnds_site <= dnds_length:

                        dnds_codon = (

                            dnds_codons[dnds_site - 1]

                        )

                    if pnps_site is not None:

                        pnps_codon = (

                            pnps_codons[pnps_site - 1]

                        )

                    # ----------------------------------------
                    # Determine site mapping status.
                    # ----------------------------------------

                    if dnds_site > dnds_length:

                        site_status = (

                            "DNDS_OUT_OF_RANGE"

                        )

                    elif dnds_site not in high_confidence:

                        site_status = (

                            "DNDS_FILTER_CONFLICT"

                        )

                    elif not valid_codon(dnds_codon):

                        site_status = (

                            "INVALID_DNDS_CODON"

                        )

                    elif pnps_site is None:

                        site_status = "UNMAPPED"

                    elif dnds_codon != pnps_codon:

                        site_status = (

                            "CODON_MISMATCH"

                        )

                    else:

                        site_status = "RETAINED"

                        retained_pnps.add(

                            pnps_site

                        )

                        mapped_dnds.add(

                            dnds_site

                        )

                    detail_rows.append({

                        "species": species,

                        "gene": gene,

                        "original_dnds_label": (

                            dnds_label

                        ),

                        "corrected_label": (

                            corrected_label

                        ),

                        "reference": (

                            pnps_reference

                        ),

                        "dnds_site": (

                            dnds_site

                        ),

                        "pnps_site": (

                            pnps_site

                            if pnps_site is not None

                            else ""

                        ),

                        "dnds_reference_codon": (

                            dnds_codon

                        ),

                        "pnps_reference_codon": (

                            pnps_codon

                        ),

                        "ancestral_codon": (

                            ancestral_codon

                        ),

                        "ancestral_probability": (

                            probability

                        ),

                        "status": site_status

                    })

                # --------------------------------------------
                # MAPPING STATISTICS
                # --------------------------------------------

                mapped_count = len(

                    retained_pnps

                )

                unmapped_count = (

                    retained_count -

                    mapped_count

                )

                mapping_fraction = (

                    mapped_count /

                    retained_count

                )

                total_retained += retained_count

                total_mapped += mapped_count

                # --------------------------------------------
                # WRITE DETAILED SITE MAPPING REPORT
                # --------------------------------------------

                report_fields = [

                    "species",

                    "gene",

                    "original_dnds_label",

                    "corrected_label",

                    "reference",

                    "dnds_site",

                    "pnps_site",

                    "dnds_reference_codon",

                    "pnps_reference_codon",

                    "ancestral_codon",

                    "ancestral_probability",

                    "status"

                ]

                write_tsv(

                    report_file,

                    detail_rows,

                    report_fields

                )

                # --------------------------------------------
                # VALIDATE COMPLETE MAPPING
                # --------------------------------------------

                if probability_conflicts > 0:

                    status = (

                        "DNDS_FILTER_CONFLICT"

                    )

                    reason = (

                        f"{probability_conflicts} actual "

                        "DNDS retained codons conflict "

                        "with ancestral probability "

                        "or codon-validity filtering"

                    )

                elif (

                    mapping_fraction <

                    MIN_MAPPING_FRACTION

                ):

                    status = (

                        "INCOMPLETE_MAPPING"

                    )

                    reason = (

                        f"Only {mapped_count}/"

                        f"{retained_count} retained "

                        "DNDS sites mapped exactly"

                    )

                elif not retained_pnps:

                    status = "NO_MAPPED_SITES"

                    reason = (

                        "No retained PNPS sites"

                    )

                else:

                    # ----------------------------------------
                    # MASK ALL NON-RETAINED PNPS CODONS
                    # ----------------------------------------

                    filtered_records = (

                        mask_alignment(

                            pnps_records,

                            retained_pnps

                        )

                    )

                    # ----------------------------------------
                    # SAVE MASKED PNPS ALIGNMENT
                    # ----------------------------------------

                    SeqIO.write(

                        filtered_records,

                        str(output_fasta),

                        "fasta"

                    )

                    # ----------------------------------------
                    # SAVE MATCHED COORDINATES
                    # ----------------------------------------

                    write_positions(

                        dnds_sites_output,

                        mapped_dnds

                    )

                    write_positions(

                        pnps_sites_output,

                        retained_pnps

                    )

                    total_written += 1

                    if retained_source == (

                        "ACTUAL_DNDS_RETAINED"

                    ):

                        status = (

                            "COMPLETE"

                            if unmapped_count == 0

                            else "PARTIAL_MAPPING"

                        )

                    else:

                        status = (

                            "PROBABILITY_FILTER_ONLY"

                        )

                # --------------------------------------------
                # PRINT GENE STATUS
                # --------------------------------------------

                print(

                    f"[{status}] "

                    f"{species}/{gene}: "

                    f"reference={match_type}, "

                    f"DNDS retained={retained_count}, "

                    f"PNPS retained={mapped_count}, "

                    f"unmapped={unmapped_count}, "

                    f"conflicts={probability_conflicts}, "

                    f"coverage={mapping_fraction:.2%}"

                )

                if reason:

                    print(
                        f"    Reason: {reason}"
                    )

            except Exception as error:

                status = "SKIPPED"

                reason = str(error)

                # Ensure failed comparisons do not leave
                # partially generated analysis inputs.

                for failed_output in [

                    output_fasta,

                    dnds_sites_output,

                    pnps_sites_output

                ]:

                    if failed_output.exists():

                        failed_output.unlink()

                print(

                    f"[SKIPPED] "

                    f"{species}/{gene}: "

                    f"{reason}"

                )

            # --------------------------------------------
            # ADD GENE TO GLOBAL SUMMARY
            # --------------------------------------------

            statuses[status] += 1

            summary.append({

                "species": species,

                "gene": gene,

                "original_dnds_label": (

                    dnds_label

                ),

                "corrected_label": (

                    corrected_label

                ),

                "pnps_reference": (

                    pnps_reference

                ),

                "match_type": match_type,

                "retained_source": (

                    retained_source

                ),

                "dnds_alignment_codons": (

                    dnds_length

                ),

                "pnps_alignment_codons": (

                    pnps_length

                ),

                "dnds_filtered_sites": (

                    excluded_count

                ),

                "dnds_high_confidence_sites": (

                    high_confidence_count

                ),

                "dnds_retained": (

                    retained_count

                ),

                "pnps_mapped_retained": (

                    mapped_count

                ),

                "unmapped_retained": (

                    unmapped_count

                ),

                "probability_conflicts": (

                    probability_conflicts

                ),

                "mapping_fraction": round(

                    mapping_fraction,

                    6

                ),

                "status": status,

                "reason": reason

            })

    # ========================================================
    # 16. WRITE GLOBAL SUMMARY
    # ========================================================

    summary_file = (

        OUTROOT /

        "dnds_pnps_matched_sites_0.60_summary.tsv"

    )

    summary_fields = [

        "species",

        "gene",

        "original_dnds_label",

        "corrected_label",

        "pnps_reference",

        "match_type",

        "retained_source",

        "dnds_alignment_codons",

        "pnps_alignment_codons",

        "dnds_filtered_sites",

        "dnds_high_confidence_sites",

        "dnds_retained",

        "pnps_mapped_retained",

        "unmapped_retained",

        "probability_conflicts",

        "mapping_fraction",

        "status",

        "reason"

    ]

    write_tsv(

        summary_file,

        summary,

        summary_fields

    )

    # ========================================================
    # 17. FINAL REPORT
    # ========================================================

    print("\n" + "=" * 80)

    print("DNDS-PNPS SITE MATCHING COMPLETE")

    print("=" * 80)

    print(

        "Ancestral probability threshold:",

        THRESHOLD

    )

    print(

        f"Required mapping fraction: "

        f"{MIN_MAPPING_FRACTION:.2%}"

    )

    print(

        "Total gene-species comparisons:",

        len(summary)

    )

    print(

        "Total DNDS retained codons examined:",

        total_retained

    )

    print(

        "Total successfully mapped codons examined:",

        total_mapped

    )

    print(

        "Total filtered alignments written:",

        total_written

    )

    print("\nComparison status:")

    for status, count in sorted(
        statuses.items()
    ):

        print(

            f"{status}: {count}"

        )

    # --------------------------------------------------------
    # Reference match types
    # --------------------------------------------------------

    match_counts = Counter(

        row["match_type"]

        for row in summary

        if row["match_type"]

    )

    print("\nReference match types:")

    for match_type, count in sorted(

        match_counts.items()

    ):

        print(

            f"{match_type}: {count}"

        )

    # --------------------------------------------------------
    # Verify PRIMAURELIA mapping
    # --------------------------------------------------------

    print("\nPRIMAURELIA REFERENCE MAPPING")

    for species in [

        "primaurelia_clade_A",

        "primaurelia_clade_B"

    ]:

        dnds_label, reference, corrected = (

            SPECIES[species]

        )

        print(

            f"{species}: "

            f"{dnds_label} -> {corrected}, "

            f"reference={reference}"

        )

    print("\nSummary written to:")

    print(summary_file)

    print("\nOutput directory:")

    print(OUTROOT)


if __name__ == "__main__":

    main()
