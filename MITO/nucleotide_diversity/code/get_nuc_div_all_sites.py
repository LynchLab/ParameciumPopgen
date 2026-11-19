#!/usr/bin/env python3

from pathlib import Path
from collections import Counter

import numpy as np
import pandas as pd

from Bio import SeqIO


# ============================================================
# CONFIGURATION
# ============================================================

BASE = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/"
    "nucleotide_diversity/protein_coding/"
    "new_nuc_div_rev"
)

CODON_FOLDER = "codon_alignment"

DEGENERACY_FOLDER = "degeneracy_result"

PER_SITE_FOLDER = "per_site_pi"

MIN_VALID_SAMPLES = 2

VALID_BASES = set("ACGT")

OUTNAME = (
    "ALL_species_1_2_3_4fold_pi_summary_weighted_all_sites.csv"
)

PATTERN_OUTNAME = (
    "ALL_species_diversity_patterns_weighted_all_sites.csv"
)


# ============================================================
# DATASETS
# ============================================================

DATASETS = [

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
# CALCULATE NUCLEOTIDE DIVERSITY AT ONE SITE
# ============================================================

def calculate_site_pi(column):

    """
    Calculate nucleotide diversity using only A/C/G/T.

    Number of valid pairs:

        n * (n - 1) / 2

    Number of differences:

        Total pairs - identical pairs

    Per-site pi:

        Differences / total valid pairs
    """

    valid = [

        base.upper()

        for base in column

        if base.upper() in VALID_BASES

    ]

    n_valid = len(valid)

    counts = Counter(valid)

    n_pairs = (

        n_valid * (n_valid - 1) // 2

    )

    identical_pairs = sum(

        count * (count - 1) // 2

        for count in counts.values()

    )

    differences = (

        n_pairs - identical_pairs

    )

    if n_valid < MIN_VALID_SAMPLES:

        pi_site = np.nan

    else:

        pi_site = differences / n_pairs

    return {

        "n_valid_samples": n_valid,

        "n_valid_pairs": n_pairs,

        "n_pairwise_differences": differences,

        "pi_site": pi_site,

        "n_A": counts.get("A", 0),

        "n_C": counts.get("C", 0),

        "n_G": counts.get("G", 0),

        "n_T": counts.get("T", 0)

    }


# ============================================================
# LOAD DEGENERACY SEQUENCE
# ============================================================

def read_degeneracy(deg_file):

    with open(deg_file) as f:

        degeneracy = "".join(

            line.strip()

            for line in f

            if line.strip()

        )

    if not degeneracy:

        raise ValueError(

            f"Empty degeneracy file: {deg_file}"

        )

    invalid = set(degeneracy) - set("01234")

    if invalid:

        raise ValueError(

            f"Invalid degeneracy characters "
            f"in {deg_file}: {invalid}"

        )

    return degeneracy


# ============================================================
# CALCULATE PER-SITE PI FOR ONE GENE
# ============================================================

def calculate_gene_pi(
    species,
    gene,
    alignment_file,
    degeneracy_file
):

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

        rec.id for rec in records

    ]

    if len(ids) != len(set(ids)):

        raise ValueError(

            f"Duplicate sample IDs: {alignment_file}"

        )

    sequences = [

        str(rec.seq).upper()

        for rec in records

    ]

    lengths = {

        len(seq) for seq in sequences

    }

    if len(lengths) != 1:

        raise ValueError(

            f"Unequal alignment lengths: {alignment_file}"

        )

    aln_length = next(iter(lengths))

    if aln_length == 0:

        raise ValueError(

            f"Zero-length alignment: {alignment_file}"

        )

    if aln_length % 3 != 0:

        raise ValueError(

            f"Alignment length not divisible by 3: "
            f"{alignment_file}"

        )


    # --------------------------------------------------------
    # READ DEGENERACY
    # --------------------------------------------------------

    degeneracy = read_degeneracy(

        degeneracy_file

    )

    if len(degeneracy) != aln_length:

        raise ValueError(

            f"Degeneracy/alignment length mismatch: "
            f"{species}:{gene}\n"
            f"Alignment length: {aln_length}\n"
            f"Degeneracy length: {len(degeneracy)}"

        )

    n_sequences = len(sequences)

    n_all_gap_sequences = sum(

        set(seq) == {"-"}

        for seq in sequences

    )

    rows = []


    # ========================================================
    # PROCESS EVERY ALIGNMENT SITE
    # ========================================================

    for i in range(aln_length):

        column = [

            seq[i]

            for seq in sequences

        ]

        stats = calculate_site_pi(column)

        fold = int(degeneracy[i])

        coverage = (

            stats["n_valid_samples"]

            / n_sequences

        )

        rows.append({

            "species": species,

            "gene": gene,

            "position": i + 1,

            "codon_number": i // 3 + 1,

            "codon_position": i % 3 + 1,

            "degeneracy": fold,

            "is_0fold": int(fold == 0),

            "is_1fold": int(fold == 1),

            "is_2fold": int(fold == 2),

            "is_3fold": int(fold == 3),

            "is_4fold": int(fold == 4),

            "n_sequences": n_sequences,

            "n_valid_samples":
                stats["n_valid_samples"],

            "n_valid_pairs":
                stats["n_valid_pairs"],

            "n_pairwise_differences":
                stats["n_pairwise_differences"],

            "coverage": coverage,

            "pi_site": stats["pi_site"],

            "n_A": stats["n_A"],

            "n_C": stats["n_C"],

            "n_G": stats["n_G"],

            "n_T": stats["n_T"]

        })


    df = pd.DataFrame(rows)

    valid_sites = int(

        df["pi_site"].notna().sum()

    )

    print(

        f"[GENE] {gene:<18} "

        f"Samples={n_sequences:<4} "

        f"Length={aln_length:<6} "

        f"Callable={valid_sites:<6} "

        f"All-gap samples={n_all_gap_sequences}"

    )

    return df


# ============================================================
# GENERATE PER-SITE PI FILES FOR ONE DATASET
# ============================================================

def generate_per_site_pi(species):

    species_dir = BASE / species

    codon_dir = (

        species_dir / CODON_FOLDER

    )

    deg_dir = (

        species_dir / DEGENERACY_FOLDER

    )

    pi_dir = (

        species_dir / PER_SITE_FOLDER

    )

    if not codon_dir.is_dir():

        raise FileNotFoundError(

            f"Missing codon directory: {codon_dir}"

        )

    if not deg_dir.is_dir():

        raise FileNotFoundError(

            f"Missing degeneracy directory: {deg_dir}"

        )

    pi_dir.mkdir(

        parents=True,

        exist_ok=True

    )

    alignment_files = sorted(

        codon_dir.glob("*_codon_aligned.fna")

    )

    if not alignment_files:

        raise ValueError(

            f"No codon alignment files: {codon_dir}"

        )


    print("\n" + "=" * 100)

    print("PROCESSING:", species)

    print("=" * 100)

    print("Codon alignment:", codon_dir)

    print("Degeneracy:", deg_dir)

    print("Output:", pi_dir)

    print("Genes found:", len(alignment_files))


    all_gene_dfs = []

    failed_genes = []


    # ========================================================
    # PROCESS ALL GENES
    # ========================================================

    for alignment_file in alignment_files:

        gene = alignment_file.name.replace(

            "_codon_aligned.fna",

            ""

        )

        degeneracy_file = (

            deg_dir / f"{gene}.txt"

        )

        if not degeneracy_file.exists():

            reason = "Missing degeneracy file"

            print(

                f"[ERROR] {species}:{gene}: {reason}"

            )

            failed_genes.append({

                "species": species,

                "gene": gene,

                "reason": reason

            })

            continue

        try:

            gene_df = calculate_gene_pi(

                species,

                gene,

                alignment_file,

                degeneracy_file

            )

            output_file = (

                pi_dir /

                f"{gene}_per_site_pi.csv"

            )

            gene_df.to_csv(

                output_file,

                index=False,

                float_format="%.12f"

            )

            all_gene_dfs.append(gene_df)

        except Exception as e:

            print(

                f"[ERROR] {species}:{gene}: {e}"

            )

            failed_genes.append({

                "species": species,

                "gene": gene,

                "reason": str(e)

            })


    if not all_gene_dfs:

        raise ValueError(

            f"No genes successfully processed: {species}"

        )


    # ========================================================
    # COMBINE ALL GENES
    # ========================================================

    combined_df = pd.concat(

        all_gene_dfs,

        ignore_index=True

    )

    combined_file = (

        pi_dir /

        f"{species}_per_site_pi_ALL_GENES.csv"

    )

    combined_df.to_csv(

        combined_file,

        index=False,

        float_format="%.12f"

    )


    # --------------------------------------------------------
    # SAVE FAILED GENES
    # --------------------------------------------------------

    pd.DataFrame(

        failed_genes,

        columns=[

            "species",

            "gene",

            "reason"

        ]

    ).to_csv(

        pi_dir / "failed_genes.csv",

        index=False

    )

    print("\nCombined per-site file:")

    print(combined_file)

    print("Genes processed:", len(all_gene_dfs))

    print("Genes failed:", len(failed_genes))

    print("Total alignment sites:", len(combined_df))

    return combined_df, failed_genes


# ============================================================
# CALCULATE WEIGHTED AND UNWEIGHTED PI
# ============================================================

def calculate_pi_stats(sub):

    if sub.empty:

        return {

            "weighted_pi": np.nan,

            "unweighted_pi": np.nan,

            "n_sites": 0,

            "n_valid_pairs": 0,

            "sum_pairwise_differences": 0

        }

    total_pairs = int(

        sub["n_valid_pairs"].sum()

    )

    total_differences = int(

        sub["n_pairwise_differences"].sum()

    )

    if total_pairs <= 0:

        weighted_pi = np.nan

    else:

        weighted_pi = (

            total_differences / total_pairs

        )

    unweighted_pi = float(

        sub["pi_site"].mean()

    )

    return {

        "weighted_pi": weighted_pi,

        "unweighted_pi": unweighted_pi,

        "n_sites": len(sub),

        "n_valid_pairs": total_pairs,

        "sum_pairwise_differences":

            total_differences

    }


# ============================================================
# GET DIVERSITY PATTERN
# ============================================================

def get_pattern(
    pi1,
    pi_middle,
    pi4,
    middle_label
):

    if not np.all(

        np.isfinite([pi1, pi_middle, pi4])

    ):

        return "NA"

    values = [

        ("1-fold", pi1),

        (middle_label, pi_middle),

        ("4-fold", pi4)

    ]

    values = sorted(

        values,

        key=lambda x: x[1]

    )

    pattern = values[0][0]

    for i in range(1, len(values)):

        previous = values[i - 1][1]

        current = values[i][1]

        if current == previous:

            pattern += " = " + values[i][0]

        else:

            pattern += " < " + values[i][0]

    return pattern


# ============================================================
# EXPECTED DIVERSITY PATTERN
# ============================================================

def expected_pattern(pi1, pi_middle, pi4):

    if not np.all(

        np.isfinite([pi1, pi_middle, pi4])

    ):

        return pd.NA

    return bool(

        pi1 < pi_middle < pi4

    )


# ============================================================
# SUMMARIZE NUCLEOTIDE DIVERSITY FOR ONE SPECIES
# ============================================================

def summarize_dataset(species, df):

    n_sites_before_filter = len(df)

    n_genes_input = df["gene"].nunique()

    n_samples = int(

        df["n_sequences"].max()

    )


    # ========================================================
    # RETAIN ALL CALLABLE SITES
    # ========================================================

    # No minimum percentage coverage.
    #
    # Retain invariant sites.
    #
    # At least two callable A/C/G/T samples.

    df = df[

        (df["n_valid_samples"] >= MIN_VALID_SAMPLES)

        &

        (df["pi_site"].notna())

        &

        (df["n_valid_pairs"] > 0)

    ].copy()

    if df.empty:

        raise ValueError(

            f"No callable sites: {species}"

        )

    n_sites_after_filter = len(df)

    n_genes_used = df["gene"].nunique()


    # ========================================================
    # VALIDATE PI VALUES
    # ========================================================

    if (

        (df["pi_site"] < 0)

        |

        (df["pi_site"] > 1)

    ).any():

        raise ValueError(

            f"Invalid pi values: {species}"

        )


    # ========================================================
    # COVERAGE DIAGNOSTICS
    # ========================================================

    # Sites below 60% are INCLUDED.

    below_060 = df[

        df["coverage"] < 0.60

    ]

    n_sites_below_060 = len(

        below_060

    )

    n_pairs_below_060 = int(

        below_060["n_valid_pairs"].sum()

    )

    total_pairs = int(

        df["n_valid_pairs"].sum()

    )

    percent_sites_below_060 = (

        100 * n_sites_below_060 / len(df)

    )

    percent_pairs_below_060 = (

        100 * n_pairs_below_060 / total_pairs

    )


    # ========================================================
    # OVERALL CODING NUCLEOTIDE DIVERSITY
    # ========================================================

    overall_stats = calculate_pi_stats(df)


    # ========================================================
    # INDIVIDUAL DEGENERACY CLASSES
    # ========================================================

    stats0 = calculate_pi_stats(

        df[df["is_0fold"] == 1]

    )

    stats1 = calculate_pi_stats(

        df[df["is_1fold"] == 1]

    )

    stats2 = calculate_pi_stats(

        df[df["is_2fold"] == 1]

    )

    stats3 = calculate_pi_stats(

        df[df["is_3fold"] == 1]

    )

    stats4 = calculate_pi_stats(

        df[df["is_4fold"] == 1]

    )


    # ========================================================
    # COMBINED 2-FOLD AND 3-FOLD SITES
    # ========================================================

    fold23 = df[

        (df["is_2fold"] == 1)

        |

        (df["is_3fold"] == 1)

    ].copy()

    stats23 = calculate_pi_stats(

        fold23

    )


    # --------------------------------------------------------
    # Arithmetic mean for comparison only
    # --------------------------------------------------------

    pi23_arithmetic = (

        stats2["weighted_pi"]

        +

        stats3["weighted_pi"]

    ) / 2


    # ========================================================
    # EXTRACT WEIGHTED DIVERSITY VALUES
    # ========================================================

    pi1 = stats1["weighted_pi"]

    pi2 = stats2["weighted_pi"]

    pi3 = stats3["weighted_pi"]

    pi4 = stats4["weighted_pi"]

    pi23 = stats23["weighted_pi"]


    # ========================================================
    # DIVERSITY PATTERNS
    # ========================================================

    pattern_124 = get_pattern(

        pi1,

        pi2,

        pi4,

        "2-fold"

    )

    pattern_134 = get_pattern(

        pi1,

        pi3,

        pi4,

        "3-fold"

    )

    pattern_1234 = get_pattern(

        pi1,

        pi23,

        pi4,

        "2+3-fold"

    )

    expected_124 = expected_pattern(

        pi1,

        pi2,

        pi4

    )

    expected_134 = expected_pattern(

        pi1,

        pi3,

        pi4

    )

    expected_1234 = expected_pattern(

        pi1,

        pi23,

        pi4

    )


    # ========================================================
    # GENERAL RESULTS
    # ========================================================

    result = {

        "species": species,

        "n_samples": n_samples,

        "n_genes_input": n_genes_input,

        "n_genes_used": n_genes_used,

        "min_coverage": 0.0,

        "coverage_filter_applied": False,

        "min_valid_samples": MIN_VALID_SAMPLES,

        "n_sites_before_filter":

            n_sites_before_filter,

        "n_valid_sites_overall":

            n_sites_after_filter,

        "n_sites_removed":

            n_sites_before_filter

            - n_sites_after_filter,

        "minimum_observed_coverage":

            df["coverage"].min(),

        "mean_observed_coverage":

            df["coverage"].mean(),

        "n_sites_below_060":

            n_sites_below_060,

        "percent_sites_below_060":

            percent_sites_below_060,

        "n_pairs_below_060":

            n_pairs_below_060,

        "percent_pairs_below_060":

            percent_pairs_below_060,

        "pi_overall_coding":

            overall_stats["weighted_pi"],

        "pi_overall_coding_unweighted":

            overall_stats["unweighted_pi"],

        "n_valid_pairs_overall":

            overall_stats["n_valid_pairs"],

        "sum_pairwise_differences_overall":

            overall_stats["sum_pairwise_differences"],

        "difference_overall":

            overall_stats["weighted_pi"]

            -

            overall_stats["unweighted_pi"]

    }


    # ========================================================
    # ADD DEGENERACY CLASS RESULTS
    # ========================================================

    for label, stats in [

        ("0fold", stats0),

        ("1fold", stats1),

        ("2fold", stats2),

        ("3fold", stats3),

        ("4fold", stats4)

    ]:

        result[f"pi_{label}"] = (

            stats["weighted_pi"]

        )

        result[f"pi_{label}_unweighted"] = (

            stats["unweighted_pi"]

        )

        result[f"n_sites_{label}"] = (

            stats["n_sites"]

        )

        result[f"n_valid_pairs_{label}"] = (

            stats["n_valid_pairs"]

        )

        result[f"sum_pairwise_differences_{label}"] = (

            stats["sum_pairwise_differences"]

        )

        result[f"difference_{label}"] = (

            stats["weighted_pi"]

            -

            stats["unweighted_pi"]

        )


    # ========================================================
    # COMBINED 2+3-FOLD AND PATTERNS
    # ========================================================

    result.update({

        "pi_2_3fold_weighted":

            stats23["weighted_pi"],

        "pi_2_3fold_unweighted":

            stats23["unweighted_pi"],

        "pi_2_3fold_arithmetic":

            pi23_arithmetic,

        "n_sites_2_3fold":

            stats23["n_sites"],

        "n_valid_pairs_2_3fold":

            stats23["n_valid_pairs"],

        "sum_pairwise_differences_2_3fold":

            stats23["sum_pairwise_differences"],

        "pattern_1_2_4":

            pattern_124,

        "pattern_1_3_4":

            pattern_134,

        "pattern_1_23_4":

            pattern_1234,

        "expected_pattern_1_2_4":

            expected_124,

        "expected_pattern_1_3_4":

            expected_134,

        "expected_pattern_1_23_4":

            expected_1234

    })


    # ========================================================
    # PRINT DATASET RESULTS
    # ========================================================

    print("\n" + "-" * 85)

    print("NUCLEOTIDE DIVERSITY:", species)

    print("-" * 85)

    print("Maximum sample size:", n_samples)

    print("Genes used:", n_genes_used)

    print("Sites before filtering:", n_sites_before_filter)

    print("Callable sites:", n_sites_after_filter)

    print(

        "Total valid pair-site comparisons:",

        total_pairs

    )

    print(

        "Sites below 60% coverage:",

        n_sites_below_060

    )

    print(

        "Percentage of sites below 60%:",

        f"{percent_sites_below_060:.2f}%"

    )

    print(

        "Percentage of valid pairs below 60%:",

        f"{percent_pairs_below_060:.2f}%"

    )

    print("\nPAIR-WEIGHTED PI")

    print(

        f"Overall  : "

        f"{overall_stats['weighted_pi']:.8f}"

    )

    print(

        f"Unclassified (0): "

        f"{stats0['weighted_pi']:.8f}"

    )

    print(f"1-fold   : {pi1:.8f}")

    print(f"2-fold   : {pi2:.8f}")

    print(f"3-fold   : {pi3:.8f}")

    print(f"4-fold   : {pi4:.8f}")

    print(f"2+3-fold : {pi23:.8f}")

    print("\nDIVERSITY PATTERNS")

    print("1, 2, 4-fold   :", pattern_124)

    print("1, 3, 4-fold   :", pattern_134)

    print("1, 2+3, 4-fold :", pattern_1234)

    return result


# ============================================================
# MAIN
# ============================================================

def main():

    if not BASE.is_dir():

        raise SystemExit(

            f"Missing input directory: {BASE}"

        )

    print("\n" + "=" * 100)

    print("PAIR-WEIGHTED CODING NUCLEOTIDE DIVERSITY")

    print("ALL CALLABLE SITES - NO COVERAGE FILTER")

    print("=" * 100)

    print("Input directory:", BASE)

    print("Expected datasets:", len(DATASETS))

    print("Minimum valid samples:", MIN_VALID_SAMPLES)

    print("Coverage threshold: NONE")

    print("Weight: number of valid sample pairs")


    rows = []

    all_failed_genes = []

    failed_datasets = []


    # ========================================================
    # PROCESS ALL DATASETS
    # ========================================================

    for species in DATASETS:

        try:

            df, failed_genes = generate_per_site_pi(

                species

            )

            all_failed_genes.extend(

                failed_genes

            )

            result = summarize_dataset(

                species,

                df

            )

            rows.append(result)

        except Exception as e:

            print(

                f"[FAILED DATASET] {species}: {e}"

            )

            failed_datasets.append({

                "species": species,

                "reason": str(e)

            })


    # ========================================================
    # SAVE FAILURE REPORTS
    # ========================================================

    failed_genes_file = (

        BASE / "ALL_failed_genes.csv"

    )

    pd.DataFrame(

        all_failed_genes,

        columns=[

            "species",

            "gene",

            "reason"

        ]

    ).to_csv(

        failed_genes_file,

        index=False

    )

    failed_datasets_file = (

        BASE / "ALL_failed_datasets.csv"

    )

    pd.DataFrame(

        failed_datasets,

        columns=[

            "species",

            "reason"

        ]

    ).to_csv(

        failed_datasets_file,

        index=False

    )

    if not rows:

        raise SystemExit(

            "No datasets successfully summarized."

        )


    # ========================================================
    # CREATE COMBINED SUMMARY
    # ========================================================

    out_df = pd.DataFrame(rows)

    out_df = out_df.sort_values(

        "pi_overall_coding",

        ascending=False

    ).reset_index(drop=True)


    # ========================================================
    # SAVE COMPLETE RESULTS
    # ========================================================

    out_file = BASE / OUTNAME

    out_df.to_csv(

        out_file,

        index=False,

        float_format="%.8f"

    )


    # ========================================================
    # PRINT WEIGHTED NUCLEOTIDE DIVERSITY
    # ========================================================

    print("\n" + "=" * 120)

    print("PAIR-WEIGHTED NUCLEOTIDE DIVERSITY")

    print("=" * 120)

    display_cols = [

        "species",

        "n_samples",

        "n_genes_used",

        "pi_overall_coding",

        "pi_1fold",

        "pi_2fold",

        "pi_3fold",

        "pi_2_3fold_weighted",

        "pi_4fold"

    ]

    print(

        out_df[display_cols].to_string(

            index=False,

            float_format=lambda x: f"{x:.8f}"

        )

    )


    # ========================================================
    # SAVE COMPACT TABLE
    # ========================================================

    compact_file = (

        BASE /

        "ALL_species_compact_pi_summary_all_sites.csv"

    )

    compact_cols = [

        "species",

        "n_samples",

        "n_genes_used",

        "pi_overall_coding",

        "pi_1fold",

        "pi_2_3fold_weighted",

        "pi_4fold"

    ]

    out_df[compact_cols].to_csv(

        compact_file,

        index=False,

        float_format="%.8f"

    )


    # ========================================================
    # PRINT NUMBER OF RETAINED SITES
    # ========================================================

    print("\n" + "=" * 120)

    print("NUMBER OF RETAINED SITES")

    print("=" * 120)

    site_cols = [

        "species",

        "n_valid_sites_overall",

        "n_sites_0fold",

        "n_sites_1fold",

        "n_sites_2fold",

        "n_sites_3fold",

        "n_sites_2_3fold",

        "n_sites_4fold"

    ]

    print(

        out_df[site_cols].to_string(

            index=False

        )

    )


    # ========================================================
    # PRINT VALID PAIR-SITE COMPARISONS
    # ========================================================

    print("\n" + "=" * 120)

    print("TOTAL VALID PAIR-SITE COMPARISONS")

    print("=" * 120)

    pair_cols = [

        "species",

        "n_valid_pairs_overall",

        "n_valid_pairs_1fold",

        "n_valid_pairs_2fold",

        "n_valid_pairs_3fold",

        "n_valid_pairs_2_3fold",

        "n_valid_pairs_4fold"

    ]

    print(

        out_df[pair_cols].to_string(

            index=False

        )

    )


    # ========================================================
    # COVERAGE DIAGNOSTICS
    # ========================================================

    print("\n" + "=" * 120)

    print("SITES BELOW 60% COVERAGE - RETAINED")

    print("=" * 120)

    coverage_cols = [

        "species",

        "minimum_observed_coverage",

        "mean_observed_coverage",

        "n_sites_below_060",

        "percent_sites_below_060",

        "n_pairs_below_060",

        "percent_pairs_below_060"

    ]

    print(

        out_df[coverage_cols].to_string(

            index=False,

            float_format=lambda x: f"{x:.4f}"

        )

    )

    coverage_file = (

        BASE /

        "ALL_species_coverage_diagnostics_all_sites.csv"

    )

    out_df[coverage_cols].to_csv(

        coverage_file,

        index=False,

        float_format="%.8f"

    )


    # ========================================================
    # PRINT DIVERSITY PATTERNS
    # ========================================================

    print("\n" + "=" * 120)

    print("DIVERSITY PATTERNS FOR EACH SPECIES")

    print("=" * 120)

    pattern_cols = [

        "species",

        "pattern_1_2_4",

        "pattern_1_3_4",

        "pattern_1_23_4"

    ]

    print(

        out_df[pattern_cols].to_string(

            index=False

        )

    )


    # ========================================================
    # SAVE SEPARATE PATTERN TABLE
    # ========================================================

    pattern_output_cols = [

        "species",

        "pi_1fold",

        "pi_2fold",

        "pi_3fold",

        "pi_2_3fold_weighted",

        "pi_2_3fold_arithmetic",

        "pi_4fold",

        "pattern_1_2_4",

        "pattern_1_3_4",

        "pattern_1_23_4",

        "expected_pattern_1_2_4",

        "expected_pattern_1_3_4",

        "expected_pattern_1_23_4"

    ]

    pattern_file = BASE / PATTERN_OUTNAME

    out_df[pattern_output_cols].to_csv(

        pattern_file,

        index=False,

        float_format="%.8f"

    )


    # ========================================================
    # SUMMARIZE EXPECTED DIVERSITY PATTERNS
    # ========================================================

    print("\n" + "=" * 100)

    print("SUMMARY OF EXPECTED DIVERSITY PATTERNS")

    print("=" * 100)

    for label, column in [

        (

            "1-fold < 2-fold < 4-fold",

            "expected_pattern_1_2_4"

        ),

        (

            "1-fold < 3-fold < 4-fold",

            "expected_pattern_1_3_4"

        ),

        (

            "1-fold < 2+3-fold < 4-fold",

            "expected_pattern_1_23_4"

        )

    ]:

        valid = out_df[column].dropna()

        n_expected = int(

            (valid == True).sum()

        )

        n_unexpected = int(

            (valid == False).sum()

        )

        n_total = len(valid)

        percentage = (

            100 * n_expected / n_total

            if n_total > 0

            else np.nan

        )

        print(f"\n{label}")

        print(

            f"Expected pattern: "

            f"{n_expected}/{n_total}"

        )

        print(

            f"Unexpected pattern: "

            f"{n_unexpected}/{n_total}"

        )

        print(

            f"Percentage expected: "

            f"{percentage:.2f}%"

        )


    # ========================================================
    # FINAL SUMMARY
    # ========================================================

    print("\n" + "=" * 100)

    print("ANALYSIS COMPLETE")

    print("=" * 100)

    print("Expected datasets:", len(DATASETS))

    print("Successful datasets:", len(out_df))

    print("Failed datasets:", len(failed_datasets))

    print("Failed genes:", len(all_failed_genes))

    print("Coverage filter applied: NO")

    print("Minimum valid samples: 2")

    print("\nSaved files:")

    print(out_file)

    print(compact_file)

    print(pattern_file)

    print(coverage_file)

    print(failed_genes_file)

    print(failed_datasets_file)

    if failed_datasets or all_failed_genes:

        raise SystemExit(1)


if __name__ == "__main__":

    main()
