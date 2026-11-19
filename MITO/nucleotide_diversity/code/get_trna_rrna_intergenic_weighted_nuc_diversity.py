#!/usr/bin/env python3

from pathlib import Path
from Bio import SeqIO
from collections import Counter

import math
import pandas as pd


# ============================================================
# CONFIGURATION
# ============================================================

BASE_DIR = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/"
    "reference_annotation/clade_revision_corrected"
)

OUT_DIR = BASE_DIR / "nucleotide_diversity_weighted"

VALID = {"A", "C", "G", "T"}

CATEGORIES = ["tRNA", "rRNA", "intergenic"]

COVERAGE_THRESHOLDS = {
    "0.60": 0.60,
    "all_sites": 0.0
}

MIN_VALID_SAMPLES = 2

# False: original extracted regional alignments
# True: filtered regional alignments

USE_FILTERED = False


# ============================================================
# FINAL CORRECTED WHOLE-GENOME SAMPLE COUNTS
# ============================================================

DATASETS = {
    "biaurelia": 33,
    "bursaria": 34,
    "caud_A": 27,
    "caud_B": 38,
    "multi": 8,
    "pfoki": 38,
    "pquin": 10,
    "prima_A": 23,
    "prima_B": 27,
    "quadecaurelia": 2,
    "sexaurelia": 18,
    "tetraurelia": 24,
    "triaurelia": 13,
    "tribursaria": 8
}


# ============================================================
# SPECIES NAMES
# ============================================================

SPECIES_NAMES = {
    "biaurelia": "P. biaurelia",
    "bursaria": "P. protobursaria",
    "caud_A": "P. caudatum Clade A",
    "caud_B": "P. caudatum Clade B",
    "multi": "P. multimicronucleatum",
    "pfoki": "P. fokini",
    "pquin": "P. quindecaurelia",
    "prima_A": "P. primaurelia Clade A",
    "prima_B": "P. primaurelia Clade B",
    "quadecaurelia": "P. quadecaurelia",
    "sexaurelia": "P. sexaurelia",
    "tetraurelia": "P. tetraurelia",
    "triaurelia": "P. triaurelia",
    "tribursaria": "P. tritobursaria"
}


# ============================================================
# CALCULATE SITE-SPECIFIC PI AND PAIR COUNTS
# ============================================================

def site_pi(chars):

    bases = [
        c.upper()
        for c in chars
        if c.upper() in VALID
    ]

    n = len(bases)

    if n < MIN_VALID_SAMPLES:

        return n, 0, 0, math.nan

    counts = Counter(bases)

    # Total valid unordered pairs.

    total_pairs = n * (n - 1) // 2

    # Number of identical nucleotide pairs.

    same_pairs = sum(
        count * (count - 1) // 2
        for count in counts.values()
    )

    # Number of differing nucleotide pairs.

    diff_pairs = total_pairs - same_pairs

    # Per-site nucleotide diversity.

    pi = diff_pairs / total_pairs

    return n, total_pairs, diff_pairs, pi


# ============================================================
# INITIALIZE COUNTERS
# ============================================================

def initialize_stats():

    return {

        "n_valid_sites": 0,

        "n_invariant_sites": 0,

        "n_polymorphic_sites": 0,

        "sum_n_pairs": 0,

        "sum_n_diffs": 0,

        "sum_pi_sites": 0.0,

        "sum_callable_samples": 0

    }


# ============================================================
# UPDATE STATISTICS
# ============================================================

def update_stats(stats, n_valid, pairs, diffs, pi):

    stats["n_valid_sites"] += 1

    stats["sum_n_pairs"] += pairs

    stats["sum_n_diffs"] += diffs

    stats["sum_pi_sites"] += pi

    stats["sum_callable_samples"] += n_valid

    if diffs == 0:

        stats["n_invariant_sites"] += 1

    else:

        stats["n_polymorphic_sites"] += 1


# ============================================================
# CALCULATE FINAL WEIGHTED PI
# ============================================================

def finalize_stats(stats):

    total_pairs = stats["sum_n_pairs"]

    total_diffs = stats["sum_n_diffs"]

    total_sites = stats["n_valid_sites"]


    # --------------------------------------------------------
    # PAIR-WEIGHTED NUCLEOTIDE DIVERSITY
    # --------------------------------------------------------

    # Sum of all pairwise differences /
    # Sum of all valid pairwise comparisons.

    weighted_pi = (

        total_diffs / total_pairs

        if total_pairs > 0

        else math.nan

    )


    # --------------------------------------------------------
    # UNWEIGHTED NUCLEOTIDE DIVERSITY
    # --------------------------------------------------------

    # Arithmetic mean of individual site diversity values.

    unweighted_pi = (

        stats["sum_pi_sites"] / total_sites

        if total_sites > 0

        else math.nan

    )


    # --------------------------------------------------------
    # MEAN NUMBER OF CALLABLE SAMPLES
    # --------------------------------------------------------

    mean_callable_samples = (

        stats["sum_callable_samples"] / total_sites

        if total_sites > 0

        else math.nan

    )


    return {

        "pi_pair_weighted": weighted_pi,

        "pi_unweighted": unweighted_pi,

        "n_valid_sites": total_sites,

        "n_invariant_sites":
            stats["n_invariant_sites"],

        "n_polymorphic_sites":
            stats["n_polymorphic_sites"],

        "sum_n_pairs": total_pairs,

        "sum_n_diffs": total_diffs,

        "mean_callable_samples":
            mean_callable_samples

    }


# ============================================================
# PROCESS ONE REGIONAL ALIGNMENT
# ============================================================

def pi_for_alignment(fasta_file, expected_n):

    records = list(
        SeqIO.parse(
            str(fasta_file),
            "fasta"
        )
    )

    if not records:

        raise ValueError(
            "Empty alignment: {}".format(fasta_file)
        )


    # --------------------------------------------------------
    # VALIDATE SAMPLE IDS
    # --------------------------------------------------------

    ids = [
        rec.id for rec in records
    ]

    if len(ids) != len(set(ids)):

        raise ValueError(
            "Duplicate sequence IDs: {}".format(
                fasta_file
            )
        )


    # --------------------------------------------------------
    # LOAD SEQUENCES
    # --------------------------------------------------------

    seqs = [
        str(rec.seq).upper()
        for rec in records
    ]

    n_sequences = len(seqs)

    alignment_length = len(seqs[0])

    if any(
        len(s) != alignment_length
        for s in seqs
    ):

        raise ValueError(
            "Unequal alignment lengths: {}".format(
                fasta_file
            )
        )


    # --------------------------------------------------------
    # VALIDATE SAMPLE COUNTS
    # --------------------------------------------------------

    # The full whole-genome sample size is used as the
    # coverage denominator.
    #
    # Missing isolates remain accounted for when
    # calculating the minimum coverage threshold.

    if n_sequences > expected_n:

        raise ValueError(

            "Alignment contains more sequences than "
            "the expected whole-genome sample size: "
            "{}".format(fasta_file)

        )


    # --------------------------------------------------------
    # CALCULATE MINIMUM SAMPLES FOR 60% COVERAGE
    # --------------------------------------------------------

    required_060 = max(

        MIN_VALID_SAMPLES,

        (3 * expected_n + 4) // 5

    )


    # --------------------------------------------------------
    # INITIALIZE BOTH COVERAGE ANALYSES
    # --------------------------------------------------------

    stats_060 = initialize_stats()

    stats_all = initialize_stats()


    # ========================================================
    # PROCESS EVERY ALIGNMENT POSITION
    # ========================================================

    for i in range(alignment_length):

        chars = [
            seq[i]
            for seq in seqs
        ]

        n_valid, pairs, diffs, pi = site_pi(chars)


        # ----------------------------------------------------
        # ALL CALLABLE SITES
        # ----------------------------------------------------

        # No minimum percentage coverage.
        # Require at least two valid A/C/G/T samples.

        if n_valid >= MIN_VALID_SAMPLES:

            update_stats(

                stats_all,

                n_valid,

                pairs,

                diffs,

                pi

            )


        # ----------------------------------------------------
        # 60% COVERAGE FILTER
        # ----------------------------------------------------

        if n_valid >= required_060:

            update_stats(

                stats_060,

                n_valid,

                pairs,

                diffs,

                pi

            )


    return {

        "0.60": stats_060,

        "all_sites": stats_all,

        "n_sequences": n_sequences,

        "alignment_length": alignment_length,

        "sample_ids": set(ids)

    }


# ============================================================
# POOL COUNTS ACROSS REGIONS
# ============================================================

def merge_stats(total, region_stats):

    for key in total:

        total[key] += region_stats[key]


# ============================================================
# SUMMARIZE ONE GENOMIC CATEGORY
# ============================================================

def summarize_category(
    species,
    category,
    folder,
    expected_n
):

    fasta_files = sorted(
        folder.glob("*.fasta")
    )


    # --------------------------------------------------------
    # INITIALIZE CATEGORY-LEVEL COUNTERS
    # --------------------------------------------------------

    total_stats = {

        "0.60": initialize_stats(),

        "all_sites": initialize_stats()

    }

    total_alignment_length = 0

    max_n_sequences = 0

    region_rows = []

    all_sample_ids = set()


    # ========================================================
    # PROCESS INDIVIDUAL REGIONAL ALIGNMENTS
    # ========================================================

    for fasta in fasta_files:

        result = pi_for_alignment(

            fasta,

            expected_n

        )

        total_alignment_length += (
            result["alignment_length"]
        )

        max_n_sequences = max(

            max_n_sequences,

            result["n_sequences"]

        )

        all_sample_ids.update(
            result["sample_ids"]
        )


        # ----------------------------------------------------
        # PROCESS BOTH COVERAGE THRESHOLDS
        # ----------------------------------------------------

        for label, threshold in COVERAGE_THRESHOLDS.items():

            # Pool raw pair counts rather than
            # averaging per-region diversity estimates.

            merge_stats(

                total_stats[label],

                result[label]

            )

            region_summary = finalize_stats(
                result[label]
            )


            # ------------------------------------------------
            # SAVE INDIVIDUAL REGION STATISTICS
            # ------------------------------------------------

            region_rows.append({

                "dataset": species,

                "species": SPECIES_NAMES[species],

                "category": category,

                "region": fasta.stem,

                "coverage_filter": label,

                "minimum_coverage": threshold,

                "n_samples_whole_genome":
                    expected_n,

                "n_sequences_alignment":
                    result["n_sequences"],

                "alignment_length":
                    result["alignment_length"],

                **region_summary

            })


    # --------------------------------------------------------
    # VALIDATE UNIQUE SAMPLE COUNTS ACROSS ALL REGIONS
    # --------------------------------------------------------

    if len(all_sample_ids) > expected_n:

        raise ValueError(

            "{} {}: inconsistent sample IDs across "
            "regional alignments".format(

                species,

                category

            )

        )


    # ========================================================
    # FINAL CATEGORY-LEVEL SUMMARY
    # ========================================================

    category_rows = []

    for label, threshold in COVERAGE_THRESHOLDS.items():

        summary = finalize_stats(
            total_stats[label]
        )

        retained_sites = summary["n_valid_sites"]


        # ----------------------------------------------------
        # PERCENTAGE OF RETAINED ALIGNMENT SITES
        # ----------------------------------------------------

        retained_percent = (

            100.0 * retained_sites
            / total_alignment_length

            if total_alignment_length > 0

            else math.nan

        )


        # ----------------------------------------------------
        # MINIMUM CALLABLE SAMPLE COUNT
        # ----------------------------------------------------

        required_samples = (

            max(

                MIN_VALID_SAMPLES,

                (3 * expected_n + 4) // 5

            )

            if label == "0.60"

            else MIN_VALID_SAMPLES

        )


        # ----------------------------------------------------
        # DETERMINE ANALYSIS STATUS
        # ----------------------------------------------------

        if not fasta_files:

            status = "no_region_files"

        elif retained_sites == 0:

            status = "no_callable_sites"

        else:

            status = "ok"


        # ----------------------------------------------------
        # SAVE CATEGORY SUMMARY
        # ----------------------------------------------------

        row = {

            "dataset": species,

            "species": SPECIES_NAMES[species],

            "category": category,

            "coverage_filter": label,

            "minimum_coverage": threshold,

            "minimum_callable_samples":
                required_samples,

            "n_samples_whole_genome":
                expected_n,

            "n_sequences":
                max_n_sequences,

            "n_unique_samples":
                len(all_sample_ids),

            "n_region_files":
                len(fasta_files),

            "alignment_length":
                total_alignment_length,

            "retained_percent":
                retained_percent,

            **summary,

            "status": status

        }

        category_rows.append(row)


        # ----------------------------------------------------
        # PRINT CATEGORY RESULTS
        # ----------------------------------------------------

        print(

            "[{}] {} | {} | {} | "
            "sites={} | pairs={} | pi={:.8f}".format(

                status,

                species,

                category,

                label,

                summary["n_valid_sites"],

                summary["sum_n_pairs"],

                summary["pi_pair_weighted"]

            )

        )

    return category_rows, region_rows


# ============================================================
# HANDLE MISSING OR FAILED CATEGORIES
# ============================================================

def missing_rows(
    species,
    category,
    expected_n,
    status
):

    rows = []

    for label, threshold in COVERAGE_THRESHOLDS.items():

        empty = finalize_stats(
            initialize_stats()
        )

        rows.append({

            "dataset": species,

            "species": SPECIES_NAMES[species],

            "category": category,

            "coverage_filter": label,

            "minimum_coverage": threshold,

            "minimum_callable_samples": (

                max(

                    MIN_VALID_SAMPLES,

                    (3 * expected_n + 4) // 5

                )

                if label == "0.60"

                else MIN_VALID_SAMPLES

            ),

            "n_samples_whole_genome":
                expected_n,

            "n_sequences": 0,

            "n_unique_samples": 0,

            "n_region_files": 0,

            "alignment_length": 0,

            "retained_percent": math.nan,

            **empty,

            "status": status

        })

    return rows


# ============================================================
# MAIN ANALYSIS
# ============================================================

def main():

    if not BASE_DIR.is_dir():

        raise SystemExit(
            f"Missing base directory: {BASE_DIR}"
        )

    OUT_DIR.mkdir(

        parents=True,

        exist_ok=True

    )

    all_rows = []

    all_region_rows = []

    failures = []


    # ========================================================
    # PRINT ANALYSIS CONFIGURATION
    # ========================================================

    print("=" * 100)

    print("PAIR-WEIGHTED RNA AND INTERGENIC DIVERSITY")

    print("=" * 100)

    print("Base directory:", BASE_DIR)

    print("Output directory:", OUT_DIR)

    print("Datasets:", len(DATASETS))

    print(

        "Total expected whole-genome samples:",

        sum(DATASETS.values())

    )

    print("Coverage filters: 60% and all callable sites")

    print("Minimum valid samples:", MIN_VALID_SAMPLES)

    print("Weight: number of valid sequence pairs per site")

    print("Filtered regional alignments:", USE_FILTERED)


    # ========================================================
    # PROCESS ALL SPECIES AND CLADES
    # ========================================================

    for species, expected_n in DATASETS.items():

        print("\n" + "=" * 80)

        print("PROCESSING:", species)

        print("Species:", SPECIES_NAMES[species])

        print("Whole-genome samples:", expected_n)

        print(

            "Minimum samples for 60% coverage:",

            max(

                MIN_VALID_SAMPLES,

                (3 * expected_n + 4) // 5

            )

        )

        print("=" * 80)


        # ----------------------------------------------------
        # REGIONAL ALIGNMENT DIRECTORY
        # ----------------------------------------------------

        per_region = (

            BASE_DIR

            / species

            / "per_region_alignment"

        )


        # ====================================================
        # PROCESS TRNA, RRNA AND INTERGENIC REGIONS
        # ====================================================

        for category in CATEGORIES:

            folder_name = (

                category + "_filtered"

                if USE_FILTERED

                else category

            )

            folder = per_region / folder_name


            # ------------------------------------------------
            # CHECK INPUT FOLDER
            # ------------------------------------------------

            if not folder.is_dir():

                print("[MISSING]", folder)

                all_rows.extend(

                    missing_rows(

                        species,

                        category,

                        expected_n,

                        "missing_folder"

                    )

                )

                failures.append(

                    (

                        species,

                        category,

                        "missing_folder"

                    )

                )

                continue


            # ------------------------------------------------
            # CALCULATE CATEGORY-LEVEL DIVERSITY
            # ------------------------------------------------

            try:

                category_rows, region_rows = (

                    summarize_category(

                        species,

                        category,

                        folder,

                        expected_n

                    )

                )

                all_rows.extend(category_rows)

                all_region_rows.extend(region_rows)


            except Exception as e:

                print(

                    "[ERROR] {} {}: {}".format(

                        species,

                        category,

                        e

                    )

                )

                all_rows.extend(

                    missing_rows(

                        species,

                        category,

                        expected_n,

                        "error:" + str(e)

                    )

                )

                failures.append(

                    (

                        species,

                        category,

                        str(e)

                    )

                )


    # ========================================================
    # SAVE FULL SUMMARY
    # ========================================================

    df = pd.DataFrame(all_rows)

    full_out = (

        OUT_DIR /

        "ALL_species_trna_rrna_intergenic_pi_weighted.tsv"

    )

    df.to_csv(

        full_out,

        sep="\t",

        index=False,

        float_format="%.10f",

        na_rep="NA"

    )


    # ========================================================
    # SAVE INDIVIDUAL COVERAGE SUMMARIES
    # ========================================================

    for label in COVERAGE_THRESHOLDS:

        sub = df[

            df["coverage_filter"] == label

        ].copy()

        outfile = (

            OUT_DIR /

            "ALL_species_trna_rrna_intergenic_"
            "pi_weighted_{}.tsv".format(label)

        )

        sub.to_csv(

            outfile,

            sep="\t",

            index=False,

            float_format="%.10f",

            na_rep="NA"

        )


        # ====================================================
        # WIDE FORMAT FOR MANUSCRIPT TABLE
        # ====================================================

        wide = sub.pivot(

            index="dataset",

            columns="category",

            values="pi_pair_weighted"

        )


        # ----------------------------------------------------
        # ARRANGE DATASETS AND COLUMNS
        # ----------------------------------------------------

        wide = wide.reindex(

            index=list(DATASETS),

            columns=[

                "rRNA",

                "intergenic",

                "tRNA"

            ]

        )


        # ----------------------------------------------------
        # ADD SAMPLE COUNTS
        # ----------------------------------------------------

        wide.insert(

            0,

            "n_samples",

            [DATASETS[x] for x in wide.index]

        )


        # ----------------------------------------------------
        # ADD SPECIES NAMES
        # ----------------------------------------------------

        wide.insert(

            0,

            "species",

            [SPECIES_NAMES[x] for x in wide.index]

        )

        wide = wide.reset_index()


        # ----------------------------------------------------
        # SAVE COMPACT SUMMARY
        # ----------------------------------------------------

        wide_out = (

            OUT_DIR /

            "ALL_species_pi_compact_weighted_{}.tsv"
            .format(label)

        )

        wide.to_csv(

            wide_out,

            sep="\t",

            index=False,

            float_format="%.8f",

            na_rep="NA"

        )


        # ----------------------------------------------------
        # PRINT COMPACT SUMMARY
        # ----------------------------------------------------

        print("\n" + "=" * 110)

        print("FINAL SUMMARY:", label)

        print("=" * 110)

        print(

            wide.to_string(

                index=False,

                float_format=lambda x:
                    "{:.8f}".format(x)

            )

        )


    # ========================================================
    # SAVE PER-REGION RESULTS
    # ========================================================

    if all_region_rows:

        region_df = pd.DataFrame(
            all_region_rows
        )

        region_out = (

            OUT_DIR /

            "ALL_species_per_region_pi_weighted.tsv"

        )

        region_df.to_csv(

            region_out,

            sep="\t",

            index=False,

            float_format="%.10f",

            na_rep="NA"

        )


    # ========================================================
    # COMPARE 60% COVERAGE AND ALL CALLABLE SITES
    # ========================================================

    comparison_cols = [

        "dataset",

        "species",

        "category",

        "pi_pair_weighted",

        "n_valid_sites",

        "sum_n_pairs",

        "sum_n_diffs"

    ]


    # --------------------------------------------------------
    # 60% COVERAGE RESULTS
    # --------------------------------------------------------

    df060 = df[

        df["coverage_filter"] == "0.60"

    ][comparison_cols].copy()


    # --------------------------------------------------------
    # ALL CALLABLE SITES RESULTS
    # --------------------------------------------------------

    dfall = df[

        df["coverage_filter"] == "all_sites"

    ][comparison_cols].copy()


    # --------------------------------------------------------
    # MERGE RESULTS
    # --------------------------------------------------------

    comparison = df060.merge(

        dfall,

        on=[

            "dataset",

            "species",

            "category"

        ],

        suffixes=(

            "_060",

            "_all"

        )

    )


    # --------------------------------------------------------
    # DIFFERENCE IN PI
    # --------------------------------------------------------

    comparison["difference_pi"] = (

        comparison["pi_pair_weighted_all"]

        -

        comparison["pi_pair_weighted_060"]

    )


    # --------------------------------------------------------
    # SAVE COMPARISON
    # --------------------------------------------------------

    comparison_out = (

        OUT_DIR /

        "ALL_species_pi_coverage_comparison.tsv"

    )

    comparison.to_csv(

        comparison_out,

        sep="\t",

        index=False,

        float_format="%.10f",

        na_rep="NA"

    )


    # --------------------------------------------------------
    # PRINT COMPARISON
    # --------------------------------------------------------

    print("\n" + "=" * 120)

    print("60% COVERAGE VS ALL CALLABLE SITES")

    print("=" * 120)

    print(

        comparison[[

            "dataset",

            "category",

            "pi_pair_weighted_060",

            "pi_pair_weighted_all",

            "n_valid_sites_060",

            "n_valid_sites_all",

            "difference_pi"

        ]].to_string(

            index=False,

            float_format=lambda x:
                "{:.8f}".format(x)

        )

    )


    # ========================================================
    # REPORT FAILED CATEGORIES
    # ========================================================

    failed_file = (

        OUT_DIR / "failed_categories.tsv"

    )

    if failures:

        pd.DataFrame(

            failures,

            columns=[

                "dataset",

                "category",

                "reason"

            ]

        ).to_csv(

            failed_file,

            sep="\t",

            index=False

        )

        print("\nFailed categories:", len(failures))

        print("Failure report:", failed_file)

    elif failed_file.exists():

        failed_file.unlink()


    # ========================================================
    # FINAL ANALYSIS SUMMARY
    # ========================================================

    print("\n" + "=" * 100)

    print("ANALYSIS COMPLETE")

    print("=" * 100)

    print("Expected datasets:", len(DATASETS))

    print(

        "Total expected genome samples:",

        sum(DATASETS.values())

    )

    print("Genomic categories:", len(CATEGORIES))

    print("Coverage thresholds:", len(COVERAGE_THRESHOLDS))

    print("Summary rows:", len(df))

    print("Failed categories:", len(failures))

    print("\nOutput directory:")

    print(OUT_DIR)

    print("\nFiles written:")

    print(
        "  ALL_species_trna_rrna_intergenic_pi_weighted.tsv"
    )

    print(
        "  ALL_species_trna_rrna_intergenic_pi_weighted_0.60.tsv"
    )

    print(
        "  ALL_species_trna_rrna_intergenic_pi_weighted_all_sites.tsv"
    )

    print(
        "  ALL_species_pi_compact_weighted_0.60.tsv"
    )

    print(
        "  ALL_species_pi_compact_weighted_all_sites.tsv"
    )

    if all_region_rows:

        print(
            "  ALL_species_per_region_pi_weighted.tsv"
        )

    print(
        "  ALL_species_pi_coverage_comparison.tsv"
    )

    print("=" * 100)

    if failures:

        raise SystemExit(1)


# ============================================================
# RUN
# ============================================================

if __name__ == "__main__":

    main()
