
#!/usr/bin/env python3

from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import AlignIO


# ============================================================
# CONFIGURATION
# ============================================================

BASE = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/raw_fasta"
)

# No proportional coverage filter.
# Only require at least two valid nucleotides.

MIN_VALID_SAMPLES = 2

VALID = set("ATGC")

OUT_DIR = BASE / "nucleotide_diversity_weighted_all_sites"

PER_SITE_DIR = OUT_DIR / "PER_SITE"

OUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)

PER_SITE_DIR.mkdir(
    parents=True,
    exist_ok=True
)


# ============================================================
# CLEAN SPECIES NAME
# ============================================================

def clean_species_name(folder_name):

    if folder_name.endswith("_fasta"):

        return folder_name[:-len("_fasta")]

    return folder_name


# ============================================================
# CALCULATE SITE-LEVEL NUCLEOTIDE DIVERSITY
# ============================================================

def calculate_site_pi(bases, nseq):

    # Retain only valid nucleotide calls.

    valid_bases = [
        b for b in bases
        if b in VALID
    ]

    n_valid = len(valid_bases)

    coverage = (
        n_valid / nseq
        if nseq > 0
        else 0.0
    )

    # ========================================================
    # NO COVERAGE FILTER
    #
    # Retain every site with at least two valid nucleotides.
    # ========================================================

    if n_valid < MIN_VALID_SAMPLES:

        return {

            "n_valid_samples": n_valid,

            "coverage": coverage,

            "n_pairs": 0,

            "n_diffs": 0,

            "pi_site": float("nan"),

            "retained": False

        }

    # Count valid nucleotide frequencies.

    counts = Counter(valid_bases)

    # Total valid unordered sequence pairs.

    n_pairs = (
        n_valid * (n_valid - 1) // 2
    )

    # Number of identical nucleotide pairs.

    same_pairs = sum(

        n * (n - 1) // 2

        for n in counts.values()

    )

    # Number of differing nucleotide pairs.

    n_diffs = n_pairs - same_pairs

    # Site-specific nucleotide diversity.

    pi_site = (

        n_diffs / n_pairs

        if n_pairs > 0

        else float("nan")

    )

    return {

        "n_valid_samples": n_valid,

        "coverage": coverage,

        "n_pairs": n_pairs,

        "n_diffs": n_diffs,

        "pi_site": pi_site,

        "retained": True

    }


# ============================================================
# PROCESS ONE WHOLE MITOCHONDRIAL GENOME ALIGNMENT
# ============================================================

def process_alignment(species, fasta_file):

    print("\n" + "=" * 100)

    print(f"PROCESSING: {species}")

    print("=" * 100)

    print(f"Alignment: {fasta_file}")

    # --------------------------------------------------------
    # READ ALIGNMENT
    # --------------------------------------------------------

    aln = AlignIO.read(
        str(fasta_file),
        "fasta"
    )

    nseq = len(aln)

    alignment_length = aln.get_alignment_length()

    if nseq < MIN_VALID_SAMPLES:

        print(
            f"[SKIP] {species}: fewer than "
            "two sequences"
        )

        return None

    seqs = [
        str(rec.seq).upper()
        for rec in aln
    ]

    # Check for duplicate sequence IDs.

    ids = [rec.id for rec in aln]

    if len(ids) != len(set(ids)):

        raise ValueError(
            f"Duplicate sequence IDs in {fasta_file}"
        )

    print(f"Number of sequences: {nseq}")

    print(f"Alignment length: {alignment_length}")

    print("Coverage filter: NONE")

    print(
        f"Minimum callable sequences: "
        f"{MIN_VALID_SAMPLES}"
    )

    # --------------------------------------------------------
    # INITIALIZE COUNTERS
    # --------------------------------------------------------

    site_rows = []

    retained_sites = 0

    excluded_sites = 0

    invariant_sites = 0

    polymorphic_sites = 0

    sum_n_pairs = 0

    sum_n_diffs = 0

    sum_pi_sites = 0.0

    sum_coverage = 0.0

    # Diagnostic counters for sites below 60% coverage.

    sites_below_060 = 0

    pairs_below_060 = 0

    diffs_below_060 = 0

    # ========================================================
    # PROCESS EACH ALIGNMENT POSITION
    # ========================================================

    for col in range(alignment_length):

        bases = [
            seq[col]
            for seq in seqs
        ]

        stats = calculate_site_pi(
            bases,
            nseq
        )

        site_rows.append({

            "species": species,

            "alignment_position": col + 1,

            "n_sequences": nseq,

            "n_valid_samples":
                stats["n_valid_samples"],

            "coverage":
                stats["coverage"],

            "n_pairs":
                stats["n_pairs"],

            "n_diffs":
                stats["n_diffs"],

            "pi_site":
                stats["pi_site"],

            "retained":
                stats["retained"],

            "passes_060_coverage": (
                stats["retained"]
                and 5 * stats["n_valid_samples"] >= 3 * nseq
            )

        })

        # Exclude only sites with fewer than two
        # callable nucleotide sequences.

        if not stats["retained"]:

            excluded_sites += 1

            continue

        retained_sites += 1

        # ----------------------------------------------------
        # INVARIANT AND POLYMORPHIC SITES
        # ----------------------------------------------------

        if stats["n_diffs"] == 0:

            invariant_sites += 1

        else:

            polymorphic_sites += 1

        # ----------------------------------------------------
        # POOL VALID PAIRS ACROSS ALL CALLABLE SITES
        # ----------------------------------------------------

        sum_n_pairs += stats["n_pairs"]

        sum_n_diffs += stats["n_diffs"]

        sum_pi_sites += stats["pi_site"]

        sum_coverage += stats["coverage"]

        # ----------------------------------------------------
        # DIAGNOSTICS FOR SITES BELOW 60% COVERAGE
        # ----------------------------------------------------

        if 5 * stats["n_valid_samples"] < 3 * nseq:

            sites_below_060 += 1

            pairs_below_060 += stats["n_pairs"]

            diffs_below_060 += stats["n_diffs"]

    # ========================================================
    # OVERALL PAIR-WEIGHTED NUCLEOTIDE DIVERSITY
    #
    # Weight each site by its number of valid pairs.
    #
    # weighted_pi =
    #     sum(pi_site * n_pairs) / sum(n_pairs)
    #
    # Equivalent to:
    #     sum(n_diffs) / sum(n_pairs)
    # ========================================================

    weighted_pi = (

        sum_n_diffs / sum_n_pairs

        if sum_n_pairs > 0

        else float("nan")

    )

    # Unweighted mean for comparison only.

    unweighted_pi = (

        sum_pi_sites / retained_sites

        if retained_sites > 0

        else float("nan")

    )

    retained_percent = (

        100.0 * retained_sites / alignment_length

        if alignment_length > 0

        else 0.0

    )

    mean_coverage = (

        sum_coverage / retained_sites

        if retained_sites > 0

        else float("nan")

    )

    # --------------------------------------------------------
    # CONTRIBUTION FROM SITES BELOW 60% COVERAGE
    # --------------------------------------------------------

    percent_sites_below_060 = (

        100.0 * sites_below_060 / retained_sites

        if retained_sites > 0

        else float("nan")

    )

    percent_pairs_below_060 = (

        100.0 * pairs_below_060 / sum_n_pairs

        if sum_n_pairs > 0

        else float("nan")

    )

    pi_below_060 = (

        diffs_below_060 / pairs_below_060

        if pairs_below_060 > 0

        else float("nan")

    )

    # ========================================================
    # RECONSTRUCT 60% COVERAGE ESTIMATE FOR COMPARISON
    # ========================================================

    retained_sites_060 = (
        retained_sites - sites_below_060
    )

    sum_n_pairs_060 = (
        sum_n_pairs - pairs_below_060
    )

    sum_n_diffs_060 = (
        sum_n_diffs - diffs_below_060
    )

    weighted_pi_060 = (

        sum_n_diffs_060 / sum_n_pairs_060

        if sum_n_pairs_060 > 0

        else float("nan")

    )

    # ========================================================
    # SAVE PER-SITE RESULTS
    # ========================================================

    site_df = pd.DataFrame(site_rows)

    site_out = (

        PER_SITE_DIR /

        f"{species}_whole_genome_per_site_pi_all_sites.csv"

    )

    site_df.to_csv(

        site_out,

        index=False,

        float_format="%.10f"

    )

    # ========================================================
    # SPECIES-LEVEL SUMMARY
    # ========================================================

    result = {

        "species": species,

        "n_sequences": nseq,

        "alignment_length": alignment_length,

        "minimum_coverage": 0.0,

        "minimum_callable_sequences":
            MIN_VALID_SAMPLES,

        "retained_sites": retained_sites,

        "excluded_sites": excluded_sites,

        "retained_percent": retained_percent,

        "invariant_sites": invariant_sites,

        "polymorphic_sites": polymorphic_sites,

        "mean_retained_site_coverage":
            mean_coverage,

        "sum_n_pairs": sum_n_pairs,

        "sum_n_diffs": sum_n_diffs,

        "weighted_pi_all_sites":
            weighted_pi,

        "unweighted_mean_pi_sites":
            unweighted_pi,

        "difference_weighted_unweighted":
            weighted_pi - unweighted_pi,

        "sites_below_060":
            sites_below_060,

        "pairs_below_060":
            pairs_below_060,

        "diffs_below_060":
            diffs_below_060,

        "percent_sites_below_060":
            percent_sites_below_060,

        "percent_pairs_below_060":
            percent_pairs_below_060,

        "weighted_pi_below_060":
            pi_below_060,

        "retained_sites_060":
            retained_sites_060,

        "sum_n_pairs_060":
            sum_n_pairs_060,

        "sum_n_diffs_060":
            sum_n_diffs_060,

        "weighted_pi_060":
            weighted_pi_060,

        "difference_pi_all_minus_060":
            weighted_pi - weighted_pi_060,

        "alignment_file":
            str(fasta_file)

    }

    # ========================================================
    # PRINT SPECIES RESULTS
    # ========================================================

    print("\nRESULTS")

    print("-" * 70)

    print(f"Species/clade: {species}")

    print(f"Sequences: {nseq}")

    print(f"Alignment length: {alignment_length}")

    print(f"Retained sites: {retained_sites}")

    print(f"Excluded sites: {excluded_sites}")

    print(f"Retained percentage: {retained_percent:.2f}%")

    print(f"Invariant sites: {invariant_sites}")

    print(f"Polymorphic sites: {polymorphic_sites}")

    print(f"Total valid pairs: {sum_n_pairs}")

    print(f"Total differing pairs: {sum_n_diffs}")

    print(f"Pair-weighted pi: {weighted_pi:.8f}")

    print(f"Unweighted pi: {unweighted_pi:.8f}")

    print("\nCOMPARISON WITH 60% COVERAGE")

    print(f"Weighted pi (60%): {weighted_pi_060:.8f}")

    print(f"Weighted pi (all): {weighted_pi:.8f}")

    print(
        f"Difference: "
        f"{weighted_pi - weighted_pi_060:.8f}"
    )

    print(f"Additional sites: {sites_below_060}")

    print(f"Additional pairs: {pairs_below_060}")

    print(
        f"Percentage of pairs below 60%: "
        f"{percent_pairs_below_060:.4f}%"
    )

    print(f"\nPer-site output: {site_out}")

    return result


# ============================================================
# DISCOVER ALL SPECIES AND CLADE ALIGNMENTS
# ============================================================

def find_alignments():

    alignments = []

    for species_dir in sorted(BASE.iterdir()):

        if not species_dir.is_dir():

            continue

        mafft_dir = (

            species_dir /

            "oriented_like_reference" /

            "mafft"

        )

        if not mafft_dir.is_dir():

            continue

        fasta_files = sorted(

            f for f in mafft_dir.glob(
                "*oriented_aligned.fasta"
            )

            if f.is_file()

        )

        species = clean_species_name(
            species_dir.name
        )

        if not fasta_files:

            print(
                f"[WARNING] {species}: "
                "No oriented aligned FASTA found"
            )

            continue

        # Avoid silently processing multiple alignments
        # for the same dataset.

        if len(fasta_files) > 1:

            print(
                f"[WARNING] {species}: "
                "Multiple matching alignments found"
            )

            for f in fasta_files:

                print(f"    {f}")

            print(
                "Skipping this dataset to avoid ambiguity."
            )

            continue

        alignments.append(

            (
                species,

                fasta_files[0]

            )

        )

    return alignments


# ============================================================
# MAIN
# ============================================================

def main():

    print("=" * 100)

    print("WHOLE MITOCHONDRIAL GENOME NUCLEOTIDE DIVERSITY")

    print("PAIR-WEIGHTED ESTIMATION: ALL CALLABLE SITES")

    print("=" * 100)

    print(f"Base directory: {BASE}")

    print("Coverage filter: NONE")

    print(f"Minimum valid samples: {MIN_VALID_SAMPLES}")

    print("Weight: Number of valid pairs at each site")

    print(f"Output directory: {OUT_DIR}")

    # --------------------------------------------------------
    # DISCOVER ALIGNMENTS
    # --------------------------------------------------------

    alignments = find_alignments()

    print(
        f"\nAlignments discovered: {len(alignments)}"
    )

    for species, fasta_file in alignments:

        print(
            f"{species:<25} {fasta_file.name}"
        )

    if not alignments:

        raise SystemExit(
            "No matching alignment files found."
        )

    all_results = []

    failed = []

    # --------------------------------------------------------
    # PROCESS ALL SPECIES AND CLADES
    # --------------------------------------------------------

    for species, fasta_file in alignments:

        try:

            result = process_alignment(

                species,

                fasta_file

            )

            if result is not None:

                all_results.append(result)

        except Exception as e:

            print(
                f"[ERROR] {species}: {e}"
            )

            failed.append(species)

    if not all_results:

        raise SystemExit(
            "No valid nucleotide diversity results."
        )

    # ========================================================
    # BUILD SPECIES SUMMARY
    # ========================================================

    summary_df = pd.DataFrame(
        all_results
    )

    summary_df = summary_df.sort_values(

        "weighted_pi_all_sites",

        ascending=False

    ).reset_index(drop=True)

    # --------------------------------------------------------
    # SAVE COMPLETE CSV
    # --------------------------------------------------------

    summary_out = (

        OUT_DIR /

        "ALL_SPECIES_whole_genome_pi_weighted_all_sites.csv"

    )

    summary_df.to_csv(

        summary_out,

        index=False,

        float_format="%.10f"

    )

    # --------------------------------------------------------
    # SAVE COMPLETE TSV
    # --------------------------------------------------------

    summary_tsv = (

        OUT_DIR /

        "ALL_SPECIES_whole_genome_pi_weighted_all_sites.tsv"

    )

    summary_df.to_csv(

        summary_tsv,

        sep="\t",

        index=False,

        float_format="%.10f"

    )

    # ========================================================
    # COMPACT SUMMARY
    # ========================================================

    compact_cols = [

        "species",

        "n_sequences",

        "alignment_length",

        "retained_sites",

        "excluded_sites",

        "invariant_sites",

        "polymorphic_sites",

        "sum_n_pairs",

        "sum_n_diffs",

        "weighted_pi_all_sites",

        "unweighted_mean_pi_sites"

    ]

    compact_df = summary_df[compact_cols].copy()

    compact_out = (

        OUT_DIR /

        "ALL_SPECIES_whole_genome_pi_compact_all_sites.csv"

    )

    compact_df.to_csv(

        compact_out,

        index=False,

        float_format="%.10f"

    )

    # ========================================================
    # COMPARISON: 60% VS ALL CALLABLE SITES
    # ========================================================

    comparison_df = summary_df[[

        "species",

        "n_sequences",

        "weighted_pi_060",

        "weighted_pi_all_sites",

        "difference_pi_all_minus_060",

        "retained_sites_060",

        "retained_sites",

        "sites_below_060",

        "pairs_below_060",

        "percent_pairs_below_060"

    ]].copy()

    comparison_df = comparison_df.rename(columns={

        "weighted_pi_060":
            "weighted_pi_all_sites_060",

        "weighted_pi_all_sites":
            "weighted_pi_all_sites_all",

        "difference_pi_all_minus_060":
            "difference_pi",

        "retained_sites":
            "retained_sites_all",

        "sites_below_060":
            "additional_sites",

        "pairs_below_060":
            "additional_pairs"

    })

    comparison_out = (

        OUT_DIR /

        "ALL_SPECIES_whole_genome_pi_comparison.csv"

    )

    comparison_df.to_csv(

        comparison_out,

        index=False,

        float_format="%.10f"

    )

    # ========================================================
    # MEDIAN NUCLEOTIDE DIVERSITY
    # ========================================================

    median_weighted = (

        summary_df["weighted_pi_all_sites"].median()

    )

    median_unweighted = (

        summary_df["unweighted_mean_pi_sites"].median()

    )

    median_060 = (

        summary_df["weighted_pi_060"].median()

    )

    median_df = pd.DataFrame([{

        "category":
            "Whole mitochondrial genome",

        "n_datasets_all_sites":

            summary_df["weighted_pi_all_sites"].notna().sum(),

        "n_datasets_060":

            summary_df["weighted_pi_060"].notna().sum(),

        "median_weighted_pi_060":
            median_060,

        "median_weighted_pi_all_sites":
            median_weighted,

        "median_unweighted_pi_all_sites":
            median_unweighted

    }])

    median_out = (

        OUT_DIR /

        "whole_genome_pi_median_all_sites.csv"

    )

    median_df.to_csv(

        median_out,

        index=False,

        float_format="%.10f"

    )

    # ========================================================
    # PRINT FINAL SUMMARY
    # ========================================================

    print("\n" + "=" * 120)

    print("FINAL WHOLE-GENOME NUCLEOTIDE DIVERSITY SUMMARY")

    print("=" * 120)

    print(

        compact_df.to_string(

            index=False,

            float_format=lambda x: f"{x:.8f}"

        )

    )

    # ========================================================
    # PRINT COVERAGE COMPARISON
    # ========================================================

    print("\n" + "=" * 120)

    print("COMPARISON: 60% COVERAGE VS ALL CALLABLE SITES")

    print("=" * 120)

    print(

        comparison_df[[

            "species",

            "weighted_pi_all_sites_060",

            "weighted_pi_all_sites_all",

            "difference_pi",

            "additional_sites",

            "additional_pairs"

        ]].to_string(

            index=False,

            float_format=lambda x: f"{x:.8f}"

        )

    )

    # ========================================================
    # PRINT MEDIAN RESULTS
    # ========================================================

    print("\n" + "=" * 80)

    print("MEDIAN NUCLEOTIDE DIVERSITY")

    print("=" * 80)

    print(

        f"Median weighted pi (60%): "
        f"{median_060:.8f}"

    )

    print(

        f"Median weighted pi (all sites): "
        f"{median_weighted:.8f}"

    )

    print(

        f"Median unweighted pi (all sites): "
        f"{median_unweighted:.8f}"

    )

    print(
        f"Datasets processed: {len(summary_df)}"
    )

    # ========================================================
    # OUTPUT FILES
    # ========================================================

    print("\nOUTPUT FILES")

    print(f"Summary CSV: {summary_out}")

    print(f"Summary TSV: {summary_tsv}")

    print(f"Compact CSV: {compact_out}")

    print(f"Comparison CSV: {comparison_out}")

    print(f"Median CSV: {median_out}")

    print(f"Per-site results: {PER_SITE_DIR}")

    if failed:

        print(

            "\n[WARNING] Failed datasets:",

            ", ".join(failed)

        )

        raise SystemExit(1)

    print("\nAll discovered alignments processed successfully.")


# ============================================================
# RUN
# ============================================================

if __name__ == "__main__":

    main()

