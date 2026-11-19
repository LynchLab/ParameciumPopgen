#!/usr/bin/env python3

from pathlib import Path
from itertools import combinations
from collections import Counter

import hashlib
import random

import numpy as np
import pandas as pd

from Bio import SeqIO
from Bio.Data import CodonTable
from scipy.stats import spearmanr


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification"
)

BASE_ROOT = (
    ROOT / "pn_ps_new/new_pnps_rev"
)

ALIGNMENT_FOLDER = "codon_alignment"

OUT_ROOT = (
    ROOT /
    "grouping_pnps_ps/"
    "revised_group/"
    "iteration_correlations_new_pnps_rev"
)

MIN_SAMPLES = 4

MIN_CONS_FRAC = 0.60

GENETIC_CODE_ID = 4

CORR_METHOD = "spearman"

N_SPLITS = 50

BASE_SEED = 12345

MIN_SPECIES_FOR_CORR = 3

# Use identical species/clades in all 50 correlations

USE_COMMON_SPECIES = True


# ============================================================
# GENETIC CODE
# ============================================================

ctab = CodonTable.unambiguous_dna_by_id[
    GENETIC_CODE_ID
]

AA_TABLE = ctab.forward_table

STOP_CODONS = set(ctab.stop_codons)

START_CODONS = (
    set(ctab.start_codons) - {"TTA"}
) | {"GTA"}


# ============================================================
# GET CODON ALIGNMENT DIRECTORY
# ============================================================

def get_codon_dir(species_dir):

    return species_dir / ALIGNMENT_FOLDER


# ============================================================
# REPRODUCIBLE RANDOM SEEDS
# ============================================================

def stable_hash_int(value):

    return int(
        hashlib.md5(
            value.encode("utf-8")
        ).hexdigest(),
        16
    )


# ============================================================
# CODON HELPERS
# ============================================================

def chunks_of3(sequence):

    seq = str(sequence).upper()

    if len(seq) % 3 != 0:

        raise ValueError(
            "Sequence length is not divisible by 3"
        )

    return [

        seq[i:i + 3]

        for i in range(0, len(seq), 3)

    ]


def aa_call(codon, is_start=False):

    codon = codon.upper()

    if (
        len(codon) != 3
        or any(n not in "ACGT" for n in codon)
    ):

        return None

    if codon in STOP_CODONS:

        return None

    if is_start and codon in START_CODONS:

        return "M"

    return AA_TABLE.get(codon, None)


# ============================================================
# CONSENSUS SEQUENCE
# ============================================================

def consensus_sequence(records, minc=0.60):

    length = len(records[0].seq)

    output = []

    for i in range(length):

        column = [

            str(rec.seq)[i].upper()

            for rec in records

        ]

        valid = [

            base for base in column

            if base in "ACGT"

        ]

        if not valid:

            output.append("N")

            continue

        base, count = Counter(
            valid
        ).most_common(1)[0]

        if count / len(column) >= minc:

            output.append(base)

        else:

            output.append("N")

    return "".join(output)


# ============================================================
# SYNONYMOUS AND NONSYNONYMOUS SITES
# ============================================================

def site_totals(consensus):

    S = 0.0

    N = 0.0

    # Preserve gaps and original codon coordinates.

    codons = chunks_of3(consensus)

    for idx, codon in enumerate(codons, 1):

        is_start = (idx == 1)

        aa0 = aa_call(
            codon,
            is_start=is_start
        )

        if aa0 is None:

            continue

        for pos in range(3):

            synonymous = 0

            for nucleotide in "ACGT":

                if nucleotide == codon[pos]:

                    continue

                alternative = (

                    codon[:pos]

                    + nucleotide

                    + codon[pos + 1:]

                )

                aa_alt = aa_call(
                    alternative,
                    is_start=is_start
                )

                if aa_alt == aa0:

                    synonymous += 1

            S += synonymous / 3.0

            N += (3 - synonymous) / 3.0

    return S, N


# ============================================================
# PAIRWISE SYNONYMOUS / NONSYNONYMOUS COUNTS
# ============================================================

def pairwise_counts(records):

    syn_total = 0

    nonsyn_total = 0

    pair_count = 0

    for r1, r2 in combinations(records, 2):

        codons1 = chunks_of3(r1.seq)

        codons2 = chunks_of3(r2.seq)

        if len(codons1) != len(codons2):

            raise ValueError(
                "Pairwise sequences have different lengths"
            )

        syn = 0

        nonsyn = 0

        for idx, (c1, c2) in enumerate(

            zip(codons1, codons2),

            1

        ):

            is_start = (idx == 1)

            aa1 = aa_call(c1, is_start)

            aa2 = aa_call(c2, is_start)

            # Ignore gaps, ambiguous codons and stops.

            if aa1 is None or aa2 is None:

                continue

            if c1 == c2:

                continue

            if aa1 == aa2:

                syn += 1

            else:

                nonsyn += 1

        syn_total += syn

        nonsyn_total += nonsyn

        pair_count += 1

    return syn_total, nonsyn_total, pair_count


# ============================================================
# RANDOMLY DIVIDE ISOLATES INTO GROUP A AND GROUP B
# ============================================================

def split_random(records, seed):

    shuffled = list(records)

    random.Random(seed).shuffle(shuffled)

    nA = len(shuffled) // 2

    return shuffled[:nA], shuffled[nA:]


# ============================================================
# MEAN / SD HELPERS
# ============================================================

def finite_mean(values):

    vals = [

        float(v)

        for v in values

        if pd.notna(v) and np.isfinite(v)

    ]

    if not vals:

        return float("nan")

    return float(np.mean(vals))


# ============================================================
# MAIN
# ============================================================

def main():

    OUT_ROOT.mkdir(
        parents=True,
        exist_ok=True
    )

    if not BASE_ROOT.is_dir():

        raise SystemExit(
            "Input directory does not exist: "
            + str(BASE_ROOT)
        )


    # ========================================================
    # IDENTIFY SPECIES AND CLADES
    # ========================================================

    species_dirs = [

        p for p in sorted(BASE_ROOT.iterdir())

        if p.is_dir()

        and get_codon_dir(p).is_dir()

    ]

    if not species_dirs:

        raise SystemExit(
            "No species with codon alignments found in "
            + str(BASE_ROOT)
        )

    print("\n" + "=" * 100)

    print("RANDOM GROUPING pN/pS VS pS ANALYSIS")

    print("=" * 100)

    print("Input directory:", BASE_ROOT)

    print("Output directory:", OUT_ROOT)

    print("Datasets found:", len(species_dirs))

    print("Number of iterations:", N_SPLITS)

    print("Minimum samples:", MIN_SAMPLES)

    print("Consensus threshold:", MIN_CONS_FRAC)

    print("Genetic code:", GENETIC_CODE_ID)

    print("Correlation method:", CORR_METHOD)

    print("Base random seed:", BASE_SEED)

    print("Use common species:", USE_COMMON_SPECIES)


    # One row for each gene, species and iteration

    gene_rows = []

    # One row for each species and iteration

    species_rows = []

    skipped_rows = []


    # ========================================================
    # PROCESS SPECIES
    # ========================================================

    for species_dir in species_dirs:

        species = species_dir.name

        codon_dir = get_codon_dir(species_dir)

        gene_files = sorted(

            codon_dir.glob("*_codon_aligned.fna")

        )

        print("\n" + "=" * 65)

        print("Species:", species)

        print("Input:", codon_dir)

        print("Genes:", len(gene_files))

        print("=" * 65)


        # Store results separately for every iteration

        iteration_values = {

            i: {

                "pnps": [],

                "ps": []

            }

            for i in range(1, N_SPLITS + 1)

        }


        # ====================================================
        # PROCESS EACH GENE
        # ====================================================

        for fasta in gene_files:

            gene = fasta.name.replace(

                "_codon_aligned.fna",

                ""

            )

            records = list(

                SeqIO.parse(

                    str(fasta),

                    "fasta"

                )

            )


            # ------------------------------------------------
            # CHECK NUMBER OF ISOLATES
            # ------------------------------------------------

            if len(records) < MIN_SAMPLES:

                skipped_rows.append({

                    "Species": species,

                    "Gene": gene,

                    "Reason": "Fewer than 4 isolates"

                })

                print(

                    "[SKIP] {}: {} samples".format(

                        gene,

                        len(records)

                    )

                )

                continue


            # ------------------------------------------------
            # CHECK EQUAL SEQUENCE LENGTHS
            # ------------------------------------------------

            lengths = {

                len(rec.seq)

                for rec in records

            }

            if len(lengths) != 1:

                skipped_rows.append({

                    "Species": species,

                    "Gene": gene,

                    "Reason": "Unequal alignment lengths"

                })

                continue


            # ------------------------------------------------
            # CHECK COMPLETE CODON ALIGNMENT
            # ------------------------------------------------

            alignment_length = next(iter(lengths))

            if alignment_length % 3 != 0:

                skipped_rows.append({

                    "Species": species,

                    "Gene": gene,

                    "Reason": "Not a complete codon alignment"

                })

                continue


            # ------------------------------------------------
            # FULL-SAMPLE CONSENSUS AND SITE TOTALS
            # ------------------------------------------------

            consensus = consensus_sequence(

                records,

                MIN_CONS_FRAC

            )

            S_sites, N_sites = site_totals(

                consensus

            )

            if S_sites <= 0 or N_sites <= 0:

                skipped_rows.append({

                    "Species": species,

                    "Gene": gene,

                    "Reason":

                        "Zero synonymous or nonsynonymous sites"

                })

                continue


            print(

                "[GENE] {:<18} Samples={:<4} "
                "Length={:<6} S={:.4f} N={:.4f}".format(

                    gene,

                    len(records),

                    alignment_length,

                    S_sites,

                    N_sites

                )

            )


            # ------------------------------------------------
            # DETERMINISTIC GENE-SPECIFIC RANDOM SEED
            # ------------------------------------------------

            gene_seed_base = (

                BASE_SEED

                + stable_hash_int(

                    "{}::{}".format(species, gene)

                ) % 1000000

            )


            # ================================================
            # REPEAT RANDOM GROUPING 50 TIMES
            # ================================================

            valid_iterations_gene = 0

            for iteration in range(1, N_SPLITS + 1):

                seed = (

                    gene_seed_base + iteration - 1

                )

                A, B = split_random(

                    records,

                    seed

                )

                if len(A) < 2 or len(B) < 2:

                    continue


                # ============================================
                # GROUP A: pN/pS
                # ============================================

                synA, nonsynA, pairsA = (

                    pairwise_counts(A)

                )

                if pairsA == 0:

                    continue


                # Mean synonymous diversity in Group A

                pS_A = (

                    (synA / pairsA) / S_sites

                )


                # Mean nonsynonymous diversity in Group A

                pN_A = (

                    (nonsynA / pairsA) / N_sites

                )


                # Ratio of Group A pN to pS

                if pS_A > 0:

                    pnps_A = pN_A / pS_A

                else:

                    pnps_A = float("nan")


                # ============================================
                # GROUP B: pS
                # ============================================

                synB, nonsynB, pairsB = (

                    pairwise_counts(B)

                )

                if pairsB == 0:

                    continue

                pS_B = (

                    (synB / pairsB) / S_sites

                )


                # --------------------------------------------
                # BOTH MEASURES MUST BE VALID
                # --------------------------------------------

                if not (

                    np.isfinite(pnps_A)

                    and np.isfinite(pS_B)

                ):

                    continue


                # --------------------------------------------
                # SAVE GENE RESULT FOR THIS ITERATION
                # --------------------------------------------

                gene_rows.append({

                    "Iteration": iteration,

                    "Species": species,

                    "Gene": gene,

                    "N_samples": len(records),

                    "N_group_A": len(A),

                    "N_group_B": len(B),

                    "Synonymous_Sites": S_sites,

                    "NonSyn_Sites": N_sites,

                    "pN_pS_Group_A": pnps_A,

                    "pS_Group_B": pS_B

                })


                # --------------------------------------------
                # STORE GENE VALUES FOR SPECIES MEANS
                # --------------------------------------------

                iteration_values[

                    iteration

                ]["pnps"].append(pnps_A)

                iteration_values[

                    iteration

                ]["ps"].append(pS_B)

                valid_iterations_gene += 1


            print(

                "       Valid iterations: {}/{}".format(

                    valid_iterations_gene,

                    N_SPLITS

                )

            )


        # ====================================================
        # AVERAGE ACROSS GENES WITHIN EACH ITERATION
        # ====================================================

        for iteration in range(1, N_SPLITS + 1):

            values = iteration_values[iteration]

            mean_pnps = finite_mean(

                values["pnps"]

            )

            mean_ps = finite_mean(

                values["ps"]

            )

            species_rows.append({

                "Iteration": iteration,

                "Species": species,

                "Mean_pN_pS": mean_pnps,

                "Mean_pS": mean_ps,

                "Genes_used": len(values["pnps"])

            })


        print(

            "\nFinished", species,

            "- calculated", N_SPLITS, "iterations"

        )


    # ========================================================
    # SAVE GENE-LEVEL AND SPECIES-LEVEL RESULTS
    # ========================================================

    gene_df = pd.DataFrame(

        gene_rows,

        columns=[

            "Iteration",

            "Species",

            "Gene",

            "N_samples",

            "N_group_A",

            "N_group_B",

            "Synonymous_Sites",

            "NonSyn_Sites",

            "pN_pS_Group_A",

            "pS_Group_B"

        ]

    )

    species_df = pd.DataFrame(

        species_rows,

        columns=[

            "Iteration",

            "Species",

            "Mean_pN_pS",

            "Mean_pS",

            "Genes_used"

        ]

    )


    gene_df.to_csv(

        OUT_ROOT / "per_iteration_per_gene.tsv",

        sep="\t",

        index=False

    )


    species_df.to_csv(

        OUT_ROOT / "per_iteration_per_species.tsv",

        sep="\t",

        index=False

    )


    pd.DataFrame(

        skipped_rows,

        columns=[

            "Species",

            "Gene",

            "Reason"

        ]

    ).to_csv(

        OUT_ROOT / "skipped_genes.tsv",

        sep="\t",

        index=False

    )


    # ========================================================
    # DETERMINE COMMON SPECIES ACROSS ALL ITERATIONS
    # ========================================================

    usable = species_df.dropna(

        subset=[

            "Mean_pN_pS",

            "Mean_pS"

        ]

    ).copy()


    usable = usable[

        np.isfinite(usable["Mean_pN_pS"])

        &

        np.isfinite(usable["Mean_pS"])

    ].copy()


    common_species = None

    if USE_COMMON_SPECIES:

        common_species = set(

            usable["Species"].unique()

        )

        for iteration in range(1, N_SPLITS + 1):

            names = set(

                usable.loc[

                    usable["Iteration"] == iteration,

                    "Species"

                ]

            )

            common_species &= names


        print("\n" + "=" * 65)

        print("COMMON SPECIES ACROSS ALL ITERATIONS")

        print("=" * 65)

        print(

            "Species present in all iterations:",

            len(common_species)

        )

        for species in sorted(common_species):

            print("  ", species)


        # Report excluded species

        all_species = set(

            species_df["Species"].unique()

        )

        excluded_species = (

            all_species - common_species

        )

        if excluded_species:

            print("\nExcluded species:")

            for species in sorted(excluded_species):

                print("  ", species)


    # ========================================================
    # CALCULATE SPEARMAN CORRELATION 50 TIMES
    # ========================================================

    correlation_rows = []

    print("\n" + "=" * 65)

    print("SPEARMAN CORRELATION PER ITERATION")

    print("=" * 65)

    for iteration in range(1, N_SPLITS + 1):

        part = usable[

            usable["Iteration"] == iteration

        ].copy()


        if common_species is not None:

            part = part[

                part["Species"].isin(common_species)

            ].copy()


        n_species = len(part)


        if (

            n_species >= MIN_SPECIES_FOR_CORR

            and part["Mean_pN_pS"].nunique() > 1

            and part["Mean_pS"].nunique() > 1

        ):

            rho, pvalue = spearmanr(

                part["Mean_pS"].values,

                part["Mean_pN_pS"].values

            )

        else:

            rho = float("nan")

            pvalue = float("nan")


        correlation_rows.append({

            "Iteration": iteration,

            "Spearman_rho": rho,

            "P_value": pvalue,

            "N_species": n_species,

            "Species_used": ";".join(

                sorted(part["Species"].tolist())

            )

        })


        print(

            "Iteration {:2d}: rho = {:.4f}, "

            "p = {:.4g}, species = {}".format(

                iteration,

                rho,

                pvalue,

                n_species

            )

        )


    corr_df = pd.DataFrame(correlation_rows)

    corr_df.to_csv(

        OUT_ROOT / "correlation_per_iteration.tsv",

        sep="\t",

        index=False

    )


    # ========================================================
    # MEAN OF THE 50 SPEARMAN CORRELATIONS
    # ========================================================

    valid_rhos = corr_df[

        "Spearman_rho"

    ].dropna().values

    valid_rhos = valid_rhos[

        np.isfinite(valid_rhos)

    ]


    if len(valid_rhos) > 0:

        mean_rho = float(

            np.mean(valid_rhos)

        )

        median_rho = float(

            np.median(valid_rhos)

        )

        min_rho = float(

            np.min(valid_rhos)

        )

        max_rho = float(

            np.max(valid_rhos)

        )

        sd_rho = (

            float(np.std(valid_rhos, ddof=1))

            if len(valid_rhos) > 1

            else float("nan")

        )

    else:

        mean_rho = float("nan")

        median_rho = float("nan")

        sd_rho = float("nan")

        min_rho = float("nan")

        max_rho = float("nan")


    # ========================================================
    # SAVE CORRELATION SUMMARY
    # ========================================================

    summary = pd.DataFrame([{

        "Correlation_method": CORR_METHOD,

        "Requested_iterations": N_SPLITS,

        "Valid_iterations": len(valid_rhos),

        "Mean_Spearman_rho": mean_rho,

        "Median_Spearman_rho": median_rho,

        "SD_Spearman_rho": sd_rho,

        "Min_Spearman_rho": min_rho,

        "Max_Spearman_rho": max_rho,

        "Common_species": (

            len(common_species)

            if common_species is not None

            else float("nan")

        )

    }])


    summary.to_csv(

        OUT_ROOT / "correlation_summary.tsv",

        sep="\t",

        index=False

    )


    # ========================================================
    # MEAN SPECIES VALUES ACROSS ITERATIONS
    # ========================================================

    # Use the common species set when requested so
    # plotted points represent the analyzed groups.

    plot_data = usable.copy()

    if common_species is not None:

        plot_data = plot_data[

            plot_data["Species"].isin(common_species)

        ]


    species_means = (

        plot_data.groupby(

            "Species",

            as_index=False

        ).agg({

            "Mean_pN_pS": "mean",

            "Mean_pS": "mean"

        })

    )


    species_means.to_csv(

        OUT_ROOT / "per_species_means.tsv",

        sep="\t",

        index=False

    )


    # ========================================================
    # FINAL SUMMARY
    # ========================================================

    print("\n" + "=" * 65)

    print("FINAL SPEARMAN CORRELATION RESULTS")

    print("=" * 65)

    print("Requested iterations:", N_SPLITS)

    print("Valid iterations:", len(valid_rhos))

    print("Mean Spearman rho:", mean_rho)

    print("Median Spearman rho:", median_rho)

    print("SD Spearman rho:", sd_rho)

    print("Minimum rho:", min_rho)

    print("Maximum rho:", max_rho)


    if common_species is not None:

        print(

            "Common species/clades:",

            len(common_species)

        )


    # ========================================================
    # PRINT SPECIES MEANS
    # ========================================================

    print("\n" + "=" * 65)

    print("MEAN SPECIES VALUES ACROSS ITERATIONS")

    print("=" * 65)

    print(

        species_means.to_string(

            index=False

        )

    )


    # ========================================================
    # FINAL OUTPUT INFORMATION
    # ========================================================

    print("\nOutput directory:")

    print(OUT_ROOT)

    print("\nFiles written:")

    print("  per_iteration_per_gene.tsv")

    print("  per_iteration_per_species.tsv")

    print("  skipped_genes.tsv")

    print("  correlation_per_iteration.tsv")

    print("  correlation_summary.tsv")

    print("  per_species_means.tsv")

    print("\nALL ANALYSES COMPLETED")

    print("=" * 65)


if __name__ == "__main__":

    main()
