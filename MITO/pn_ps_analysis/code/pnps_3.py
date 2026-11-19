#!/usr/bin/env python3

"""
pN/pS calculation for Paramecium mitochondrial
protein-coding genes.

Inputs:
    new_pnps_rev/<species>/codon_alignment/
        *_codon_aligned.fna

Outputs:
    <species>/pnps/
        consensus/
        sites_detail/
        sites/
        pairwise/
        pairwise_detail/
        pairwise_across_genes/
        summaries/

Combined outputs:
    pnps_mean_summary_all_species.csv
    pnps_mean_summary_all_species_no_missing_ratio.csv
"""

from pathlib import Path
from itertools import combinations
from collections import Counter, defaultdict

import pandas as pd

from Bio import SeqIO
from Bio.Data import CodonTable


# ============================================================
# CONFIGURATION
# ============================================================

BASE_ROOT = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/"
    "pn_ps_new/new_pnps_rev"
)

MIN_CONS_FRAC = 0.6

GENETIC_CODE_ID = 4

SAVE_PAIRWISE_CODON_TABLES = False


# ============================================================
# GENETIC CODE AND CUSTOM START/STOP CODONS
# ============================================================

ctab = CodonTable.unambiguous_dna_by_id[
    GENETIC_CODE_ID
]

AA_TABLE = ctab.forward_table

STOP_CODONS = set(ctab.stop_codons)

# Custom start rules: remove TTA, add GTA

START_CODONS = [
    c for c in ctab.start_codons
    if c != "TTA"
] + ["GTA"]


# ============================================================
# SPLIT NUCLEOTIDE SEQUENCE INTO CODONS
# ============================================================

def chunks_of3(s: str):

    s = s.upper()

    return [
        s[i:i+3]
        for i in range(0, len(s), 3)
        if len(s[i:i+3]) == 3
    ]


# ============================================================
# TRANSLATE INDIVIDUAL CODON
# ============================================================

def aa_call(codon: str, is_start: bool):

    if (
        len(codon) != 3
        or "N" in codon
        or "-" in codon
    ):

        return None

    if codon in STOP_CODONS:

        return "Stop"

    if is_start and codon in START_CODONS:

        return "M"

    return AA_TABLE.get(codon, None)


# ============================================================
# WRITE FASTA
# ============================================================

def write_fasta(path: Path, name: str, seq: str):

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with open(path, "w") as fh:

        fh.write(f">{name}\n{seq}\n")


# ============================================================
# GENERATE CONSENSUS SEQUENCE
# ============================================================

def consensus_sequence(records, minc=0.6):

    if not records:

        return ""

    L = len(records[0].seq)

    out = []

    for i in range(L):

        col = [
            str(r.seq)[i].upper()
            for r in records
        ]

        bases = [
            b for b in col
            if b in "ACGT"
        ]

        if not bases:

            out.append("N")

            continue

        base, count = Counter(
            bases
        ).most_common(1)[0]

        out.append(

            base
            if count / len(col) >= minc
            else "N"

        )

    return "".join(out)


# ============================================================
# CALCULATE SYNONYMOUS AND NONSYNONYMOUS SITES
# ============================================================

def build_codon_site_table(
    cons_seq: str,
    species: str,
    gene: str
):

    """
    Generate per-codon mutation table and calculate
    total synonymous and nonsynonymous sites.

    Start codon rules apply to the first retained codon.
    """

    nucs = "ACGT"

    S_total = 0.0

    N_total = 0.0

    rows = []

    kept_idx = 0

    codons_aln = chunks_of3(
        cons_seq.replace("-", "")
    )

    for aln_idx, codon in enumerate(
        codons_aln,
        start=1
    ):

        if (
            "N" in codon
            or codon in STOP_CODONS
            or codon not in AA_TABLE
        ):

            continue

        kept_idx += 1

        is_start = (kept_idx == 1)

        orig_aa = aa_call(
            codon,
            is_start=is_start
        )

        if orig_aa in (None, "Stop"):

            kept_idx -= 1

            continue


        # ----------------------------------------------------
        # EVALUATE THREE POSITIONS OF EACH CODON
        # ----------------------------------------------------

        for pos in range(3):

            mutated_codons = []

            mutated_aas = []

            changed_aas = []

            syn_count = 0

            for n in nucs:

                if n == codon[pos]:

                    continue

                alt = (
                    codon[:pos]
                    + n
                    + codon[pos+1:]
                )

                aa = aa_call(
                    alt,
                    is_start=is_start
                )

                mutated_codons.append(alt)

                mutated_aas.append(

                    aa
                    if aa is not None
                    else "NA"

                )

                if aa == orig_aa:

                    syn_count += 1

                elif aa not in (None, "Stop"):

                    changed_aas.append(aa)


            nonsyn_count = 3 - syn_count

            S_total += syn_count / 3.0

            N_total += nonsyn_count / 3.0


            # ------------------------------------------------
            # SAVE CODON MUTATION DETAILS
            # ------------------------------------------------

            rows.append({

                "Codon #": kept_idx,

                "Alignment Codon #": aln_idx,

                "Position in Codon": pos + 1,

                "Original Codon": codon,

                "Original AA": orig_aa,

                "Mutated Codons":
                    "; ".join(mutated_codons),

                "Mutated AAs":
                    ", ".join(map(str, mutated_aas)),

                "Changed AAs":
                    ", ".join(sorted(set(changed_aas))),

                "Synonymous Fraction": (

                    f"{syn_count}/3 = "
                    f"{syn_count/3:.2f}"

                ),

                "Non-synonymous Fraction": (

                    f"{nonsyn_count}/3 = "
                    f"{nonsyn_count/3:.2f}"

                ),

            })


    # --------------------------------------------------------
    # TOTAL SYNONYMOUS AND NONSYNONYMOUS SITES
    # --------------------------------------------------------

    site_row = {

        "Species": species,

        "Gene": gene,

        "Synonymous Sites":
            round(S_total, 6),

        "Non-synonymous Sites":
            round(N_total, 6),

    }

    return (
        rows,
        site_row,
        S_total,
        N_total
    )


# ============================================================
# CLASSIFY PAIRWISE CODON DIFFERENCES
# ============================================================

def pairwise_classify(rec1, rec2):

    """
    Count synonymous, nonsynonymous, identical
    and ignored codons for each sample pair.

    Start rules apply to the first non-ignored codon.
    """

    s1 = str(rec1.seq).upper()

    s2 = str(rec2.seq).upper()

    L = min(len(s1), len(s2))

    codons1 = chunks_of3(s1[:L])

    codons2 = chunks_of3(s2[:L])

    rows = []

    syn = 0

    nonsyn = 0

    ident = 0

    ign = 0

    tot = 0

    start_assigned = False


    for idx, (c1, c2) in enumerate(

        zip(codons1, codons2),

        start=1

    ):

        tot += 1

        ignore_reason = ""


        # ----------------------------------------------------
        # IGNORE CODONS WITH GAPS OR N
        # ----------------------------------------------------

        if (
            "-" in c1
            or "-" in c2
            or "N" in c1
            or "N" in c2
        ):

            ign += 1

            classification = "Ignored"

            ignore_reason = "gap_or_N"

            aa1 = None

            aa2 = None


        else:

            is_start = False

            if not start_assigned:

                is_start = True

                start_assigned = True

            aa1 = aa_call(
                c1,
                is_start=is_start
            )

            aa2 = aa_call(
                c2,
                is_start=is_start
            )


            # ------------------------------------------------
            # IGNORE STOP OR INVALID CODONS
            # ------------------------------------------------

            if (
                aa1 in (None, "Stop")
                or aa2 in (None, "Stop")
            ):

                ign += 1

                classification = "Ignored"

                ignore_reason = "stop_or_invalid"


            # ------------------------------------------------
            # CLASSIFY VALID CODONS
            # ------------------------------------------------

            else:

                if c1 == c2:

                    ident += 1

                    classification = "Identical"

                elif aa1 == aa2:

                    syn += 1

                    classification = "Synonymous"

                else:

                    nonsyn += 1

                    classification = "Non-synonymous"


        # ----------------------------------------------------
        # OPTIONAL DETAILED PAIRWISE CODON TABLE
        # ----------------------------------------------------

        if SAVE_PAIRWISE_CODON_TABLES:

            rows.append({

                "Codon # (alignment)": idx,

                "Seq1 Codon": c1,

                "Seq2 Codon": c2,

                "Seq1 AA": (

                    "Stop"
                    if aa1 == "Stop"
                    else (aa1 if aa1 else "")

                ),

                "Seq2 AA": (

                    "Stop"
                    if aa2 == "Stop"
                    else (aa2 if aa2 else "")

                ),

                "Classification":
                    classification,

                "IgnoreReason":
                    ignore_reason

            })


    return (

        (
            syn,
            nonsyn,
            ident,
            ign,
            tot
        ),

        rows

    )


# ============================================================
# CREATE OUTPUT DIRECTORIES
# ============================================================

def ensure_outdirs(species_dir: Path):

    root = species_dir / "pnps"

    folders = [

        "consensus",

        "sites_detail",

        "sites",

        "pairwise",

        "pairwise_detail",

        "pairwise_across_genes",

        "summaries"

    ]

    for folder in folders:

        (root / folder).mkdir(

            parents=True,

            exist_ok=True

        )

    return root


# ============================================================
# IDENTIFY CODON ALIGNMENT DIRECTORY
# ============================================================

def get_codon_dir(species_dir: Path):

    """
    All species and clades now use the same
    codon_alignment directory.
    """

    return species_dir / "codon_alignment"


# ============================================================
# MAIN ANALYSIS
# ============================================================

def main():

    if not BASE_ROOT.is_dir():

        raise SystemExit(
            f"Missing root directory: {BASE_ROOT}"
        )


    # --------------------------------------------------------
    # IDENTIFY SPECIES AND CLADES
    # --------------------------------------------------------

    species_dirs = [

        p for p in sorted(BASE_ROOT.iterdir())

        if p.is_dir()

        and get_codon_dir(p).is_dir()

    ]

    if not species_dirs:

        print(

            f"[ERROR] No species with codon_alignment "
            f"under {BASE_ROOT}"

        )

        return


    print("=" * 100)

    print("PARAMECIUM MITOCHONDRIAL pN/pS ANALYSIS")

    print("=" * 100)

    print("Root directory:", BASE_ROOT)

    print("Genetic code:", GENETIC_CODE_ID)

    print("Consensus threshold:", MIN_CONS_FRAC)

    print("Start codons:", START_CODONS)

    print("Stop codons:", STOP_CODONS)

    print("Datasets found:", len(species_dirs))


    combined_rows = []


    # ========================================================
    # PROCESS EACH SPECIES OR CLADE
    # ========================================================

    for sdir in species_dirs:

        sp = sdir.name

        ca_dir = get_codon_dir(sdir)

        out_root = ensure_outdirs(sdir)

        print("\n" + "=" * 100)

        print("PROCESSING:", sp)

        print("=" * 100)

        print("Input directory:", ca_dir)

        print("Output directory:", out_root)


        gene_files = sorted(

            ca_dir.glob("*_codon_aligned.fna")

        )

        if not gene_files:

            print(

                f"[WARNING] {sp}: "
                "no *_codon_aligned.fna files"

            )

            continue

        print("Genes found:", len(gene_files))


        # ----------------------------------------------------
        # INITIALIZE ACROSS-GENE PAIRWISE AGGREGATION
        # ----------------------------------------------------

        pair_agg = defaultdict(

            lambda: {

                "Synonymous": 0,

                "Non-synonymous": 0,

                "Identical": 0,

                "Ignored": 0,

                "Total Codons": 0,

                "GenesUsed": 0

            }

        )

        species_summary_rows = []


        # ====================================================
        # PROCESS INDIVIDUAL GENES
        # ====================================================

        for fna in gene_files:

            gene = fna.name.replace(

                "_codon_aligned.fna",

                ""

            )

            recs = list(

                SeqIO.parse(

                    str(fna),

                    "fasta"

                )

            )

            if not recs:

                print(

                    f"[WARNING] {sp}:{gene} "
                    "empty alignment"

                )

                continue


            print(

                f"[GENE] {gene:<20} "
                f"Samples={len(recs):<4} "
                f"Length={len(recs[0].seq)} bp"

            )


            # =================================================
            # CONSENSUS SEQUENCE AND SITE TOTALS
            # =================================================

            cons_seq = consensus_sequence(

                recs,

                minc=MIN_CONS_FRAC

            )

            write_fasta(

                out_root /
                "consensus" /
                f"{gene}_consensus.fna",

                f"{gene}_consensus",

                cons_seq

            )


            # ------------------------------------------------
            # CALCULATE SYNONYMOUS AND NONSYNONYMOUS SITES
            # ------------------------------------------------

            (

                codon_rows,

                site_row,

                S_sites,

                N_sites

            ) = build_codon_site_table(

                cons_seq,

                sp,

                gene

            )


            # ------------------------------------------------
            # SAVE DETAILED SITE TABLE
            # ------------------------------------------------

            pd.DataFrame(

                codon_rows

            ).to_csv(

                out_root /
                "sites_detail" /
                f"{gene}_codon_mutation_table.csv",

                index=False

            )


            # ------------------------------------------------
            # SAVE SYNONYMOUS AND NONSYNONYMOUS SITE TOTALS
            # ------------------------------------------------

            pd.DataFrame(

                [site_row]

            ).to_csv(

                out_root /
                "sites" /
                f"{gene}_sites.csv",

                index=False

            )


            # =================================================
            # HANDLE GENES WITH FEWER THAN TWO SEQUENCES
            # =================================================

            if len(recs) < 2:

                pd.DataFrame(

                    columns=[

                        "Species",

                        "Gene",

                        "Pair",

                        "Synonymous",

                        "Non-synonymous",

                        "Identical",

                        "Ignored",

                        "TotalCodons",

                        "Synonymous_Sites",

                        "NonSyn_Sites",

                        "pS",

                        "pN",

                        "pN_pS"

                    ]

                ).to_csv(

                    out_root /
                    "pairwise" /
                    f"{gene}_pairwise_summary.csv",

                    index=False

                )


                species_summary_rows.append({

                    "Species": sp,

                    "Gene": gene,

                    "Pairs": 0,

                    "Synonymous_Sites": S_sites,

                    "NonSyn_Sites": N_sites,

                    "Mean_Ds": float("nan"),

                    "Mean_Dn": float("nan"),

                    "Mean_pS": float("nan"),

                    "Mean_pN": float("nan"),

                    "pN_over_pS": float("nan")

                })

                continue


            # =================================================
            # PAIRWISE COMPARISONS
            # =================================================

            pair_rows = []

            for r1, r2 in combinations(recs, 2):

                id1 = (

                    r1.id.split()[0]

                    .replace("__", "_")

                )

                id2 = (

                    r2.id.split()[0]

                    .replace("__", "_")

                )

                key = tuple(

                    sorted([id1, id2])

                )


                # --------------------------------------------
                # CLASSIFY PAIRWISE CODON DIFFERENCES
                # --------------------------------------------

                counts, codon_detail = (

                    pairwise_classify(

                        r1,

                        r2

                    )

                )

                (

                    syn,

                    nonsyn,

                    ident,

                    ign,

                    tot

                ) = counts


                # --------------------------------------------
                # CALCULATE pS
                # --------------------------------------------

                pS = (

                    syn / S_sites

                    if S_sites > 0

                    else float("nan")

                )


                # --------------------------------------------
                # CALCULATE pN
                # --------------------------------------------

                pN = (

                    nonsyn / N_sites

                    if N_sites > 0

                    else float("nan")

                )


                # --------------------------------------------
                # CALCULATE pN/pS
                # --------------------------------------------

                ratio = (

                    pN / pS

                    if (
                        pS
                        and pS == pS
                    )

                    else float("inf")

                )


                # --------------------------------------------
                # OPTIONAL DETAILED PAIRWISE CODON OUTPUT
                # --------------------------------------------

                if SAVE_PAIRWISE_CODON_TABLES:

                    d = (

                        out_root /
                        "pairwise_detail" /
                        gene

                    )

                    d.mkdir(

                        parents=True,

                        exist_ok=True

                    )

                    pd.DataFrame(

                        codon_detail

                    ).to_csv(

                        d /
                        f"{key[0]}_vs_{key[1]}_codons.csv",

                        index=False

                    )


                # --------------------------------------------
                # SAVE INDIVIDUAL PAIRWISE SUMMARY
                # --------------------------------------------

                pair_rows.append({

                    "Species": sp,

                    "Gene": gene,

                    "Pair": (

                        f"{key[0]}_vs_{key[1]}"

                    ),

                    "Synonymous": syn,

                    "Non-synonymous": nonsyn,

                    "Identical": ident,

                    "Ignored": ign,

                    "TotalCodons": tot,

                    "Synonymous_Sites": S_sites,

                    "NonSyn_Sites": N_sites,

                    "pS": pS,

                    "pN": pN,

                    "pN_pS": ratio

                })


                # --------------------------------------------
                # AGGREGATE SAMPLE PAIRS ACROSS GENES
                # --------------------------------------------

                if tot > 0:

                    pair_agg[key]["Synonymous"] += syn

                    pair_agg[key]["Non-synonymous"] += nonsyn

                    pair_agg[key]["Identical"] += ident

                    pair_agg[key]["Ignored"] += ign

                    pair_agg[key]["Total Codons"] += tot

                    pair_agg[key]["GenesUsed"] += 1


            # =================================================
            # SAVE PAIRWISE SUMMARY FOR EACH GENE
            # =================================================

            df_pairs = pd.DataFrame(

                pair_rows

            )

            df_pairs.to_csv(

                out_root /
                "pairwise" /
                f"{gene}_pairwise_summary.csv",

                index=False

            )


            # =================================================
            # CALCULATE GENE-WISE MEAN pN AND pS
            # =================================================

            mean_ds = (

                df_pairs["Synonymous"].mean()

                if not df_pairs.empty

                else float("nan")

            )

            mean_dn = (

                df_pairs["Non-synonymous"].mean()

                if not df_pairs.empty

                else float("nan")

            )


            # ------------------------------------------------
            # MEAN SYNONYMOUS DIVERSITY
            # ------------------------------------------------

            mean_pS = (

                mean_ds / S_sites

                if (

                    S_sites > 0

                    and pd.notna(mean_ds)

                )

                else float("nan")

            )


            # ------------------------------------------------
            # MEAN NONSYNONYMOUS DIVERSITY
            # ------------------------------------------------

            mean_pN = (

                mean_dn / N_sites

                if (

                    N_sites > 0

                    and pd.notna(mean_dn)

                )

                else float("nan")

            )


            # ------------------------------------------------
            # RATIO OF MEAN pN TO MEAN pS
            # ------------------------------------------------

            mean_ratio = (

                mean_pN / mean_pS

                if (

                    pd.notna(mean_pS)

                    and mean_pS != 0

                )

                else float("inf")

            )


            # ------------------------------------------------
            # STORE GENE-WISE RESULTS
            # ------------------------------------------------

            species_summary_rows.append({

                "Species": sp,

                "Gene": gene,

                "Pairs": len(df_pairs),

                "Synonymous_Sites": S_sites,

                "NonSyn_Sites": N_sites,

                "Mean_Ds": mean_ds,

                "Mean_Dn": mean_dn,

                "Mean_pS": mean_pS,

                "Mean_pN": mean_pN,

                "pN_over_pS": mean_ratio

            })


            print(

                f"       Pairs={len(df_pairs)} | "

                f"S={S_sites:.4f} | "

                f"N={N_sites:.4f} | "

                f"pS={mean_pS:.6f} | "

                f"pN={mean_pN:.6f} | "

                f"pN/pS={mean_ratio:.6f}"

            )


        # =====================================================
        # SAVE PER-SPECIES GENE SUMMARY
        # =====================================================

        if species_summary_rows:

            (

                sdir /
                "pnps" /
                "summaries"

            ).mkdir(

                parents=True,

                exist_ok=True

            )

            sp_sum_path = (

                sdir /
                "pnps" /
                "summaries" /
                f"{sp}_pnps_mean_summary.csv"

            )

            pd.DataFrame(

                species_summary_rows

            ).sort_values(

                ["Species", "Gene"]

            ).to_csv(

                sp_sum_path,

                index=False

            )

            combined_rows.extend(

                species_summary_rows

            )

            print("\n[SAVED]", sp_sum_path)


        # =====================================================
        # SAVE SAMPLE-TO-SAMPLE SUMMARY ACROSS GENES
        # =====================================================

        if pair_agg:

            out_rows = []

            for (id1, id2), v in sorted(

                pair_agg.items()

            ):

                out_rows.append({

                    "Species": sp,

                    "SamplePair": (

                        f"{id1}_vs_{id2}"

                    ),

                    **v

                })


            (

                sdir /
                "pnps" /
                "pairwise_across_genes"

            ).mkdir(

                parents=True,

                exist_ok=True

            )


            across_gene_path = (

                sdir /
                "pnps" /
                "pairwise_across_genes" /
                f"{sp}_sample_pairwise_summary.csv"

            )

            pd.DataFrame(

                out_rows

            ).to_csv(

                across_gene_path,

                index=False

            )

            print(

                "[SAVED] Sample-to-sample "
                "across-gene summary"

            )

            print(across_gene_path)


        print(

            f"\n[COMPLETED] {sp}: "
            f"{len(species_summary_rows)} genes"

        )


    # ========================================================
    # COMBINED ALL-SPECIES SUMMARY
    # ========================================================

    if combined_rows:

        combined_df = pd.DataFrame(

            combined_rows

        )


        # ----------------------------------------------------
        # SAVE ALL RESULTS
        # ----------------------------------------------------

        all_path = (

            BASE_ROOT /
            "pnps_mean_summary_all_species.csv"

        )

        combined_df.to_csv(

            all_path,

            index=False

        )


        # ----------------------------------------------------
        # REMOVE MISSING pN/pS VALUES
        # ----------------------------------------------------

        filtered_path = (

            BASE_ROOT /
            "pnps_mean_summary_all_species_no_missing_ratio.csv"

        )

        combined_df.dropna(

            subset=["pN_over_pS"]

        ).to_csv(

            filtered_path,

            index=False

        )


        # ----------------------------------------------------
        # PRINT FINAL SUMMARY
        # ----------------------------------------------------

        print("\n" + "=" * 110)

        print("FINAL pN/pS ANALYSIS SUMMARY")

        print("=" * 110)

        print(

            f"{'Species':<30}"

            f"{'Genes processed':>18}"

        )

        print("-" * 50)

        gene_counts = (

            combined_df.groupby("Species")

            .size()

        )

        for species, count in gene_counts.items():

            print(

                f"{species:<30}"

                f"{count:>18}"

            )

        print("-" * 50)

        print(

            f"{'TOTAL':<30}"

            f"{len(combined_df):>18}"

        )

        print("\nCombined summary:")

        print(all_path)

        print("\nFiltered summary:")

        print(filtered_path)

        print(

            "\nTotal datasets processed:",

            combined_df["Species"].nunique()

        )

        print(

            "Total gene-level results:",

            len(combined_df)

        )


    print("\n" + "=" * 110)

    print("ALL pN/pS ANALYSES COMPLETED")

    print("Outputs are inside:", BASE_ROOT)

    print("=" * 110)


if __name__ == "__main__":

    main()
