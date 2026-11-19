#!/usr/bin/env python3

from pathlib import Path
from collections import Counter

import numpy as np
import pandas as pd

from scipy.stats import fisher_exact

from Bio import SeqIO
from Bio.Data import CodonTable


# ============================================================
# 1. CONFIGURATION
# ============================================================

ROOT = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification"
)

BASE = ROOT / "neutrality_index"

PNPS_ROOT = (
    ROOT / "rev_pn_ps_sites_0.60/rev_corrected"
)

F1 = (
    BASE /
    "ancestral_dnds_highprob_filterallsites_0.60.csv"
)

F2 = (
    BASE /
    "pnps_retained_0.60_mean_summary_all_species_no_missing_ratio.csv"
)

F3 = BASE / "closest_pair_dS.csv"

F4 = (
    PNPS_ROOT /
    "corrected_dnds_pnps_site_mapping_summary.tsv"
)

OUTDIR = (
    BASE /
    "neutrality_index_results" /
    "corrected_0.60_NI_dS_lt1_Holm"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

DS_THRESHOLD = 1.0

MIN_CONS_FRAC = 0.60

GENETIC_CODE_ID = 4

ALPHA = 0.05


# ============================================================
# 2. CORRECT SPECIES MAPPING
# ============================================================

# Both ancestral and PNPS species labels are now corrected.
# Do NOT swap primaurelia or caudatum again.

SPECIES_MAP = {
    "biaurelia": "biau",
    "bursaria": "burs",
    "caudatum_clade_A": "caud_A",
    "caudatum_clade_B": "caud_B",
    "fokini": "foki",
    "multi": "mult",
    "pquin": "quin",
    "primaurelia_clade_A": "prim_A",
    "primaurelia_clade_B": "prim_B",
    "quadecaurelia": "quad",
    "sexaurelia": "sexa",
    "tetraurelia": "tetr",
    "triaurelia": "tria",
    "tribursaria": "tbur"
}


# ============================================================
# 3. GENETIC CODE
# ============================================================

ctab = CodonTable.unambiguous_dna_by_id[
    GENETIC_CODE_ID
]

AA_TABLE = ctab.forward_table

STOP_CODONS = set(ctab.stop_codons)

START_CODONS = (
    set(ctab.start_codons) - {"TTA"}
) | {"GTA"}

NUCS = "ACGT"


def translate_codon(codon, is_start=False):

    codon = codon.upper()

    if len(codon) != 3:

        return None

    if any(x not in NUCS for x in codon):

        return None

    if codon in STOP_CODONS:

        return None

    if is_start and codon in START_CODONS:

        return "M"

    return AA_TABLE.get(codon)


def split_codons(sequence):

    sequence = str(sequence).upper().replace(".", "-")

    if len(sequence) % 3 != 0:

        raise ValueError(
            "Sequence length is not divisible by 3"
        )

    return [

        sequence[i:i + 3]

        for i in range(0, len(sequence), 3)

    ]


# ============================================================
# 4. HOLM CORRECTION
# ============================================================

def holm_correction(pvalues):

    pvalues = np.asarray(
        pvalues,
        dtype=float
    )

    n = len(pvalues)

    adjusted = np.full(
        n,
        np.nan
    )

    order = np.argsort(pvalues)

    running_max = 0.0

    for rank, idx in enumerate(order):

        corrected = (
            (n - rank) * pvalues[idx]
        )

        running_max = max(
            running_max,
            corrected
        )

        adjusted[idx] = min(
            running_max,
            1.0
        )

    return adjusted


# ============================================================
# 5. READ RETAINED PNPS COORDINATES
# ============================================================

def get_retained_positions(species, gene):

    path = (

        PNPS_ROOT /

        species /

        "retained_sites_0.60" /

        f"{gene}_site_mapping.tsv"

    )

    if not path.is_file():

        raise FileNotFoundError(path)

    m = pd.read_csv(
        path,
        sep="\t"
    )

    m = m[
        m["status"] == "MAPPED"
    ].copy()

    if m.empty:

        raise ValueError(
            f"No mapped positions: {species}/{gene}"
        )

    if m["pnps_codon_index"].isna().any():

        raise ValueError(
            "Missing PNPS coordinates"
        )

    if m["dnds_codon_index"].isna().any():

        raise ValueError(
            "Missing DNDS coordinates"
        )

    if m["pnps_codon_index"].duplicated().any():

        raise ValueError(
            "Duplicate PNPS coordinates"
        )

    if m["dnds_codon_index"].duplicated().any():

        raise ValueError(
            "Duplicate DNDS coordinates"
        )

    retained = set(

        m["pnps_codon_index"].astype(int)

    )

    if min(retained) < 1:

        raise ValueError(
            "Invalid retained coordinates"
        )

    return retained


# ============================================================
# 6. FRESH INTEGER POLYMORPHIC CODON COUNTS
# ============================================================

def count_polymorphic_sites(species, gene):

    fasta = (

        PNPS_ROOT /

        species /

        "codon_alignment_retained_0.60" /

        f"{gene}_codon_aligned.fna"

    )

    if not fasta.is_file():

        raise FileNotFoundError(fasta)

    records = list(
        SeqIO.parse(str(fasta), "fasta")
    )

    if len(records) < 2:

        raise ValueError(
            "Fewer than two population isolates"
        )

    if len({r.id for r in records}) != len(records):

        raise ValueError(
            "Duplicate population isolate IDs"
        )

    arrays = [

        split_codons(r.seq)

        for r in records

    ]

    lengths = {
        len(a) for a in arrays
    }

    if len(lengths) != 1:

        raise ValueError(
            "Unequal population alignment lengths"
        )

    retained = get_retained_positions(
        species,
        gene
    )

    if max(retained) > len(arrays[0]):

        raise ValueError(
            "Retained coordinate outside alignment"
        )

    # Validate masking of excluded codons.

    for arr in arrays:

        for idx, codon in enumerate(arr, 1):

            if idx not in retained:

                if codon != "NNN":

                    raise ValueError(
                        f"Unmasked excluded codon: {idx}"
                    )

    pn = 0
    ps = 0

    monomorphic = 0

    ignored = 0

    consensus_analyzable = 0

    detail = []

    for idx in sorted(retained):

        is_start = (idx == 1)

        column = [

            arr[idx - 1]

            for arr in arrays

        ]

        valid = [

            codon

            for codon in column

            if translate_codon(
                codon,
                is_start
            ) is not None

        ]

        classification = ""
        consensus = ""
        consensus_frequency = np.nan

        if valid:

            consensus, count = (

                Counter(valid)

                .most_common(1)[0]

            )

            consensus_frequency = (
                count / len(records)
            )

        # Match the consensus requirement used in
        # pnps_0.60_corrected.py.

        if (

            not valid

            or consensus_frequency < MIN_CONS_FRAC

        ):

            ignored += 1

            classification = "Ignored_no_consensus"

        else:

            consensus_analyzable += 1

            if len(valid) < 2:

                ignored += 1

                classification = "Ignored_insufficient_data"

            else:

                unique_codons = sorted(
                    set(valid)
                )

                amino_acids = {

                    translate_codon(
                        codon,
                        is_start
                    )

                    for codon in unique_codons

                }

                if len(unique_codons) == 1:

                    monomorphic += 1

                    classification = "Monomorphic"

                elif len(amino_acids) == 1:

                    ps += 1

                    classification = "Synonymous"

                else:

                    pn += 1

                    classification = "Non-synonymous"

        detail.append({

            "Species": species,

            "Gene": gene,

            "PNPS_Codon_Index": idx,

            "Consensus_Codon": consensus,

            "Consensus_Frequency": consensus_frequency,

            "Valid_Isolates": len(valid),

            "Total_Isolates": len(records),

            "Unique_Codons": ";".join(
                sorted(set(valid))
            ),

            "Classification": classification

        })

    if (

        pn + ps + monomorphic + ignored

        != len(retained)

    ):

        raise ValueError(
            "Polymorphic codon count inconsistency"
        )

    detail_dir = (

        OUTDIR /

        "polymorphic_site_details" /

        species

    )

    detail_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    pd.DataFrame(detail).to_csv(

        detail_dir /

        f"{gene}_polymorphic_sites.tsv",

        sep="\t",

        index=False

    )

    return {

        "Gene": gene,

        "Species": species,

        "Pn_sites": pn,

        "Ps_sites": ps,

        "Monomorphic_Codons": monomorphic,

        "Ignored_Codons": ignored,

        "Fisher_Retained_Codons": len(retained),

        "Fisher_Consensus_Analyzable_Codons":
            consensus_analyzable,

        "Number_of_Isolates": len(records)

    }


# ============================================================
# 7. READ CORRECTED INPUT FILES
# ============================================================

for path in [F1, F2, F3, F4]:

    if not path.is_file():

        raise FileNotFoundError(path)


anc = pd.read_csv(F1)

poly = pd.read_csv(F2)

pairs = pd.read_csv(F3)

mapping = pd.read_csv(
    F4,
    sep="\t"
)

for frame in [anc, poly, pairs, mapping]:

    frame.columns = frame.columns.str.strip()


anc = anc.rename(columns={

    "gene": "Gene",

    "species": "Ancestral_species"

})

poly["Ancestral_species"] = (

    poly["Species"].map(SPECIES_MAP)

)

if poly["Ancestral_species"].isna().any():

    raise ValueError(
        "Unmapped PNPS species"
    )

keys = [
    "Gene",
    "Ancestral_species"
]

if anc.duplicated(keys).any():

    raise ValueError(
        "Duplicate ancestral gene-species rows"
    )

if poly.duplicated(keys).any():

    raise ValueError(
        "Duplicate PNPS gene-species rows"
    )

print("\nINPUT SUMMARY")

print("Ancestral rows:", len(anc))

print("PNPS rows:", len(poly))

print("Closest-pair rows:", len(pairs))


# ============================================================
# 8. NUMERIC CONVERSION
# ============================================================

for col in [

    "dn",

    "ds",

    "synonymous_sites",

    "non_synonymous_sites",

    "Normalized_dN",

    "Normalized_dS",

    "Normalized_dN/dS"

]:

    anc[col] = pd.to_numeric(

        anc[col],

        errors="coerce"

    )

for col in [

    "Mean_Dn",

    "Mean_Ds",

    "Mean_pN",

    "Mean_pS",

    "pN_over_pS",

    "Retained_Codons",

    "Consensus_Analyzable_Codons"

]:

    poly[col] = pd.to_numeric(

        poly[col],

        errors="coerce"

    )

pairs["dS"] = pd.to_numeric(

    pairs["dS"],

    errors="coerce"

)


# ============================================================
# 9. VERIFY CORRECTED CODON MAPPING
# ============================================================

mapping = mapping[

    mapping["status"] == "COMPLETE"

].copy()

mapping = mapping.rename(columns={

    "species": "Species",

    "gene": "Gene"

})

if mapping.duplicated(

    ["Species", "Gene"]

).any():

    raise ValueError(
        "Duplicate mapping rows"
    )

poly = poly.merge(

    mapping[[

        "Species",

        "Gene",

        "corrected_label",

        "dnds_retained",

        "pnps_mapped_retained"

    ]],

    on=["Species", "Gene"],

    how="left",

    validate="one_to_one"

)

if poly["dnds_retained"].isna().any():

    raise ValueError(
        "Missing validated mapping results"
    )

if not poly["Ancestral_species"].eq(

    poly["corrected_label"]

).all():

    raise ValueError(
        "Corrected species label mismatch"
    )

if not (

    poly["Retained_Codons"].eq(

        poly["dnds_retained"]

    )

    &

    poly["Retained_Codons"].eq(

        poly["pnps_mapped_retained"]

    )

).all():

    raise ValueError(
        "DNDS-PNPS retained codon mismatch"
    )

print("\nMapping validation: PASS")


# ============================================================
# 10. MERGE ANCESTRAL AND POLYMORPHISM DATA
# ============================================================

df = poly.merge(

    anc,

    on=keys,

    how="left",

    validate="one_to_one",

    indicator=True

)

if not df["_merge"].eq("both").all():

    raise ValueError(
        "Missing ancestral gene-species comparisons"
    )

df = df.drop(columns="_merge")

# Confirm that the ancestral site opportunities
# correspond to the corrected retained codon counts.

expected_sites = (
    df["Retained_Codons"] * 3
)

observed_sites = (

    df["synonymous_sites"]

    + df["non_synonymous_sites"]

)

match = np.isclose(

    expected_sites,

    observed_sites,

    atol=0.002,

    rtol=0

)

if not match.all():

    df.loc[~match].to_csv(

        OUTDIR /

        "ancestral_retained_count_mismatch.csv",

        index=False

    )

    raise ValueError(
        "Ancestral opportunity count mismatch"
    )

print(
    "Matched ancestral and PNPS rows:",
    len(df)
)


# ============================================================
# 11. CLOSEST-PAIR dS < 1 FILTER
# ============================================================

eligible_pairs = pairs[

    np.isfinite(pairs["dS"])

    & (pairs["dS"] >= 0)

    & (pairs["dS"] < DS_THRESHOLD)

].copy()


pair1 = eligible_pairs[[

    "gene",

    "sp1",

    "dS"

]].rename(columns={

    "gene": "Gene",

    "sp1": "Ancestral_species",

    "dS": "closest_pair_dS"

})


pair2 = eligible_pairs[[

    "gene",

    "sp2",

    "dS"

]].rename(columns={

    "gene": "Gene",

    "sp2": "Ancestral_species",

    "dS": "closest_pair_dS"

})

eligible = pd.concat(

    [pair1, pair2],

    ignore_index=True

)

# Select the minimum qualifying dS if a species
# appears in more than one predefined pair.

eligible = eligible.groupby(

    keys,

    as_index=False

)["closest_pair_dS"].min()


df = df.merge(

    eligible,

    on=keys,

    how="left",

    validate="one_to_one"

)

df.loc[

    df["closest_pair_dS"].isna()

].to_csv(

    OUTDIR /

    "excluded_no_qualifying_pair_dS.csv",

    index=False

)

df = df[

    df["closest_pair_dS"].notna()

].copy()

print(
    "Matched rows with closest-pair dS < 1:",
    len(df)
)


# ============================================================
# 12. APPLY ORIGINAL POSITIVE-COUNT FILTERS
# ============================================================

valid = np.ones(

    len(df),

    dtype=bool

)

for col in [

    "Mean_Dn",

    "Mean_Ds",

    "dn",

    "ds"

]:

    valid &= (

        np.isfinite(df[col])

        & (df[col] > 0)

    )

df.loc[~valid].to_csv(

    OUTDIR /

    "excluded_zero_or_invalid_counts.csv",

    index=False

)

df = df.loc[valid].copy()

print(
    "Rows after positive-count filtering:",
    len(df)
)


# ============================================================
# 13. OBSERVED COUNT-BASED NEUTRALITY INDEX
# ============================================================

# Preserve the original NI definition.

df["pN"] = df["Mean_Dn"]

df["pS"] = df["Mean_Ds"]

df["dN"] = df["dn"]

df["dS"] = df["ds"]

df["pN/pS"] = (

    df["pN"] / df["pS"]

)

df["dN/dS"] = (

    df["dN"] / df["dS"]

)

df["obs NI"] = (

    df["pN/pS"] /

    df["dN/dS"]

)


# ============================================================
# 14. NORMALIZED NEUTRALITY INDEX
# ============================================================

df["NI_normalized"] = np.nan

valid_normalized = (

    np.isfinite(df["pN_over_pS"])

    & np.isfinite(df["Normalized_dN/dS"])

    & (df["Normalized_dN/dS"] > 0)

)

df.loc[

    valid_normalized,

    "NI_normalized"

] = (

    df.loc[

        valid_normalized,

        "pN_over_pS"

    ]

    /

    df.loc[

        valid_normalized,

        "Normalized_dN/dS"

    ]

)


# ============================================================
# 15. CALCULATE FRESH POLYMORPHIC-SITE COUNTS
# ============================================================

print("\nCALCULATING POLYMORPHIC CODON COUNTS")

site_rows = []

for _, row in df.iterrows():

    species = row["Species"]

    gene = row["Gene"]

    result = count_polymorphic_sites(

        species,

        gene

    )

    if (

        result["Fisher_Retained_Codons"]

        != int(row["Retained_Codons"])

    ):

        raise ValueError(

            f"Fisher retained-count mismatch: "

            f"{species}/{gene}"

        )

    if (

        result["Fisher_Consensus_Analyzable_Codons"]

        != int(row["Consensus_Analyzable_Codons"])

    ):

        raise ValueError(

            f"Consensus-count mismatch: "

            f"{species}/{gene}"

        )

    site_rows.append(result)

    print(

        species,

        gene,

        "Pn =", result["Pn_sites"],

        "Ps =", result["Ps_sites"],

        "Retained =", result["Fisher_Retained_Codons"]

    )


site_df = pd.DataFrame(

    site_rows,

    columns=[

        "Gene",

        "Species",

        "Pn_sites",

        "Ps_sites",

        "Monomorphic_Codons",

        "Ignored_Codons",

        "Fisher_Retained_Codons",

        "Fisher_Consensus_Analyzable_Codons",

        "Number_of_Isolates"

    ]

)

site_df.to_csv(

    OUTDIR /

    "corrected_integer_polymorphic_site_counts.csv",

    index=False

)


df = df.merge(

    site_df,

    on=["Gene", "Species"],

    how="left",

    validate="one_to_one"

)


# ============================================================
# 16. FISHER'S EXACT TEST
# ============================================================

fisher_odds = []

fisher_p = []

for _, row in df.iterrows():

    values = [

        row["Pn_sites"],

        row["Ps_sites"],

        row["dn"],

        row["ds"]

    ]

    valid_counts = all(

        pd.notna(v)

        and np.isfinite(v)

        and v >= 0

        and float(v).is_integer()

        for v in values

    )

    if not valid_counts:

        fisher_odds.append(np.nan)

        fisher_p.append(np.nan)

        continue

    pn, ps, dn, ds = [

        int(v) for v in values

    ]

    if (

        pn + ps == 0

        or dn + ds == 0

    ):

        fisher_odds.append(np.nan)

        fisher_p.append(np.nan)

        continue

    table = [

        [pn, ps],

        [dn, ds]

    ]

    odds, pvalue = fisher_exact(

        table,

        alternative="two-sided"

    )

    fisher_odds.append(odds)

    fisher_p.append(pvalue)


df["est NI"] = fisher_odds

df["p"] = fisher_p


# ============================================================
# 17. HOLM MULTIPLE-TESTING CORRECTION
# ============================================================

df["adjp"] = np.nan

tested = np.isfinite(df["p"])

if tested.any():

    df.loc[tested, "adjp"] = holm_correction(

        df.loc[tested, "p"].values

    )

df["Significant_Holm_0.05"] = (

    df["adjp"] < ALPHA

)


# ============================================================
# 18. NI DIRECTION
# ============================================================

df["NI_direction"] = np.where(

    df["obs NI"] > 1,

    "Excess_nonsyn_polymorphism",

    np.where(

        df["obs NI"] < 1,

        "Excess_nonsyn_divergence",

        "NI_equal_1"

    )

)


# ============================================================
# 19. CODON RETENTION INFORMATION
# ============================================================

df["Consensus_Excluded_Codons"] = (

    df["Retained_Codons"]

    - df["Consensus_Analyzable_Codons"]

)

df["Consensus_Retention_Percent"] = (

    100

    * df["Consensus_Analyzable_Codons"]

    / df["Retained_Codons"]

)


# ============================================================
# 20. FINAL OUTPUT
# ============================================================

final_cols = [

    "Gene",

    "Species",

    "Ancestral_species",

    "node",

    "closest_pair_dS",

    "Retained_Codons",

    "Consensus_Analyzable_Codons",

    "Consensus_Excluded_Codons",

    "Consensus_Retention_Percent",

    "Number_of_Isolates",

    "Pairs",

    "pN",

    "pS",

    "dN",

    "dS",

    "pN/pS",

    "dN/dS",

    "obs NI",

    "Mean_pN",

    "Mean_pS",

    "pN_over_pS",

    "Normalized_dN",

    "Normalized_dS",

    "Normalized_dN/dS",

    "NI_normalized",

    "Pn_sites",

    "Ps_sites",

    "Monomorphic_Codons",

    "Ignored_Codons",

    "est NI",

    "p",

    "adjp",

    "Significant_Holm_0.05",

    "NI_direction"

]

df = df[final_cols].sort_values(

    ["Species", "Gene"]

).reset_index(drop=True)


fout = (

    OUTDIR /

    "gene_species_anc_DnDs_NI.csv"

)

df.to_csv(

    fout,

    index=False

)


# ============================================================
# 21. SIGNIFICANT RESULTS
# ============================================================

significant = df[

    df["Significant_Holm_0.05"]

].copy()

significant.to_csv(

    OUTDIR /

    "significant_genes_Holm_0.05.csv",

    index=False

)


# ============================================================
# 22. SPECIES SUMMARY
# ============================================================

summary = df.groupby(

    "Species",

    as_index=False

).agg(

    Genes=("Gene", "nunique"),

    Tested=("p", "count"),

    Significant=("Significant_Holm_0.05", "sum"),

    Total_Pn=("Pn_sites", "sum"),

    Total_Ps=("Ps_sites", "sum"),

    Total_Dn=("dN", "sum"),

    Total_Ds=("dS", "sum"),

    Mean_NI=("obs NI", "mean"),

    Median_NI=("obs NI", "median"),

    SD_NI=("obs NI", "std"),

    Mean_Normalized_NI=("NI_normalized", "mean"),

    Median_Normalized_NI=("NI_normalized", "median")

)


# Pooled count-based NI across genes passing the filters.

summary["Pooled_NI"] = (

    (summary["Total_Pn"] / summary["Total_Ps"])

    /

    (summary["Total_Dn"] / summary["Total_Ds"])

)

summary["Pooled_NI"] = (

    summary["Pooled_NI"].replace(

        [np.inf, -np.inf],

        np.nan

    )

)

summary.to_csv(

    OUTDIR /

    "species_NI_summary.csv",

    index=False

)


# ============================================================
# 23. SPLIT RESULTS BY SPECIES
# ============================================================

species_out = OUTDIR / "by_species"

species_out.mkdir(

    parents=True,

    exist_ok=True

)

for species, sub in df.groupby("Species"):

    sub.to_csv(

        species_out /

        f"{species}_NI.csv",

        index=False

    )


# ============================================================
# 24. PRINT FINAL RESULTS
# ============================================================

print("\n" + "=" * 75)

print("FINAL CORRECTED NEUTRALITY INDEX RESULTS")

print("=" * 75)

print("Closest-pair dS threshold:", DS_THRESHOLD)

print("Gene-species comparisons:", len(df))

print("Valid Fisher tests:", df["p"].notna().sum())

print("Holm significant:", len(significant))

print("\nSPECIES SUMMARY")

print(

    summary.round(6).to_string(index=False)

)

print("\nSIGNIFICANT GENE-SPECIES COMPARISONS")

if significant.empty:

    print("No significant comparisons.")

else:

    print(

        significant[[

            "Gene",

            "Species",

            "closest_pair_dS",

            "Pn_sites",

            "Ps_sites",

            "dN",

            "dS",

            "obs NI",

            "NI_normalized",

            "est NI",

            "p",

            "adjp"

        ]].to_string(index=False)

    )

print("\nMAIN OUTPUT:", fout)

print("OUTPUT DIRECTORY:", OUTDIR)

print("\nAnalysis complete.")
