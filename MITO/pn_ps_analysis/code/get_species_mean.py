#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path


# ============================================
# INPUT AND OUTPUT DIRECTORIES
# ============================================

ROOT = Path(
    "/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/pn_ps_new/new_pnps_rev"
)

INFILE = ROOT / "pnps_mean_summary_all_species_no_missing_ratio.csv"

OUTDIR = ROOT / "avg"
OUTDIR.mkdir(parents=True, exist_ok=True)


# ============================================
# READ DATA
# ============================================

df = pd.read_csv(INFILE)

df.columns = [c.strip() for c in df.columns]


# ============================================
# CLEAN NUMERIC COLUMNS
# ============================================

for col in ["pN_over_pS", "Mean_pN", "Mean_pS"]:

    df[col] = pd.to_numeric(
        df[col],
        errors="coerce"
    )

    df[col] = df[col].replace(
        [np.inf, -np.inf],
        np.nan
    )


# ============================================
# DEFINE GENE GROUPS
# ============================================

# ETC: cox, nadh, yejR, atp
etc_mask = (
    df["Gene"].str.startswith("cox", na=False) |
    df["Gene"].str.startswith("nadh", na=False) |
    df["Gene"].str.startswith("yejR", na=False) |
    df["Gene"].str.startswith("atp", na=False)
)

# RIBO: rpS and rpL
ribo_mask = (
    df["Gene"].str.startswith("rpS", na=False) |
    df["Gene"].str.startswith("rpL", na=False)
)

# YMF: ymf genes (case-insensitive)
ymf_mask = (
    df["Gene"]
    .str.lower()
    .str.startswith("ymf", na=False)
)


# ============================================
# 1. ETC, RIBO, AND YMF SUMMARIES
# ============================================

columns = [
    "Species",
    "Gene",
    "pN_over_pS",
    "Mean_pN",
    "Mean_pS"
]

# ETC genes
etc = df.loc[etc_mask, columns].copy()
etc["Class"] = "ETC"

# Ribosomal genes
ribo = df.loc[ribo_mask, columns].copy()
ribo["Class"] = "RIBO"

# YMF genes
ymf = df.loc[ymf_mask, columns].copy()
ymf["Class"] = "YMF"

# Combine categories
combined = pd.concat(
    [etc, ribo, ymf],
    ignore_index=True
)


# ============================================
# CALCULATE MEAN, MEDIAN, AND COUNTS
# ============================================

summary = (
    combined
    .groupby(["Species", "Class"], as_index=False)
    .agg(

        mean_pN_pS=("pN_over_pS", "mean"),
        median_pN_pS=("pN_over_pS", "median"),
        n_genes_pN_pS=("pN_over_pS", "count"),

        mean_pN=("Mean_pN", "mean"),
        median_pN=("Mean_pN", "median"),
        n_genes_pN=("Mean_pN", "count"),

        mean_pS=("Mean_pS", "mean"),
        median_pS=("Mean_pS", "median"),
        n_genes_pS=("Mean_pS", "count"),

        total_genes=("Gene", "count")

    )
)

summary = summary.sort_values(
    ["Species", "Class"]
)


# ============================================
# SAVE COMBINED LONG FORMAT
# ============================================

summary.to_csv(
    OUTDIR / "per_species_ETC_RIBO_YMF_mean_median_summary.csv",
    index=False
)


# ============================================
# SAVE COMBINED WIDE FORMAT
# ============================================

summary_wide = summary.pivot(
    index="Species",
    columns="Class",
    values=[
        "mean_pN_pS",
        "median_pN_pS",
        "n_genes_pN_pS",

        "mean_pN",
        "median_pN",
        "n_genes_pN",

        "mean_pS",
        "median_pS",
        "n_genes_pS",

        "total_genes"
    ]
)

# Flatten column names
summary_wide.columns = [
    f"{cls}_{metric}"
    for metric, cls in summary_wide.columns
]

summary_wide = summary_wide.reset_index()

summary_wide.to_csv(
    OUTDIR / "per_species_ETC_RIBO_YMF_mean_median_wide.csv",
    index=False
)


# ============================================
# SAVE SEPARATE CATEGORY SUMMARIES
# ============================================

for cls in ["ETC", "RIBO", "YMF"]:

    out = summary[
        summary["Class"] == cls
    ].copy()

    out.to_csv(
        OUTDIR / f"{cls}_species_mean_median_summary.csv",
        index=False
    )


# ============================================
# 2. OVERALL SPECIES MEAN + MEDIAN
# ============================================

# Include ALL genes:
# ETC, RIBO, YMF, ORF, and other gene types.
# Each species/clade is treated separately.

overall = (
    df.groupby("Species", as_index=False)
    .agg(

        mean_pN_pS=("pN_over_pS", "mean"),
        median_pN_pS=("pN_over_pS", "median"),
        n_genes_pN_pS=("pN_over_pS", "count"),

        mean_pN=("Mean_pN", "mean"),
        median_pN=("Mean_pN", "median"),
        n_genes_pN=("Mean_pN", "count"),

        mean_pS=("Mean_pS", "mean"),
        median_pS=("Mean_pS", "median"),
        n_genes_pS=("Mean_pS", "count"),

        total_genes=("Gene", "count")

    )
)

overall = overall.sort_values("Species")


# ============================================
# SAVE OVERALL SPECIES SUMMARY
# ============================================

overall.to_csv(
    OUTDIR / "per_species_overall_mean_median_pN_pS.csv",
    index=False
)


# ============================================
# PRINT RESULTS
# ============================================

print("\n======================================")
print("ETC, RIBO, YMF MEAN AND MEDIAN")
print("======================================\n")

print(summary.to_string(index=False))


print("\n======================================")
print("OVERALL SPECIES MEAN AND MEDIAN")
print("======================================\n")

print(overall.to_string(index=False))


print("\nAll results saved in:")
print(OUTDIR)

print("\nFiles written:")

print("  per_species_ETC_RIBO_YMF_mean_median_summary.csv")
print("  per_species_ETC_RIBO_YMF_mean_median_wide.csv")
print("  ETC_species_mean_median_summary.csv")
print("  RIBO_species_mean_median_summary.csv")
print("  YMF_species_mean_median_summary.csv")
print("  per_species_overall_mean_median_pN_pS.csv")
