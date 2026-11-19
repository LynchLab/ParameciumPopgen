#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path

# === NEW REVISION DIRECTORY ===
ROOT = Path(
    "/data/LynchLabCME/Paramecium/popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/pn_ps_new/new_pnps_rev"
)

INFILE = ROOT / "pnps_mean_summary_all_species_no_missing_ratio.csv"

# --- gene category rules ---
def gene_category(gene: str) -> str:
    g = str(gene).lower()

    if g.startswith("rp"):      # rpL14, rpS3, rpL2, ...
        return "RIBO"

    if g.startswith("ymf"):     # ymf56, ymf67, ...
        return "YMF"

    # treat everything else as ETC (atp, cob, cox, nadh, orf, yejR, etc.)
    return "ETC"


df = pd.read_csv(INFILE)

# normalize column names
df.columns = [c.strip() for c in df.columns]

# add category
df["Category"] = df["Gene"].apply(gene_category)

# pN/pS numeric (turn inf to NaN)
df["pN_over_pS"] = pd.to_numeric(
    df["pN_over_pS"],
    errors="coerce"
)

df.loc[np.isinf(df["pN_over_pS"]), "pN_over_pS"] = np.nan

# summarize per species per category
summary = (
    df.groupby(["Species", "Category"])["pN_over_pS"]
      .agg(
          mean_pN_over_pS="mean",
          median_pN_over_pS="median",
          count="count"
      )
      .reset_index()
      .sort_values(["Category", "Species"])
)

# write outputs (one file per category + a combined file)
summary.to_csv(
    ROOT / "pnps_category_summary_all.csv",
    index=False
)

for cat in ["ETC", "RIBO", "YMF"]:

    out = summary[summary["Category"] == cat].copy()

    out.to_csv(
        ROOT / f"pnps_{cat}_summary.csv",
        index=False
    )

print("✅ Wrote:")
print(f"  {ROOT / 'pnps_category_summary_all.csv'}")
print(f"  {ROOT / 'pnps_ETC_summary.csv'}")
print(f"  {ROOT / 'pnps_RIBO_summary.csv'}")
print(f"  {ROOT / 'pnps_YMF_summary.csv'}")
