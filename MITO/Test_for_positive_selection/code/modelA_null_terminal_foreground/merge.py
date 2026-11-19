#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

BASE = Path(".")

FILE1 = BASE / "modelA_null_lnL_values.csv"
FILE2 = BASE / "modelA_null_lnL_by_gene_species.csv"

OUT = BASE / "final_modelA_null.csv"

dfs = []

# -----------------------------
# File 1: old contrast format
# gene,contrast,ModelA_lnL,null_lnL,ModelA_source,null_source
# -----------------------------
if FILE1.exists():
    df1 = pd.read_csv(FILE1)

    df1 = df1.rename(columns={"contrast": "foreground"})

    df1 = df1[[
        "gene",
        "foreground",
        "ModelA_lnL",
        "null_lnL"
    ]]

    dfs.append(df1)
else:
    print(f"Missing: {FILE1}")

# -----------------------------
# File 2: new species foreground format
# gene,foreground,ModelA_lnL,null_lnL,ModelA_source,null_source
# -----------------------------
if FILE2.exists():
    df2 = pd.read_csv(FILE2)

    df2 = df2[[
        "gene",
        "foreground",
        "ModelA_lnL",
        "null_lnL"
    ]]

    dfs.append(df2)
else:
    print(f"Missing: {FILE2}")

if not dfs:
    raise SystemExit("No input files found.")

# -----------------------------
# Merge / append both tables
# -----------------------------
final = pd.concat(dfs, ignore_index=True)

# Convert lnL columns to numeric
final["ModelA_lnL"] = pd.to_numeric(final["ModelA_lnL"], errors="coerce")
final["null_lnL"] = pd.to_numeric(final["null_lnL"], errors="coerce")

# Optional: remove exact duplicate rows
final = final.drop_duplicates()

# Sort nicely
final = final.sort_values(["gene", "foreground"]).reset_index(drop=True)

# Save
final.to_csv(OUT, index=False)

print(f"Saved: {OUT}")
print(f"Rows: {len(final)}")
print(final.head())
