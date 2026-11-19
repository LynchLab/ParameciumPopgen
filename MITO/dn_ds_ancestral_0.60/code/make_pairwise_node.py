
#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

# ============================================================
# INPUT AND OUTPUT
# ============================================================

INFILE = Path("closest_internal_node_rooted.csv")

OUTFILE = Path(
    "closest_internal_node_mito_all_icode3_for_pairwise.csv"
)

# ============================================================
# 1. READ INPUT
# ============================================================

if not INFILE.exists():
    raise FileNotFoundError(
        f"Input file not found: {INFILE}"
    )

df = pd.read_csv(INFILE, dtype=str)

required = [
    "gene",
    "species_code",
    "closest_internal_node"
]

missing = [col for col in required if col not in df.columns]

if missing:
    raise ValueError(
        f"Missing required columns: {missing}"
    )

print(f"Total input rows: {len(df)}")

# ============================================================
# 2. SELECT AND RENAME COLUMNS
# ============================================================

out = df[
    ["gene", "species_code", "closest_internal_node"]
].copy()

out = out.rename(columns={
    "species_code": "species",
    "closest_internal_node": "internal_node"
})

for col in out.columns:
    out[col] = out[col].astype("string").str.strip()

# ============================================================
# 3. HANDLE MISSING INTERNAL NODES
# ============================================================

missing_nodes = (
    out["internal_node"].isna() |
    out["internal_node"].eq("")
)

if missing_nodes.any():

    print(
        f"WARNING: {missing_nodes.sum()} rows "
        "have missing ancestral nodes."
    )

    print(out.loc[missing_nodes].to_string(index=False))

    # Do not generate invalid names like node_nan
    out = out.loc[~missing_nodes].copy()

# ============================================================
# 4. CONVERT TO node_<NUMBER>
# ============================================================

def format_node(value):

    value = str(value).strip()

    # Accept existing node_ prefix if present
    if value.startswith("node_"):
        value = value[5:]

    number = float(value)

    if not number.is_integer():
        raise ValueError(
            f"Invalid internal node ID: {value}"
        )

    return f"node_{int(number)}"


out["internal_node"] = out["internal_node"].apply(
    format_node
)

# ============================================================
# 5. REMOVE INVALID OR DUPLICATE ROWS
# ============================================================

out = out.dropna(
    subset=["gene", "species", "internal_node"]
)

out = out[
    out["gene"].ne("") &
    out["species"].ne("")
].copy()

duplicates = out.duplicated(
    subset=["gene", "species"],
    keep=False
)

if duplicates.any():

    print("ERROR: Duplicate gene/species entries:")

    print(
        out.loc[duplicates].to_string(index=False)
    )

    raise ValueError(
        "Duplicate gene/species combinations detected"
    )

# ============================================================
# 6. SORT RESULTS
# ============================================================

out = out.sort_values(
    ["gene", "species"]
).reset_index(drop=True)

# ============================================================
# 7. SAVE OUTPUT
# ============================================================

out.to_csv(
    OUTFILE,
    index=False
)

# ============================================================
# 8. SUMMARY
# ============================================================

print("\n========================================")
print("PAIRWISE ANCESTRAL NODE MAPPING")
print("========================================")

print(f"Genes: {out['gene'].nunique()}")
print(f"Species codes: {out['species'].nunique()}")
print(f"Total mappings: {len(out)}")
print(f"Output: {OUTFILE}")

print("\nFirst 20 rows:")
print(out.head(20).to_string(index=False))

print("\nDone.")

