#!/usr/bin/env python3

import pandas as pd

INFILE = "BEB_confident_positive_sites.csv"
OUTFILE = "BEB_sites_grouped.csv"

df = pd.read_csv(INFILE)

# Format site like: 521 G 0.958*
def make_site_label(row):
    prob = float(row["BEB_PP_w_gt_1"])
    stars = str(row["stars"]) if pd.notna(row["stars"]) else ""
    return f"{int(row['site'])} {row['aa']} {prob:.3f}{stars}"

df["Sites Under selection"] = df.apply(make_site_label, axis=1)

# Group all sites for each gene + foreground
out = (
    df.groupby(["gene", "foreground"], as_index=False)
      .agg({
          "Sites Under selection": lambda x: ", ".join(x),
          "site": "count"
      })
      .rename(columns={"site": "n_sites"})
)

# Optional: put columns in your desired order
out = out[["gene", "foreground", "Sites Under selection", "n_sites"]]

out.to_csv(OUTFILE, index=False)

print(f"Saved: {OUTFILE}")
