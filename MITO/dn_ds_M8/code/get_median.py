import pandas as pd

INFILE = "M8_beta_p_q_omega.csv"
OUTFILE = "M8_group_median_omega_errorbars.csv"

ETC = [
    "nadh1-a", "nadh1-b", "nadh2", "nadh3", "nadh4", "nadh4L",
    "nadh5", "nadh6", "nadh7", "nadh9", "nadh10",
    "cob", "cox1", "cox2", "atp9", "yejR"
]

df = pd.read_csv(INFILE)

def assign_group(gene):
    if gene in ETC:
        return "ETC"
    elif gene.startswith("rpL"):
        return "rpL"
    elif gene.startswith("rpS"):
        return "rpS"
    elif gene.startswith("rp"):
        return "ribo"
    else:
        return "other"

df["group"] = df["gene"].apply(assign_group)

rows = []

# ETC, rpL, rpS separately, and combined ribosomal = all genes starting with rp
groups_to_run = {
    "ETC": df[df["gene"].isin(ETC)],
    "rpL": df[df["gene"].str.startswith("rpL", na=False)],
    "rpS": df[df["gene"].str.startswith("rpS", na=False)],
    "ribo": df[df["gene"].str.startswith("rp", na=False)]
}

for group, sub in groups_to_run.items():
    sub = sub.copy()
    vals = sub["omega_p_over_p_plus_q"].dropna()

    median = vals.median()
    q1 = vals.quantile(0.25)
    q3 = vals.quantile(0.75)

    rows.append({
        "group": group,
        "n_genes": len(vals),
        "genes": ";".join(sub["gene"].tolist()),
        "median_omega_p_over_p_plus_q": median,
        "q1": q1,
        "q3": q3,
        "error_low": median - q1,
        "error_high": q3 - median,
        "min": vals.min(),
        "max": vals.max()
    })

out = pd.DataFrame(rows)
out.to_csv(OUTFILE, index=False)

print(f"wrote {OUTFILE}")
print(out.to_string(index=False))
