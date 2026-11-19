from scipy.stats import spearmanr
import pandas as pd

df = pd.read_csv("per_species_means.tsv", sep="\t")

rho, p_value = spearmanr(
    df["Mean_pN_pS"],
    df["Mean_pS"]
)

print(f"Spearman rho: {rho:.6f}")
print(f"P-value: {p_value:.6f}")
print(f"N species: {len(df)}")
