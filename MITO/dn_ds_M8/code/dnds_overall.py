# import pandas as pd
# import matplotlib.pyplot as plt
#
# # Load the data
# df = pd.read_csv('M8_mean_omega')
#
# # Set up the figure
# plt.figure(figsize=(12, 6))
#
# # Create bar plot
# bars = plt.bar(df['gene'], df['omega'], color=plt.cm.tab20.colors)
#
# # Add labels and title
# plt.xlabel('Gene', fontsize=14)
# plt.ylabel('dN/dS (omega)', fontsize=14)
# plt.title('dN/dS Values Across Genes', fontsize=16, fontweight='bold')
#
# # Rotate x-axis labels for readability
# plt.xticks(rotation=45, ha='right')
#
# # Add gridlines
# plt.grid(axis='y', linestyle='--', alpha=0.7)
#
# # Adjust layout
# plt.tight_layout()
#
# # Save the plot as a PDF
# plt.savefig('dnds_barplot.pdf', format='pdf')
#
# # Display the plot
# plt.show()
#
#
# import pandas as pd
# import matplotlib.pyplot as plt
# import seaborn as sns
#
# # ---- Build the dataset ----
# data = [
#     # Electron Transport genes
#     ("atp9", 0.16767, "Electron Transport"),
#     ("cob", 0.02840, "Electron Transport"),
#     ("cox1", 0.06351, "Electron Transport"),
#     ("cox2", 0.05647, "Electron Transport"),
#     ("nadh1-a", 0.05876, "Electron Transport"),
#     ("nadh1-b", 0.03377, "Electron Transport"),
#     ("nadh10", 0.04540, "Electron Transport"),
#     ("nadh2", 0.11137, "Electron Transport"),
#     ("nadh3", 0.07239, "Electron Transport"),
#     ("nadh4", 0.04390, "Electron Transport"),
#     ("nadh4L", 0.05274, "Electron Transport"),
#     ("nadh5", 0.06430, "Electron Transport"),
#     ("nadh6", 0.04739, "Electron Transport"),
#     ("nadh7", 0.05387, "Electron Transport"),
#     ("nadh9", 0.12720, "Electron Transport"),
#
#     # Ribosomal Proteins
#     ("rpL14", 0.05257, "Ribosomal Proteins"),
#     ("rpL16", 0.04668, "Ribosomal Proteins"),
#     ("rpL2",  0.06011, "Ribosomal Proteins"),
#     ("rpL32", 0.12474, "Ribosomal Proteins"),
#     ("rpL6",  0.07841, "Ribosomal Proteins"),
#     ("rpS12", 0.06925, "Ribosomal Proteins"),
#     ("rpS13", 0.05213, "Ribosomal Proteins"),
#     ("rpS14", 0.10443, "Ribosomal Proteins"),
#     ("rpS19", 0.09600, "Ribosomal Proteins"),
#     ("rpS3",  0.11779, "Ribosomal Proteins"),
#
#     # Ciliate-Specific Genes (ymf)
#     ("ymf56", 0.08687, "Ciliate-Specific Genes"),
#     ("ymf57", 0.04061, "Ciliate-Specific Genes"),
#     ("ymf59", 0.13523, "Ciliate-Specific Genes"),
#     ("ymf61", 0.12195, "Ciliate-Specific Genes"),
#     ("ymf63", 0.12995, "Ciliate-Specific Genes"),
#     ("ymf64", 0.16360, "Ciliate-Specific Genes"),
#     ("ymf65", 0.06246, "Ciliate-Specific Genes"),
#     ("ymf66", 0.05113, "Ciliate-Specific Genes"),
#     ("ymf67", 0.10740, "Ciliate-Specific Genes"),
#     ("ymf68", 0.03631, "Ciliate-Specific Genes"),
#     ("ymf76", 0.17293, "Ciliate-Specific Genes"),
#     ("ymf78", 0.08876, "Ciliate-Specific Genes"),
#     ("ymf79", 0.10824, "Ciliate-Specific Genes"),
#     ("ymf80", 0.05193, "Ciliate-Specific Genes"),
#     ("ymf83", 0.12818, "Ciliate-Specific Genes"),
#     ("ymf84", 0.13097, "Ciliate-Specific Genes"),
# ]
#
# # Create dataframe
# df = pd.DataFrame(data, columns=["Gene", "dN/dS", "Group"])
#
# # ---- Set custom colors ----
# palette_colors = {
#     "Electron Transport": "#1f77b4",     # Blue
#     "Ribosomal Proteins": "#ff7f0e",     # Orange
#     "Ciliate-Specific Genes": "#2ca02c"  # Green
# }
#
# # ---- Create the boxplot ----
# plt.figure(figsize=(9, 6))
# sns.boxplot(data=df, x="Group", y="dN/dS", palette=palette_colors)
#
# # Add swarmplot to show each gene as a point
# sns.swarmplot(data=df, x="Group", y="dN/dS", color="black", alpha=0.7, size=5)
#
# # Labels and title
# plt.xlabel("Functional Group", fontsize=14)
# plt.ylabel("dN/dS (omega)", fontsize=14)
# plt.title("Distribution of dN/dS Across Functional Groups", fontsize=16, fontweight='bold')
#
# # Rotate group labels for clarity
# plt.xticks(rotation=15)
#
# # Tight layout for clean look
# plt.tight_layout()
#
# # Save the figure
# plt.savefig("dnds_boxplot_groups_clean.pdf", format="pdf")
#
# # Show plot
# plt.show()
#
#
# import pandas as pd
#
# # Load the CSV file
# df = pd.read_csv('closest_pairs_dS.csv')  # Update file path if needed
#
# # Group by 'pair' and compute mean and median (and count for reference)
# pair_stats = (
#     df.groupby('pair', as_index=False)
#       .agg(dS_mean=('dS', 'mean'),
#            dS_median=('dS', 'median'),
#            n=('dS', 'size'))
#       .sort_values('pair')
# )
#
# # Print the results
# print("Mean and median dS for each species pair:\n")
# print(pair_stats)
#
# # Save to CSV if needed
# pair_stats.to_csv('dS_mean_median_per_pair.csv', index=False)





import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# =========================
# Load the data
# =========================
file_path = "M8_beta_p_q_omega_new.csv"
df = pd.read_csv(file_path)

# =========================
# Define functional group mapping
# =========================
functional_group_map = {
    # Electron Transport genes
    "atp9": "Electron Transport",
    "cob": "Electron Transport",
    "cox1": "Electron Transport",
    "cox2": "Electron Transport",
    "nadh1-a": "Electron Transport",
    "nadh1-b": "Electron Transport",
    "nadh10": "Electron Transport",
    "nadh2": "Electron Transport",
    "nadh3": "Electron Transport",
    "nadh4": "Electron Transport",
    "nadh4L": "Electron Transport",
    "nadh5": "Electron Transport",
    "nadh6": "Electron Transport",
    "nadh7": "Electron Transport",
    "nadh9": "Electron Transport",
    "yejR": "Electron Transport",

    # Ribosomal Proteins
    "rpL14": "Ribosomal Proteins",
    "rpL16": "Ribosomal Proteins",
    "rpL2":  "Ribosomal Proteins",
    "rpL32": "Ribosomal Proteins",
    "rpL6":  "Ribosomal Proteins",
    "rpS12": "Ribosomal Proteins",
    "rpS13": "Ribosomal Proteins",
    "rpS14": "Ribosomal Proteins",
    "rpS19": "Ribosomal Proteins",
    "rpS3":  "Ribosomal Proteins",

    # Ciliate-Specific Genes
    "ymf56": "Ciliate-Specific Genes",
    "ymf57": "Ciliate-Specific Genes",
    "ymf59": "Ciliate-Specific Genes",
    "ymf61": "Ciliate-Specific Genes",
    "ymf63": "Ciliate-Specific Genes",
    "ymf64": "Ciliate-Specific Genes",
    "ymf65": "Ciliate-Specific Genes",
    "ymf66": "Ciliate-Specific Genes",
    "ymf67": "Ciliate-Specific Genes",
    "ymf68": "Ciliate-Specific Genes",
    "ymf76": "Ciliate-Specific Genes",
    "ymf78": "Ciliate-Specific Genes",
    "ymf79": "Ciliate-Specific Genes",
    "ymf80": "Ciliate-Specific Genes",
    "ymf83": "Ciliate-Specific Genes",
    "ymf84": "Ciliate-Specific Genes"
}

# =========================
# Add functional group column
# =========================
df['functional_group'] = df['gene'].map(functional_group_map)

# Filter out rows with no mapping
df_filtered = df.dropna(subset=['functional_group'])

# =========================
# Define fixed functional group order
# =========================
group_order = ["Electron Transport", "Ribosomal Proteins", "Ciliate-Specific Genes"]
df_filtered['functional_group'] = pd.Categorical(df_filtered['functional_group'], categories=group_order, ordered=True)

# =========================
# Sort by functional group order and omega descending
# =========================
df_sorted = df_filtered.sort_values(by=['functional_group', 'omega_p_over_p_plus_q'], ascending=[True, False])

# =========================
# Define custom colors
# =========================
palette_colors = {
    "Electron Transport": "#ff7f0e",     # Blue
    "Ribosomal Proteins": "#2ca02c",     # Orange
    "Ciliate-Specific Genes": "#1f77b4" # Green
}

# Assign colors
bar_colors = [palette_colors[group] for group in df_sorted['functional_group']]

# =========================
# Create the bar plot
# =========================
plt.figure(figsize=(14, 7))
plt.bar(df_sorted['gene'], df_sorted['omega_p_over_p_plus_q'], color=bar_colors)

# Labels and title
plt.xlabel('Gene', fontsize=24)
plt.ylabel('dN/dS (Omega)', fontsize=24)
plt.title('dN/dS Values Across Genes by Functional Group', fontsize=30)

# Rotate x-axis labels for readability
plt.xticks(rotation=45, ha='right',fontsize = 16)
plt.yticks(fontsize=18)
# Add gridlines
plt.grid(axis='y', linestyle='--', alpha=0.7)

handles = [
    Patch(facecolor=palette_colors[g], edgecolor="black", label=g)
    for g in group_order
]

legend = plt.legend(
    handles=handles,
    title="Functional Group",
    fontsize=16,          # ↓ smaller legend text
    title_fontsize=18,    # slightly larger title
    loc="upper right",
    frameon=True,
    borderpad=0.5,
    labelspacing=0.4,
    handletextpad=0.5
)

legend.get_frame().set_edgecolor("black")
legend.get_frame().set_linewidth(1.2)
legend.get_frame().set_facecolor("white")
# Adjust layout
plt.tight_layout()

# Save the plot
plt.savefig("dnds_barplot_grouped_fixed_order.png", format="png")

# Show the plot
plt.show()


