# # # # =========================
# # # # PANEL C (boxed + 75° x-labels)
# # # # =========================
# # #
# # # import numpy as np
# # # import pandas as pd
# # # import matplotlib.pyplot as plt
# # #
# # # # ---- style ----
# # # plt.rcParams["font.family"] = "DejaVu Sans"
# # #
# # # AXIS_LABEL_FONTSIZE = 22
# # # TICK_FONTSIZE_X = 22
# # # TICK_FONTSIZE_Y = 22
# # #
# # # aurelia_point_color = "gray"
# # # aurelia_box_color = "lightgray"
# # #
# # # outgroup_colors = {
# # #     "P. caudatum": "#e69138",
# # #     "P. multimicronucleatum": "#9874f4",
# # #     "P. fokini": "#ffe599",
# # #     "P. bursaria": "#cc0000",
# # #     "P. tribursaria": "#88c96b",
# # # }
# # #
# # # rng = np.random.default_rng(3)
# # #
# # # # ---- data ----
# # # gc_data = [
# # #     {"Species": "P. biaurelia", "Protein-coding": 32.83, "rRNA": 35.86, "tRNA": 41.36, "Intergenic": 32.49},
# # #     {"Species": "P. decaurelia", "Protein-coding": 38.91, "rRNA": 36.37, "tRNA": 43.73, "Intergenic": 40.84},
# # #     {"Species": "P. dodecaurelia", "Protein-coding": 40.30, "rRNA": 36.52, "tRNA": 43.73, "Intergenic": 40.58},
# # #     {"Species": "P. jenningsi", "Protein-coding": 39.76, "rRNA": 36.80, "tRNA": 44.67, "Intergenic": 39.87},
# # #     {"Species": "P. novaurelia", "Protein-coding": 40.08, "rRNA": 35.97, "tRNA": 43.73, "Intergenic": 40.14},
# # #     {"Species": "P. octaurelia", "Protein-coding": 39.69, "rRNA": 35.77, "tRNA": 43.73, "Intergenic": 39.24},
# # #     {"Species": "P. pentaurelia", "Protein-coding": 39.63, "rRNA": 35.88, "tRNA": 43.73, "Intergenic": 39.85},
# # #     {"Species": "P. quindecaurelia", "Protein-coding": 33.34, "rRNA": 35.60, "tRNA": 44.44, "Intergenic": 29.07},
# # #     {"Species": "P. primaurelia", "Protein-coding": 35.85, "rRNA": 35.63, "tRNA": 40.84, "Intergenic": 40.57},
# # #     {"Species": "P. schewiakoffi", "Protein-coding": 37.61, "rRNA": 36.39, "tRNA": 43.73, "Intergenic": 37.49},
# # #     {"Species": "P. quadecaurelia", "Protein-coding": 38.71, "rRNA": 36.10, "tRNA": 38.18, "Intergenic": 31.77},
# # #     {"Species": "P. sexaurelia", "Protein-coding": 37.68, "rRNA": 35.30, "tRNA": 39.09, "Intergenic": 36.94},
# # #     {"Species": "P. sonneborni", "Protein-coding": 40.02, "rRNA": 36.43, "tRNA": 43.73, "Intergenic": 40.76},
# # #     {"Species": "P. tetraurelia", "Protein-coding": 41.54, "rRNA": 35.98, "tRNA": 41.36, "Intergenic": 38.44},
# # #     {"Species": "P. triaurelia", "Protein-coding": 35.65, "rRNA": 35.58, "tRNA": 40.84, "Intergenic": 33.66},
# # #     {"Species": "P. caudatum", "Protein-coding": 20.53, "rRNA": 32.03, "tRNA": 40.84, "Intergenic": 15.49},
# # #     {"Species": "P. multimicronucleatum", "Protein-coding": 19.15, "rRNA": 31.26, "tRNA": 40.84, "Intergenic": 13.87},
# # #     {"Species": "P. fokini", "Protein-coding": 20.80, "rRNA": 31.07, "tRNA": 39.50, "Intergenic": 12.52},
# # #     {"Species": "P. bursaria", "Protein-coding": 14.70, "rRNA": 26.24, "tRNA": 37.70, "Intergenic": 10.35},
# # #     {"Species": "P. tribursaria", "Protein-coding": 14.55, "rRNA": 26.94, "tRNA": 38.19, "Intergenic": 8.57},
# # # ]
# # #
# # # gc_df = pd.DataFrame(gc_data)
# # #
# # # outgroups = list(outgroup_colors.keys())
# # # gc_df["Group"] = gc_df["Species"].apply(lambda s: "Outgroup" if s in outgroups else "Aurelia")
# # #
# # # gc_long = gc_df.melt(
# # #     id_vars=["Species", "Group"],
# # #     value_vars=["Protein-coding", "Intergenic", "rRNA", "tRNA"],
# # #     var_name="Region",
# # #     value_name="GC"
# # # )
# # #
# # # # ---- order ----
# # # region_order = ["Intergenic","Protein-coding", "rRNA", "tRNA"]
# # # positions = np.arange(len(region_order))
# # #
# # # # ---- plot ----
# # # fig, ax = plt.subplots(figsize=(6, 6))
# # #
# # # # boxplot
# # # box_data = [
# # #     gc_long.loc[(gc_long["Group"] == "Aurelia") & (gc_long["Region"] == r), "GC"].values
# # #     for r in region_order
# # # ]
# # #
# # # ax.boxplot(
# # #     box_data,
# # #     positions=positions,
# # #     widths=0.5,
# # #     showfliers=False,
# # #     patch_artist=True,
# # #     boxprops=dict(facecolor=aurelia_box_color, edgecolor="black"),
# # #     medianprops=dict(color="black"),
# # #     whiskerprops=dict(color="black"),
# # #     capprops=dict(color="black"),
# # # )
# # #
# # # # aurelia points
# # # for i, r in enumerate(region_order):
# # #     vals = gc_long.loc[(gc_long["Group"] == "Aurelia") & (gc_long["Region"] == r), "GC"].values
# # #     jitter = rng.uniform(-0.1, 0.1, size=len(vals))
# # #     ax.scatter(np.full(len(vals), i) + jitter, vals, color=aurelia_point_color, s=20, alpha=0.7)
# # #
# # # # outgroups
# # # for sp, col in outgroup_colors.items():
# # #     sub = gc_long[gc_long["Species"] == sp]
# # #     for i, r in enumerate(region_order):
# # #         vals = sub.loc[sub["Region"] == r, "GC"].values
# # #         if len(vals):
# # #             jitter = rng.uniform(-0.1, 0.1, size=len(vals))
# # #             ax.scatter(np.full(len(vals), i) + jitter, vals, color=col, s=45, edgecolor="black")
# # #
# # # # ---- axes ----
# # # ax.set_ylabel("Median GC content (%)", fontsize=AXIS_LABEL_FONTSIZE)
# # #
# # # ax.set_xticks(positions)
# # # ax.set_xticklabels(region_order, fontsize=TICK_FONTSIZE_X, rotation=35, ha="right")
# # #
# # # ax.tick_params(axis="y", labelsize=TICK_FONTSIZE_Y)
# # #
# # # # ---- full box (FIXED) ----
# # # for spine in ["top", "right", "left", "bottom"]:
# # #     ax.spines[spine].set_visible(True)
# # #     ax.spines[spine].set_linewidth(1.5)
# # #     ax.spines[spine].set_color("black")
# # #
# # # plt.tight_layout()
# # # plt.savefig("panel_C_final.png", dpi=600, bbox_inches="tight")
# # # plt.savefig("panel_C_final.pdf", bbox_inches="tight")
# # # plt.close()
# #
# # # =========================
# # # PANEL B (match Panel C style: font + size + boxed)
# # # =========================
# #
# # import numpy as np
# # import pandas as pd
# # import matplotlib.pyplot as plt
# #
# # # ---- style (SAME as Panel C) ----
# # plt.rcParams["font.family"] = "DejaVu Sans"
# #
# # AXIS_LABEL_FONTSIZE = 22
# # TICK_FONTSIZE_X = 22
# # TICK_FONTSIZE_Y = 22
# #
# # aurelia_point_color = "gray"
# # aurelia_box_color = "lightgray"
# #
# # outgroup_colors = {
# #     "P. caudatum": "#e69138",
# #     "P. multimicronucleatum": "#9874f4",
# #     "P. fokini": "#ffe599",
# #     "P. bursaria": "#cc0000",
# #     "P. tribursaria": "#88c96b",
# # }
# #
# # rng = np.random.default_rng(3)
# #
# # # ---- input ----
# # coords_file = "combined_gene_coords_table.csv"
# # coords_df = pd.read_csv(coords_file)
# #
# # coords_df["sample"] = coords_df["sample"].astype(str).str.strip()
# # coords_df["gene_name"] = coords_df["gene_name"].astype(str).str.strip()
# #
# # coords_df = coords_df[
# #     ~coords_df["gene_name"].str.lower().str.contains(r"trna|rrna|rna", regex=True)
# # ].copy()
# #
# # coords_df["normalized_length"] = coords_df.groupby("gene_name")["length"].transform(
# #     lambda x: x / x.median()
# # )
# #
# # sample_name_map = {
# #     "caud": "P. caudatum",
# #     "burs": "P. bursaria",
# #     "tbur": "P. tribursaria",
# #     "mult": "P. multimicronucleatum",
# #     "foki": "P. fokini",
# # }
# #
# # coords_df["species"] = coords_df["sample"].map(sample_name_map).fillna(coords_df["sample"])
# #
# # aurelia_codes = ["tetr","tria","pent","sexa","octa","dode","tred","biau","deca","jenn","nova","prima","psch","quad","sonn"]
# # other_codes = ["caud","mult","foki","burs","tbur"]
# #
# # aurelia_df = coords_df[coords_df["sample"].isin(aurelia_codes)]
# # others_df  = coords_df[coords_df["sample"].isin(other_codes)]
# #
# # # ---- genes ----
# # selected_genes = ["cox2", "cob", "nadh1-b", "nadh10", "nadh5", "rpS19", "ymf66"]
# # positions = np.arange(len(selected_genes))
# #
# # # ---- plot ----
# # fig, ax = plt.subplots(figsize=(6, 6))  # SAME size as Panel C
# #
# # # boxplot
# # box_data = [
# #     aurelia_df.loc[aurelia_df["gene_name"] == g, "normalized_length"].dropna().values
# #     for g in selected_genes
# # ]
# #
# # ax.boxplot(
# #     box_data,
# #     positions=positions,
# #     widths=0.5,
# #     showfliers=False,
# #     patch_artist=True,
# #     boxprops=dict(facecolor=aurelia_box_color, edgecolor="black"),
# #     medianprops=dict(color="black"),
# #     whiskerprops=dict(color="black"),
# #     capprops=dict(color="black"),
# # )
# #
# # # aurelia points
# # for i, g in enumerate(selected_genes):
# #     vals = aurelia_df.loc[aurelia_df["gene_name"] == g, "normalized_length"].dropna().values
# #     if len(vals):
# #         jitter = rng.uniform(-0.1, 0.1, size=len(vals))
# #         ax.scatter(np.full(len(vals), i) + jitter, vals, color=aurelia_point_color, s=20, alpha=0.7)
# #
# # # outgroups
# # for sp, col in outgroup_colors.items():
# #     sub = others_df[others_df["species"] == sp]
# #     for i, g in enumerate(selected_genes):
# #         vals = sub.loc[sub["gene_name"] == g, "normalized_length"].dropna().values
# #         if len(vals):
# #             jitter = rng.uniform(-0.1, 0.1, size=len(vals))
# #             ax.scatter(np.full(len(vals), i) + jitter, vals, color=col, s=45, edgecolor="black")
# #
# # # ---- axes ----
# # ax.set_ylabel("Normalized gene length", fontsize=AXIS_LABEL_FONTSIZE)
# #
# # ax.set_xticks(positions)
# # ax.set_xticklabels(selected_genes, fontsize=TICK_FONTSIZE_X, rotation=35, ha="right")
# #
# # ax.tick_params(axis="y", labelsize=TICK_FONTSIZE_Y)
# #
# # # ---- full box ----
# # for spine in ["top", "right", "left", "bottom"]:
# #     ax.spines[spine].set_visible(True)
# #     ax.spines[spine].set_linewidth(1.7)
# #     ax.spines[spine].set_color("black")
# #
# # plt.tight_layout()
# # plt.savefig("panel_B_final.png", dpi=600, bbox_inches="tight")
# # plt.savefig("panel_B_final.pdf", bbox_inches="tight")
# # plt.close()
#
# =========================
# PANEL A (match Panel B/C style: font + boxed + 6x6 size)
# =========================

import re
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# ---- style (same as Panel B/C) ----
plt.rcParams["font.family"] = "DejaVu Sans"

AXIS_LABEL_FONTSIZE = 35
TICK_FONTSIZE_X = 20
TICK_FONTSIZE_Y = 14

# ---- input ----
INPUT_FILE = "gene_presence_absence_matrix_2.csv"
heat_df = pd.read_csv(INPUT_FILE, index_col=0)

# ---- clean ----
if "orfX" in heat_df.index:
    heat_df = heat_df.drop(index="orfX")

drop_cols = [
    c for c in heat_df.columns
    if ("tetrahymena" in c.lower())
    or ("gigas" in c.lower())
    or ("pquin" in c.lower())
    or ("calkinski" in c.lower())
]
if drop_cols:
    heat_df = heat_df.drop(columns=drop_cols)

def to_bin(x):
    s = str(x).strip().lower()
    if s in {"1", "true", "t", "yes", "y"}:
        return 1
    elif s in {"0", "false", "f", "no", "n", ""}:
        return 0
    else:
        try:
            return 1 if float(s) != 0 else 0
        except Exception:
            return 0

heat_df = heat_df.apply(lambda col: col.map(to_bin))

# ---- rename species ----
species_fullname_map = {
    "quindecaurelia": "P. quindecaurelia",
    "quadecaurelia": "P. quadecaurelia",
    "tredecaurelia": "P. tredecaurelia",
    "dodecaurelia": "P. dodecaurelia",
    "decaurelia": "P. decaurelia",
    "novaurelia": "P. novaurelia",
    "octaurelia": "P. octaurelia",
    "sexaurelia": "P. sexaurelia",
    "pentaurelia": "P. pentaurelia",
    "tetraurelia": "P. tetraurelia",
    "triaurelia": "P. triaurelia",
    "biaurelia": "P. biaurelia",
    "primaurelia": "P. primaurelia",
    "sonneborni": "P. sonneborni",
    "jenningsi": "P. jenningsi",
    "Psche": "P. schewiakoffi",
    "caudatum": "P. caudatum",
    "multimicronucleatum": "P. multimicronucleatum",
    "multi": "P. multimicronucleatum",
    "fokini": "P. fokini",
    "bursaria": "P. bursaria",
    "tribursaria": "P. tribursaria",
}

compiled_species = [
    (k, re.compile(rf"(?i)(?:^|[^a-z]){re.escape(k)}(?:$|[^a-z])"))
    for k in sorted(species_fullname_map.keys(), key=len, reverse=True)
]

def rename_species(col):
    low = col.lower()
    for k, rx in compiled_species:
        if rx.search(low):
            return species_fullname_map[k]
    return col

heat_df.columns = [rename_species(c) for c in heat_df.columns]

# ---- order columns ----
aurelia_order = [
    "P. primaurelia", "P. biaurelia", "P. triaurelia", "P. tetraurelia",
    "P. pentaurelia", "P. sexaurelia", "P. octaurelia", "P. novaurelia",
    "P. decaurelia", "P. dodecaurelia", "P. tredecaurelia",
    "P. quadecaurelia", "P. quindecaurelia", "P. sonneborni",
    "P. jenningsi", "P. schewiakoffi"
]
group_order = [
    aurelia_order,
    ["P. caudatum"],
    ["P. multimicronucleatum"],
    ["P. fokini"],
    ["P. bursaria", "P. tribursaria"],
]

ordered_cols = []
seen = set()
for group in group_order:
    for sp in group:
        if sp in heat_df.columns and sp not in seen:
            ordered_cols.append(sp)
            seen.add(sp)

ordered_cols += [c for c in heat_df.columns if c not in seen]
heat_df = heat_df[ordered_cols]

# ---- order rows ----
gene_order = [
    "atp9", "cob", "cox1", "cox2", "nadh1-a", "nadh1-b", "nadh2", "nadh3",
    "nadh4", "nadh4L", "nadh5", "nadh6", "nadh7", "nadh9", "nadh10",
    "rpL2", "rpL6", "rpL14", "rpL16", "rpL32", "rpS3", "rpS12", "rpS13",
    "rpS14", "rpS19", "yejR", "ymf56", "ymf57", "ymf59", "ymf61", "ymf63",
    "ymf64", "ymf65", "ymf66", "ymf67", "ymf68", "ymf76", "ymf78", "ymf79",
    "ymf80", "ymf83", "ymf84", "orfL", "orfY", "orfZ"
]

final_rows = [g for g in gene_order if g in heat_df.index] + [g for g in heat_df.index if g not in gene_order]
heat_df = heat_df.loc[final_rows]

# ---- plot ----
fig, ax = plt.subplots(figsize=(15, 14))

heat_cmap = sns.color_palette(["#f4e04d", "#4c78a8"])

sns.heatmap(
    heat_df,
    cmap=heat_cmap,
    cbar=False,
    linewidths=0.8,
    linecolor="black",
    xticklabels=True,
    yticklabels=True,
    ax=ax
)



ax.set_xlabel("Species", fontsize=30, labelpad=5)   # ↓ default ~10 → 5
ax.set_ylabel("Genes", fontsize=30, labelpad=5)

ax.tick_params(axis="x", labelsize=TICK_FONTSIZE_X, rotation=30)
ax.tick_params(axis="y", labelsize=TICK_FONTSIZE_Y)

for tick in ax.get_xticklabels():
    tick.set_horizontalalignment("right")

# ---- full box ----
for spine in ["top", "right", "left", "bottom"]:
    ax.spines[spine].set_visible(True)
    ax.spines[spine].set_linewidth(1.5)
    ax.spines[spine].set_color("black")

plt.tight_layout()
plt.savefig("panel_A_final.png", dpi=600, bbox_inches="tight")
plt.savefig("panel_A_final.pdf", bbox_inches="tight")
plt.close()

# =========================
# PANEL C (with boxed legend)
# =========================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ---- style ----
plt.rcParams["font.family"] = "DejaVu Sans"

AXIS_LABEL_FONTSIZE = 22
TICK_FONTSIZE_X = 22
TICK_FONTSIZE_Y = 22

aurelia_point_color = "gray"
aurelia_box_color = "lightgray"

# ---- updated distinct colors ----
outgroup_colors = {
    "P. caudatum": "#E69F00",
    "P. multimicronucleatum": "#56B4E9",
    "P. fokini": "#009E73",
    "P. protobursaria": "#D55E00",
    "P. tritobursaria": "#CC79A7",
}

rng = np.random.default_rng(3)

# ---- data ----
gc_data = [
    {"Species": "P. biaurelia", "Protein-coding": 32.83, "rRNA": 35.86, "tRNA": 41.36, "Intergenic": 32.49},
    {"Species": "P. decaurelia", "Protein-coding": 38.91, "rRNA": 36.37, "tRNA": 43.73, "Intergenic": 40.84},
    {"Species": "P. dodecaurelia", "Protein-coding": 40.30, "rRNA": 36.52, "tRNA": 43.73, "Intergenic": 40.58},
    {"Species": "P. jenningsi", "Protein-coding": 39.76, "rRNA": 36.80, "tRNA": 44.67, "Intergenic": 39.87},
    {"Species": "P. novaurelia", "Protein-coding": 40.08, "rRNA": 35.97, "tRNA": 43.73, "Intergenic": 40.14},
    {"Species": "P. octaurelia", "Protein-coding": 39.69, "rRNA": 35.77, "tRNA": 43.73, "Intergenic": 39.24},
    {"Species": "P. pentaurelia", "Protein-coding": 39.63, "rRNA": 35.88, "tRNA": 43.73, "Intergenic": 39.85},
    {"Species": "P. quindecaurelia", "Protein-coding": 33.34, "rRNA": 35.60, "tRNA": 44.44, "Intergenic": 29.07},
    {"Species": "P. primaurelia", "Protein-coding": 35.85, "rRNA": 35.63, "tRNA": 40.84, "Intergenic": 40.57},
    {"Species": "P. schewiakoffi", "Protein-coding": 37.61, "rRNA": 36.39, "tRNA": 43.73, "Intergenic": 37.49},
    {"Species": "P. quadecaurelia", "Protein-coding": 38.71, "rRNA": 36.10, "tRNA": 38.18, "Intergenic": 31.77},
    {"Species": "P. sexaurelia", "Protein-coding": 37.68, "rRNA": 35.30, "tRNA": 39.09, "Intergenic": 36.94},
    {"Species": "P. sonneborni", "Protein-coding": 40.02, "rRNA": 36.43, "tRNA": 43.73, "Intergenic": 40.76},
    {"Species": "P. tetraurelia", "Protein-coding": 41.54, "rRNA": 35.98, "tRNA": 41.36, "Intergenic": 38.44},
    {"Species": "P. triaurelia", "Protein-coding": 35.65, "rRNA": 35.58, "tRNA": 40.84, "Intergenic": 33.66},
    {"Species": "P. caudatum", "Protein-coding": 20.53, "rRNA": 32.03, "tRNA": 40.84, "Intergenic": 15.49},
    {"Species": "P. multimicronucleatum", "Protein-coding": 19.15, "rRNA": 31.26, "tRNA": 40.84, "Intergenic": 13.87},
    {"Species": "P. fokini", "Protein-coding": 20.80, "rRNA": 31.07, "tRNA": 39.50, "Intergenic": 12.52},
    {"Species": "P. protobursaria", "Protein-coding": 14.70, "rRNA": 26.24, "tRNA": 37.70, "Intergenic": 10.35},
    {"Species": "P. tritobursaria", "Protein-coding": 14.55, "rRNA": 26.94, "tRNA": 38.19, "Intergenic": 8.57},
]

gc_df = pd.DataFrame(gc_data)

outgroups = list(outgroup_colors.keys())
gc_df["Group"] = gc_df["Species"].apply(lambda s: "Outgroup" if s in outgroups else "Aurelia")

gc_long = gc_df.melt(
    id_vars=["Species", "Group"],
    value_vars=["Protein-coding", "Intergenic", "rRNA", "tRNA"],
    var_name="Region",
    value_name="GC"
)

# ---- order ----
region_order = ["Intergenic", "Protein-coding", "rRNA", "tRNA"]
positions = np.arange(len(region_order))

# ---- plot ----
fig, ax = plt.subplots(figsize=(6, 6))

# boxplot
box_data = [
    gc_long.loc[(gc_long["Group"] == "Aurelia") & (gc_long["Region"] == r), "GC"].values
    for r in region_order
]

ax.boxplot(
    box_data,
    positions=positions,
    widths=0.5,
    showfliers=False,
    patch_artist=True,
    boxprops=dict(facecolor=aurelia_box_color, edgecolor="black"),
    medianprops=dict(color="black"),
    whiskerprops=dict(color="black"),
    capprops=dict(color="black"),
)

# aurelia points
for i, r in enumerate(region_order):
    vals = gc_long.loc[(gc_long["Group"] == "Aurelia") & (gc_long["Region"] == r), "GC"].values
    jitter = rng.uniform(-0.1, 0.1, size=len(vals))
    ax.scatter(np.full(len(vals), i) + jitter, vals, color=aurelia_point_color, s=20, alpha=0.7)

# outgroups
for sp, col in outgroup_colors.items():
    sub = gc_long[gc_long["Species"] == sp]
    for i, r in enumerate(region_order):
        vals = sub.loc[sub["Region"] == r, "GC"].values
        if len(vals):
            jitter = rng.uniform(-0.1, 0.1, size=len(vals))
            ax.scatter(np.full(len(vals), i) + jitter, vals, color=col, s=45, edgecolor="black")

# ---- axes ----
ax.set_ylabel("Median GC content (%)", fontsize=AXIS_LABEL_FONTSIZE)
ax.set_xticks(positions)
ax.set_xticklabels(region_order, fontsize=TICK_FONTSIZE_X, rotation=35, ha="right")
ax.tick_params(axis="y", labelsize=TICK_FONTSIZE_Y)

# ---- boxed axes ----
for spine in ["top", "right", "left", "bottom"]:
    ax.spines[spine].set_visible(True)
    ax.spines[spine].set_linewidth(1.5)
    ax.spines[spine].set_color("black")

# ---- legend (boxed) ----
legend_elements = [
    Line2D([0], [0], marker='o', color='w', label='Aurelia',
           markerfacecolor='gray', markersize=8)
]

for sp, col in outgroup_colors.items():
    legend_elements.append(
        Line2D([0], [0], marker='o', color='w', label=sp,
               markerfacecolor=col, markeredgecolor='black', markersize=8)
    )

leg = ax.legend(
    handles=legend_elements,
    loc='lower right',
    frameon=True,
    fontsize=12
)

leg.get_frame().set_edgecolor('black')
leg.get_frame().set_linewidth(1.5)
leg.get_frame().set_facecolor('white')

plt.tight_layout()
plt.savefig("panel_C_final.png", dpi=600, bbox_inches="tight")
plt.savefig("panel_C_final.pdf", bbox_inches="tight")
plt.close()