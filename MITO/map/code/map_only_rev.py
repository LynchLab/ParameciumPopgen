
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np

from matplotlib.lines import Line2D

# ============================================================
# 1. INPUT FILES
# ============================================================

csv_file = (
    "315_species_genetic_geographic_mito/"
    "315_geographic_cordinate_with_pop.csv"
)

world_map_file = (
    "https://naturalearth.s3.amazonaws.com/"
    "110m_cultural/ne_110m_admin_0_countries.zip"
)

# ============================================================
# 2. LOAD DATA
# ============================================================

df = pd.read_csv(csv_file)

df.columns = (
    df.columns
    .str.replace("'", "", regex=False)
    .str.strip()
)

df["species"] = (
    df["species"]
    .astype(str)
    .str.replace("'", "", regex=False)
    .str.strip()
)

df["latitude"] = pd.to_numeric(
    df["latitude"],
    errors="coerce"
)

df["longitude"] = pd.to_numeric(
    df["longitude"],
    errors="coerce"
)

# Remove rows with missing coordinates
df = df.dropna(
    subset=["latitude", "longitude"]
).copy()

# ============================================================
# 3. MAP ABBREVIATED SPECIES TO FULL NAMES
# ============================================================

species_fullname_map = {

    # Bursaria species
    "bursaria": "P. protobursaria",
    "tribursaria": "P. tritobursaria",

    # Other species
    "multi": "P. multimicronucleatum",
    "multimicronucleatum": "P. multimicronucleatum",
    "fokini": "P. fokini",
    "caudatum": "P. caudatum",

    # Aurelia species
    "primaurelia": "P. primaurelia",
    "biaurelia": "P. biaurelia",
    "triaurelia": "P. triaurelia",
    "tetraurelia": "P. tetraurelia",
    "sexaurelia": "P. sexaurelia",
    "quindecaurelia": "P. quindecaurelia",
    "octaurelia": "P. octaurelia",
    "dodecaurelia": "P. dodecaurelia",
    "decaurelia": "P. decaurelia",
    "pentaurelia": "P. pentaurelia",
    "quadecaurelia": "P. quadecaurelia",
    "tredecaurelia": "P. tredecaurelia",
    "novaurelia": "P. novaurelia",

    # Additional species
    "calkinsi": "P. calkinsi",
    "sonneborni": "P. sonneborni",
    "jenningsi": "P. jenningsi",

    # Alternative species identifiers
    "Psch": "P. schweikoffi",
    "psch": "P. schweikoffi",
    "schweikoffi": "P. schweikoffi",
    "schewiakoffi": "P. schweikoffi"
}

df["full_species"] = (
    df["species"]
    .map(species_fullname_map)
    .fillna(df["species"])
)

# ============================================================
# 4. FINAL SPECIES COLOR MAP
# ============================================================

color_map = {

    "P. primaurelia": "#8CCF35",
    "P. biaurelia": "#F28E2B",
    "P. triaurelia": "#4053D3",
    "P. tetraurelia": "#6355D8",
    "P. sexaurelia": "#B446D2",
    "P. quindecaurelia": "#00B5D8",

    "P. caudatum": "#D62728",
    "P. multimicronucleatum": "#E7A800",
    "P. fokini": "#009688",

    "P. protobursaria": "#32B36B",
    "P. tritobursaria": "#FF9850",

    # Additional species
    "P. calkinsi": "#0072B2",
    "P. sonneborni": "#A6761D",
    "P. jenningsi": "#C4B000",
    "P. octaurelia": "#E7298A",
    "P. dodecaurelia": "#8C564B",
    "P. decaurelia": "#7F3C8D",
    "P. pentaurelia": "#17BECF",
    "P. schweikoffi": "#B2182B",
    "P. quadecaurelia": "#006D2C",
    "P. tredecaurelia": "#B5CF35",
    "P. novaurelia": "#1F77B4"
}

# ============================================================
# 5. CHECK FOR SPECIES WITHOUT COLORS
# ============================================================

unmapped_species = sorted(
    set(df["full_species"]) - set(color_map)
)

if unmapped_species:

    print("\nWARNING: Species without assigned colors:")

    for species in unmapped_species:
        print("  ", species)

# ============================================================
# 6. CREATE GEODATAFRAME
# ============================================================

gdf = gpd.GeoDataFrame(
    df,
    geometry=gpd.points_from_xy(
        df["longitude"],
        df["latitude"]
    ),
    crs="EPSG:4326"
)

# ============================================================
# 7. ADD JITTER FOR OVERLAPPING COORDINATES
# ============================================================

np.random.seed(42)

counts = (
    gdf.groupby(["latitude", "longitude"])
    .size()
    .reset_index(name="count")
)

gdf = gdf.merge(
    counts,
    on=["latitude", "longitude"],
    how="left"
)

jitter_strength = 3.0

gdf["longitude_jitter"] = gdf.apply(
    lambda row:
        row["longitude"]
        + jitter_strength * (np.random.rand() - 0.5)
        if row["count"] > 1
        else row["longitude"],
    axis=1
)

gdf["latitude_jitter"] = gdf.apply(
    lambda row:
        row["latitude"]
        + jitter_strength * (np.random.rand() - 0.5)
        if row["count"] > 1
        else row["latitude"],
    axis=1
)

# ============================================================
# 8. LOAD WORLD MAP
# ============================================================

world = gpd.read_file(world_map_file)

# ============================================================
# 9. CREATE FIGURE
# ============================================================

fig, ax = plt.subplots(
    figsize=(15, 8)
)

# ============================================================
# 10. PLOT WORLD MAP
# ============================================================

world.plot(
    ax=ax,
    color="#cfcfcf",
    edgecolor="white",
    linewidth=0.4,
    zorder=1
)

# ============================================================
# 11. PLOT SPECIES POINTS
# ============================================================

for species, color in color_map.items():

    subset = gdf[
        gdf["full_species"] == species
    ]

    if not subset.empty:

        ax.scatter(
            subset["longitude_jitter"],
            subset["latitude_jitter"],
            color=color,
            edgecolor="black",
            linewidth=0.7,
            s=65,
            alpha=0.95,
            zorder=3
        )

# ============================================================
# 12. AXIS FORMATTING
# ============================================================

ax.set_xlim(-180, 180)
ax.set_ylim(-60, 85)

ax.set_xlabel(
    "Longitude",
    fontsize=17
)

ax.set_ylabel(
    "Latitude",
    fontsize=17
)

ax.tick_params(
    axis="both",
    labelsize=13,
    width=1.2,
    length=6
)

for spine in ax.spines.values():

    spine.set_linewidth(1.2)

# ============================================================
# 13. LEGEND — BOXED WITH ITALIC SCIENTIFIC NAMES
# ============================================================

present_species = [
    species
    for species in color_map
    if species in set(gdf["full_species"])
]

legend_handles = [

    Line2D(
        [0], [0],
        marker="o",
        linestyle="None",
        label=species,
        markerfacecolor=color_map[species],
        markeredgecolor="black",
        markeredgewidth=0.7,
        markersize=9
    )

    for species in present_species
]

legend = ax.legend(

    handles=legend_handles,

    title="Species",

    loc="center left",
    bbox_to_anchor=(1.02, 0.5),

    prop={
        "family": "DejaVu Sans",
        "style": "italic",
        "size": 11
    },

    title_fontsize=13,

    # Box appearance
    frameon=True,
    fancybox=False,
    framealpha=1.0,
    facecolor="white",
    edgecolor="black",

    # Spacing
    borderpad=1.0,
    labelspacing=0.6,
    handletextpad=0.8,

    ncol=1
)

# Set legend border thickness
legend.get_frame().set_linewidth(1.2)

# Legend title: bold, not italic
legend.get_title().set_fontweight("bold")
legend.get_title().set_fontstyle("normal")

# ============================================================
# 14. LAYOUT
# ============================================================

plt.subplots_adjust(
    left=0.08,
    right=0.78,
    top=0.95,
    bottom=0.12
)

# ============================================================
# 15. SAVE FIGURE
# ============================================================

plt.savefig(
    "Figure1_map_only_with_legend.pdf",
    format="pdf",
    bbox_inches="tight"
)

plt.savefig(
    "Figure1_map_only_with_legend.png",
    dpi=600,
    bbox_inches="tight"
)

plt.show()

print("\nFigure saved successfully.")
print("PDF: Figure1_map_only_with_legend.pdf")
print("PNG: Figure1_map_only_with_legend.png")
