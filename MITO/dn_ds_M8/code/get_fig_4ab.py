#!/usr/bin/env python3

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

from pathlib import Path
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.ticker import (
    FixedLocator,
    FuncFormatter,
    NullFormatter
)


# ============================================================
# INPUT FILES
# ============================================================

MEANS_FILE = Path(
    "Figure_4A_Pearson_MinMax_50_Revised_species_means_rev.tsv"
)

REG_FILE = Path(
    "Figure_4A_Pearson_MinMax_50_Revised_50_regressions_rev.tsv"
)

FIN_PNPS = Path(
    "pnps_mean_summary_all_species_no_missing_ratio_rev.csv"
)

FIN_DNDS = Path(
    "M8_beta_p_q_omega_new.csv"
)

EXPECTED_ITERATIONS = 50

OUT_PREFIX = "FINAL_combined_Pearson_ribbon_bisector_rev"


# ============================================================
# CHECK INPUT FILES
# ============================================================

for file in [
    MEANS_FILE,
    REG_FILE,
    FIN_PNPS,
    FIN_DNDS
]:

    if not file.is_file():

        raise FileNotFoundError(
            f"Input file not found: {file}"
        )

    print(f"Input file: {file}")


# ============================================================
# PANEL A: READ SPECIES-LEVEL DATA
# ============================================================

species_df = pd.read_csv(
    MEANS_FILE,
    sep="\t"
)

reg_df = pd.read_csv(
    REG_FILE,
    sep="\t"
)

species_df.columns = species_df.columns.str.strip()

reg_df.columns = [
    col.strip().lower().replace(" ", "_")
    for col in reg_df.columns
]


# ============================================================
# PANEL A: IDENTIFY REGRESSION COLUMNS
# ============================================================

column_aliases = {

    "Pearson_r": [
        "pearson_r",
        "r",
        "pearson",
        "pearson_r_log10",
        "pearson_r_log",
        "correlation"
    ],

    "Slope": [
        "slope",
        "slope_log10",
        "regression_slope",
        "log10_slope"
    ],

    "Intercept": [
        "intercept",
        "intercept_log10",
        "regression_intercept",
        "log10_intercept"
    ],

    "Iteration": ["iteration"],

    "N_species": ["n_species"]

}

for target, aliases in column_aliases.items():

    match = next(
        (col for col in aliases if col in reg_df.columns),
        None
    )

    if match is None:

        if target in ["Iteration", "N_species"]:
            continue

        raise ValueError(
            f"Missing regression column: {target}"
        )

    reg_df = reg_df.rename(
        columns={match: target}
    )


# ============================================================
# PANEL A: VALIDATE SPECIES DATA
# ============================================================

required_cols = [
    "Species",
    "Mean_pS",
    "Mean_pN_pS"
]

for col in required_cols:

    if col not in species_df.columns:

        raise ValueError(
            f"Missing required column: {col}"
        )

for col in ["Mean_pS", "Mean_pN_pS"]:

    species_df[col] = pd.to_numeric(
        species_df[col],
        errors="raise"
    )

for col in ["Pearson_r", "Slope", "Intercept"]:

    reg_df[col] = pd.to_numeric(
        reg_df[col],
        errors="raise"
    )

if (
    len(species_df) < 3
    or species_df["Species"].duplicated().any()
):

    raise ValueError(
        "Expected at least three unique species/clades."
    )

if len(reg_df) != EXPECTED_ITERATIONS:

    raise ValueError(
        f"Expected {EXPECTED_ITERATIONS} iterations, "
        f"found {len(reg_df)}."
    )

if "Iteration" in reg_df.columns:

    if reg_df["Iteration"].duplicated().any():

        raise ValueError(
            "Duplicate iteration IDs."
        )

if "N_iterations" in species_df.columns:

    if not (
        species_df["N_iterations"] == EXPECTED_ITERATIONS
    ).all():

        raise ValueError(
            "Inconsistent species iteration counts."
        )

if "N_species" in reg_df.columns:

    if not (
        reg_df["N_species"] == len(species_df)
    ).all():

        raise ValueError(
            "Inconsistent number of species across iterations."
        )

if not np.isfinite(
    reg_df[["Pearson_r", "Slope", "Intercept"]]
).all().all():

    raise ValueError(
        "Invalid regression coefficients."
    )

if (reg_df["Pearson_r"].abs() > 1).any():

    raise ValueError(
        "Invalid Pearson correlation coefficients."
    )


# ============================================================
# PANEL A: SPECIES COLORS
# ============================================================


SPECIES_COLORS = {
    "P. biaurelia": "#FF8C00",            # Orange
    "P. protobursaria": "#8B4513",        # Brown

    "P. caudatum Clade A": "#E41A1C",     # Red
    "P. caudatum Clade B": "#E41A1C",     # Red

    "P. fokini": "#56B4E9",               # Light blue
    "P. multimicronucleatum": "#984EA3",  # Violet
    "P. quindecaurelia": "#FFD700",       # Yellow

    "P. primaurelia Clade A": "#009E73",  # Green
    "P. primaurelia Clade B": "#009E73",  # Green

    "P. sexaurelia": "#00008B",           # Dark blue
    "P. tetraurelia": "#00CED1",          # Magenta
    "P. triaurelia": "#333333",           # Charcoal
    "P. tritobursaria": "#F781BF",        # Pink
    "P. quadecaurelia": "#999999"         # Gray
}

species_df["Species"] = (
    species_df["Species"]
    .astype(str)
    .str.strip()
)

unknown_species = (
    set(species_df["Species"])
    - set(SPECIES_COLORS)
)

if unknown_species:

    raise ValueError(
        f"Missing species colors: {unknown_species}"
    )


# ============================================================
# PANEL A: SPECIES MARKERS
# ============================================================

def get_marker(species):

    if "Clade A" in species:
        return "^"

    if "Clade B" in species:
        return "s"

    return "o"


# ============================================================
# PANEL A: ITALIC SPECIES LEGEND
# ============================================================

def italic_species_label(species):

    if " Clade " in species:

        name, clade = species.split(
            " Clade ",
            1
        )

        return (
            r"$\mathit{"
            + name.replace(" ", r"\ ")
            + "}$"
            + f" Clade {clade}"
        )

    return (
        r"$\mathit{"
        + species.replace(" ", r"\ ")
        + "}$"
    )


# ============================================================
# PANEL A: EXTRACT SPECIES MEANS
# ============================================================

x = species_df["Mean_pS"].to_numpy()

y = species_df["Mean_pN_pS"].to_numpy()

if (
    not np.isfinite(x).all()
    or not np.isfinite(y).all()
    or np.any(x <= 0)
    or np.any(y <= 0)
):

    raise ValueError(
        "Logarithmic axes require positive finite values."
    )


# ============================================================
# PANEL A: PEARSON CORRELATION ACROSS 50 ITERATIONS
# ============================================================

mean_r = reg_df["Pearson_r"].mean()

sd_r = reg_df["Pearson_r"].std(ddof=1)

min_r = reg_df["Pearson_r"].min()

max_r = reg_df["Pearson_r"].max()

median_r = reg_df["Pearson_r"].median()

slopes = reg_df["Slope"].to_numpy()

intercepts = reg_df["Intercept"].to_numpy()

mean_slope = slopes.mean()

sd_slope = slopes.std(ddof=1)

mean_intercept = intercepts.mean()


# ============================================================
# PANEL A: FULL X-AXIS COVERAGE
# ============================================================

X_MIN = min(
    0.003,
    x.min() / 1.1
)

X_MAX = max(
    0.3,
    x.max() * 1.1
)

x_line = np.geomspace(
    X_MIN,
    X_MAX,
    1000
)

log_grid = np.log10(x_line)


# ============================================================
# PANEL A: PREDICT ALL 50 REGRESSION LINES
# ============================================================

predictions = 10 ** (

    intercepts[:, None]

    + slopes[:, None] * log_grid[None, :]

)


# ============================================================
# PANEL A: MINIMUM-MAXIMUM REGRESSION RIBBON
# ============================================================

y_lower = predictions.min(axis=0)

y_upper = predictions.max(axis=0)


# ============================================================
# PANEL A: MEAN REGRESSION LINE
# USING MEAN SLOPE AND MEAN INTERCEPT
# ============================================================

y_line = 10 ** (

    mean_intercept

    + mean_slope * log_grid

)


# ============================================================
# PANEL A: Y-AXIS LIMITS
# ============================================================

Y_MIN = min(
    0.035,
    y.min() / 1.1,
    y_lower.min() / 1.1
)

Y_MAX = max(
    0.65,
    y.max() * 1.1,
    y_upper.max() * 1.1
)


# ============================================================
# PRINT PANEL A STATISTICS
# ============================================================

print("\n" + "=" * 75)

print("PANEL A: PEARSON CORRELATION ACROSS 50 ITERATIONS")

print("=" * 75)

print(f"Number of species/clades : {len(species_df)}")
print(f"Number of iterations     : {len(reg_df)}")

print(f"Mean Pearson r           : {mean_r:.6f}")
print(f"SD Pearson r             : {sd_r:.6f}")
print(f"Median Pearson r         : {median_r:.6f}")
print(f"Minimum Pearson r        : {min_r:.6f}")
print(f"Maximum Pearson r        : {max_r:.6f}")

print(f"Mean slope               : {mean_slope:.6f}")
print(f"SD slope                 : {sd_slope:.6f}")
print(f"Minimum slope            : {slopes.min():.6f}")
print(f"Maximum slope            : {slopes.max():.6f}")
print(f"Mean intercept           : {mean_intercept:.6f}")

print("=" * 75)


# ============================================================
# PANEL B: GENE SETS
# ============================================================

lgnames = {

    "ETC": [

        "nadh1-a", "nadh1-b", "nadh2", "nadh3",
        "nadh4", "nadh4L", "nadh5", "nadh6",
        "nadh7", "nadh9", "nadh10",
        "cob", "cox1", "cox2", "atp9", "yejR"

    ],

    "RP": [

        "rpL2", "rpL6", "rpL14", "rpL16", "rpL32",
        "rpS3", "rpS12", "rpS13", "rpS14", "rpS19"

    ],

    "YMF": [

        "ymf56", "ymf57", "ymf59", "ymf61",
        "ymf63", "ymf64", "ymf65", "ymf66",
        "ymf67", "ymf68", "ymf76", "ymf78",
        "ymf79", "ymf80", "ymf83", "ymf84"

    ]

}

gene2class = {

    gene: cls

    for cls, genes in lgnames.items()

    for gene in genes

}

group_order = [
    "ETC",
    "RP",
    "YMF"
]


# ============================================================
# PANEL B: COLORS AND LEGEND LABELS
# ============================================================

cols = {

    "ETC": "orange",

    "RP": "green",

    "YMF": "steelblue"

}

legend_labels = {

    "ETC": "Electron transport chain",

    "RP": "Ribosomal proteins",

    "YMF": "Ciliate-specific"

}


# ============================================================
# PANEL B: READ REVISED PNPS FILE
# ============================================================

pnps = pd.read_csv(
    FIN_PNPS
)

pnps["Gene"] = (
    pnps["Gene"]
    .astype(str)
    .str.strip()
)

pnps["pN_over_pS"] = pd.to_numeric(
    pnps["pN_over_pS"],
    errors="coerce"
)

pnps = pnps.replace(
    [np.inf, -np.inf],
    np.nan
)

pnps = pnps.dropna(
    subset=["Gene", "pN_over_pS"]
)

pnps = pnps[
    pnps["pN_over_pS"] > 0
].copy()


# ============================================================
# PANEL B: MEDIAN PNPS FOR EACH GENE
# ============================================================

pnps_gene = (

    pnps[["Gene", "pN_over_pS"]]

    .groupby(
        "Gene",
        as_index=False
    )

    .agg(
        pN_over_pS=("pN_over_pS", "median")
    )

)


# ============================================================
# PANEL B: READ DNDS FILE
# ============================================================

dnds = pd.read_csv(
    FIN_DNDS
)

dnds = dnds.rename(
    columns={"gene": "Gene"}
)


# ============================================================
# PANEL B: IDENTIFY M8 OMEGA COLUMN
# ============================================================

if "omega_mean" in dnds.columns:

    omega_col = "omega_mean"

elif "omega_p_over_p_plus_q" in dnds.columns:

    omega_col = "omega_p_over_p_plus_q"

else:

    raise ValueError(

        "Could not find 'omega_mean' or "
        "'omega_p_over_p_plus_q' in the dN/dS file."

    )

print(f"\nM8 omega column used: {omega_col}")

dnds["Gene"] = (
    dnds["Gene"]
    .astype(str)
    .str.strip()
)

dnds[omega_col] = pd.to_numeric(
    dnds[omega_col],
    errors="coerce"
)

dnds = dnds.replace(
    [np.inf, -np.inf],
    np.nan
)

dnds = dnds.dropna(
    subset=["Gene", omega_col]
)

dnds = dnds[
    dnds[omega_col] > 0
].copy()


# ============================================================
# PANEL B: MEAN M8 OMEGA FOR EACH GENE
# ============================================================

dnds_gene = (

    dnds[["Gene", omega_col]]

    .groupby(
        "Gene",
        as_index=False
    )

    .agg(
        omega_value=(omega_col, "mean")
    )

)


# ============================================================
# PANEL B: MERGE PNPS AND DNDS
# ============================================================

dat = pd.merge(

    pnps_gene,

    dnds_gene,

    on="Gene",

    how="inner"

)

dat["Class"] = dat["Gene"].map(
    gene2class
)

dat = dat.dropna(
    subset=["Class"]
)

if dat.empty:

    raise ValueError(
        "No matched genes after merging pN/pS and dN/dS."
    )


# ============================================================
# PRINT MATCHED GENES
# ============================================================

print("\n" + "=" * 70)

print("PANEL B: MATCHED GENES")

print("=" * 70)

print("Total matched genes:", len(dat))

for cls in group_order:

    n = (dat["Class"] == cls).sum()

    print(f"{cls}: {n} genes")


# ============================================================
# MEDIAN PNPS AND DNDS BY GENE CLASS
# ============================================================

median_summary = (

    dat.groupby("Class")

    .agg(

        Genes=("Gene", "count"),

        Median_pN_pS=("pN_over_pS", "median"),

        Median_dN_dS=("omega_value", "median"),

        Mean_pN_pS=("pN_over_pS", "mean"),

        Mean_dN_dS=("omega_value", "mean")

    )

    .reindex(group_order)

)

median_summary.index.name = "Gene_Class"


# ============================================================
# PRINT GENE CLASS SUMMARY
# ============================================================

print("\n" + "=" * 80)

print("MEDIAN pN/pS AND M8 OMEGA BY GENE CLASS")

print("=" * 80)

print(

    median_summary[

        [
            "Genes",
            "Median_pN_pS",
            "Median_dN_dS"
        ]

    ].to_string(

        float_format=lambda value: f"{value:.6f}"

    )

)

print("=" * 80)


# ============================================================
# SAVE GENE CLASS SUMMARY
# ============================================================

median_summary.to_csv(

    "median_pnps_dnds_by_gene_class_rev.tsv",

    sep="\t",

    float_format="%.10f"

)

dat.to_csv(

    "matched_gene_pnps_dnds_values_rev.tsv",

    sep="\t",

    index=False

)


# ============================================================
# FIGURE SETTINGS
# ============================================================

plt.rcParams.update({

    "font.family": "DejaVu Sans",

    "font.size": 11,

    "pdf.fonttype": 42,

    "ps.fonttype": 42,

    "axes.linewidth": 1.0

})

fig = plt.figure(
    figsize=(17.5, 7.2)
)

outer = GridSpec(

    1,

    2,

    figure=fig,

    width_ratios=[1.0, 1.55],

    wspace=0.22

)


# ============================================================
# PANEL A: SPECIES-LEVEL SCATTER
# ============================================================

ax1 = fig.add_subplot(
    outer[0, 0]
)


# ============================================================
# PANEL A: FULL MINIMUM-MAXIMUM RIBBON
# ============================================================

ax1.fill_between(

    x_line,

    y_lower,

    y_upper,

    color="#BDBDBD",

    alpha=0.45,

    linewidth=0,

    label="_nolegend_",

    zorder=1

)


# ============================================================
# PANEL A: MEAN REGRESSION LINE
# ============================================================

ax1.plot(

    x_line,

    y_line,

    linestyle="--",

    color="black",

    linewidth=1.25,

    label="_nolegend_",

    zorder=2

)


# ============================================================
# PANEL A: SPECIES MEAN POINTS
# NO INDIVIDUAL ERROR BARS
# ============================================================

for _, row in species_df.iterrows():

    species = row["Species"]

    ax1.scatter(

        row["Mean_pS"],

        row["Mean_pN_pS"],

        s=80,

        marker=get_marker(species),

        color=SPECIES_COLORS[species],

        edgecolor="black",

        linewidth=0.7,

        zorder=3

    )


# ============================================================
# PANEL A: LOGARITHMIC AXES
# ============================================================

ax1.set_xscale(
    "log",
    base=10
)

ax1.set_yscale(
    "log",
    base=10
)

ax1.set_xlim(
    X_MIN,
    X_MAX
)

ax1.set_ylim(
    Y_MIN,
    Y_MAX
)


# ============================================================
# PANEL A: X-AXIS DECIMAL TICKS
# ============================================================

x_ticks = [

    0.0005,
    0.001,
    0.002,
    0.005,
    0.01,
    0.02,
    0.05,
    0.1,
    0.2

]

x_ticks = [

    v for v in x_ticks

    if X_MIN <= v <= X_MAX

]

ax1.xaxis.set_major_locator(
    FixedLocator(x_ticks)
)

ax1.xaxis.set_major_formatter(

    FuncFormatter(
        lambda value, pos: f"{value:g}"
    )

)

ax1.xaxis.set_minor_formatter(
    NullFormatter()
)

ax1.xaxis.get_offset_text().set_visible(False)


# ============================================================
# PANEL A: AXIS LABELS
# ============================================================

ax1.set_xlabel(
    r"$\pi_S$",
    fontsize=24
)

ax1.set_ylabel(
    r"$\pi_N/\pi_S$",
    fontsize=24
)


# ============================================================
# PANEL A: Y-AXIS DECIMAL TICKS
# ============================================================

y_ticks = [

    0.02,
    0.05,
    0.1,
    0.2,
    0.3,
    0.4,
    0.5,
    0.6,
    1.0

]

y_ticks = [

    v for v in y_ticks

    if Y_MIN <= v <= Y_MAX

]

ax1.yaxis.set_major_locator(
    FixedLocator(y_ticks)
)

ax1.yaxis.set_major_formatter(

    FuncFormatter(
        lambda value, pos: f"{value:g}"
    )

)

ax1.yaxis.set_minor_formatter(
    NullFormatter()
)

ax1.tick_params(

    axis="both",

    which="both",

    labelsize=12,

    direction="out"

)


# ============================================================
# PANEL A: PEARSON CORRELATION ANNOTATION
# MEAN +/- STANDARD DEVIATION ONLY
# ============================================================

stats_text = (

    f"Pearson $r$ = {mean_r:.3f}"

    f" $\\pm$ {sd_r:.3f}"

)

ax1.text(

    0.03,

    0.04,

    stats_text,

    transform=ax1.transAxes,

    ha="left",

    va="bottom",

    fontsize=14,

    bbox=dict(

        boxstyle="square,pad=0.35",

        facecolor="white",

        edgecolor="black",

        linewidth=0.8,

        alpha=0.96

    ),

    zorder=5

)


# ============================================================
# PANEL A: SPECIES LEGEND
# ============================================================

species_handles = [

    Line2D(

        [0], [0],

        linestyle="None",

        marker=get_marker(species),

        markersize=6.5,

        markerfacecolor=SPECIES_COLORS[species],

        markeredgecolor="black",

        markeredgewidth=0.65,

        label=italic_species_label(species)

    )

    for species in species_df["Species"]

]

legend_a = ax1.legend(

    handles=species_handles,

    loc="upper right",

    fontsize=10,

    ncol=1,

    frameon=True,

    fancybox=False,

    framealpha=0.95,

    facecolor="white",

    edgecolor="black",

    labelspacing=0.30,

    borderpad=0.6,

    handletextpad=0.35

)

legend_a.get_frame().set_linewidth(0.8)


# ============================================================
# PANEL B: SUBPLOT LAYOUT
# ============================================================

right = outer[0, 1].subgridspec(

    4,

    4,

    hspace=0.05,

    wspace=0.06

)

ax_top = fig.add_subplot(
    right[0, 0:3]
)

ax_scatter = fig.add_subplot(
    right[1:4, 0:3],
    sharex=ax_top
)

ax_right = fig.add_subplot(
    right[1:4, 3],
    sharey=ax_scatter
)


# ============================================================
# PANEL B: GENE-LEVEL SCATTER
# ============================================================

for cls in group_order:

    sub = dat[
        dat["Class"] == cls
    ]

    if sub.empty:
        continue

    ax_scatter.scatter(

        sub["omega_value"],

        sub["pN_over_pS"],

        color=cols[cls],

        label=legend_labels[cls],

        alpha=0.85,

        s=65,

        edgecolors="none",

        zorder=3

    )


# ============================================================
# PANEL B: TOP BOXPLOTS (M8 OMEGA)
# ============================================================

data_top = [

    dat.loc[

        dat["Class"] == group,

        "omega_value"

    ].values

    for group in group_order

]

bp_top = ax_top.boxplot(

    data_top,

    vert=False,

    patch_artist=True,

    showfliers=True

)

for patch, group in zip(
    bp_top["boxes"],
    group_order
):

    patch.set_facecolor(
        cols[group]
    )

    patch.set_alpha(0.7)

for part in [
    "whiskers",
    "caps",
    "medians"
]:

    for obj in bp_top[part]:

        obj.set_color("black")

ax_top.set_yticks([])

ax_top.tick_params(

    axis="x",

    labelbottom=False,

    bottom=False

)


# ============================================================
# PANEL B: RIGHT BOXPLOTS (PNPS)
# ============================================================

data_right = [

    dat.loc[

        dat["Class"] == group,

        "pN_over_pS"

    ].values

    for group in group_order

]

bp_right = ax_right.boxplot(

    data_right,

    vert=True,

    patch_artist=True,

    showfliers=True

)

for patch, group in zip(
    bp_right["boxes"],
    group_order
):

    patch.set_facecolor(
        cols[group]
    )

    patch.set_edgecolor("black")

    patch.set_linewidth(1.0)

for part in [
    "whiskers",
    "caps",
    "medians"
]:

    for obj in bp_right[part]:

        obj.set_color("black")

        obj.set_linewidth(1.0)


# ============================================================
# PANEL B: 1:1 BISECTOR LINE
# ============================================================

x_min, x_max = ax_scatter.get_xlim()

y_min, y_max = ax_scatter.get_ylim()

bisector_min = max(
    x_min,
    y_min
)

bisector_max = min(
    x_max,
    y_max
)

if bisector_min < bisector_max:

    bisector_x = np.linspace(

        bisector_min,

        bisector_max,

        300

    )

    ax_scatter.plot(

        bisector_x,

        bisector_x,

        color="gray",

        linestyle=":",

        linewidth=1.8,

        label="_nolegend_",

        zorder=2

    )

ax_scatter.set_xlim(
    x_min,
    x_max
)

ax_scatter.set_ylim(
    y_min,
    y_max
)


# ============================================================
# PANEL B: AXIS LABELS
# ============================================================

ax_scatter.set_xlabel(

    "dN/dS",

    fontsize=24,

    color="black"

)

ax_scatter.set_ylabel(

    r"$\pi_N/\pi_S$",

    fontsize=24,

    color="black"

)


# ============================================================
# PANEL B: AXIS TICK FORMATTING
# ============================================================

ax_scatter.xaxis.set_major_formatter(

    FuncFormatter(
        lambda value, pos: f"{value:.2f}"
    )

)

ax_scatter.yaxis.set_major_formatter(

    FuncFormatter(
        lambda value, pos: f"{value:.2f}"
    )

)

ax_scatter.tick_params(

    axis="both",

    labelsize=12

)


# ============================================================
# PANEL B: GENE CLASS LEGEND
# ============================================================

ax_scatter.legend(

    loc="upper right",

    fontsize=15,

    frameon=True,

    fancybox=False,

    edgecolor="black",

    framealpha=1.0

)


# ============================================================
# PANEL B: MARGINAL AXIS SETTINGS
# ============================================================

ax_top.set_xlim(
    x_min,
    x_max
)

ax_right.set_ylim(
    y_min,
    y_max
)

ax_right.set_xticks([])

ax_right.tick_params(

    axis="y",

    labelleft=False,

    left=False

)


# ============================================================
# AXIS SPINES
# ============================================================

for ax in [

    ax1,

    ax_top,

    ax_scatter,

    ax_right

]:

    for spine in ax.spines.values():

        spine.set_color("black")

        spine.set_linewidth(1.0)


# ============================================================
# SAVE FIGURES
# ============================================================

fig.subplots_adjust(

    left=0.065,

    right=0.985,

    bottom=0.11,

    top=0.93

)

fig.savefig(

    OUT_PREFIX + ".png",

    dpi=600,

    bbox_inches="tight"

)

fig.savefig(

    OUT_PREFIX + ".pdf",

    bbox_inches="tight"

)

plt.close(fig)


# ============================================================
# PRINT OUTPUT FILES
# ============================================================

print("\nFigures saved:")

print("  " + OUT_PREFIX + ".png")

print("  " + OUT_PREFIX + ".pdf")

print("\nSummary files saved:")

print("  median_pnps_dnds_by_gene_class_rev.tsv")

print("  matched_gene_pnps_dnds_values_rev.tsv")

print("\nAnalysis complete.")