#!/usr/bin/env python3

from pathlib import Path
import sys

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt

from scipy.stats import linregress

from matplotlib.ticker import (
    FixedLocator,
    FuncFormatter,
    NullFormatter
)


# ============================================================
# CONFIGURATION
# ============================================================

BASE_DIR = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/"
    "grouping_pnps_ps/revised_group/"
    "iteration_correlations_new_pnps_rev"
)

INPUT_FILE = Path(
    sys.argv[1]
    if len(sys.argv) > 1
    else BASE_DIR / "per_iteration_per_species.tsv"
)

N_SPLITS = 50

OUT_DIR = INPUT_FILE.resolve().parent

OUT_PREFIX = (
    OUT_DIR /
    f"Figure_4A_Pearson_MinMax_{N_SPLITS}_Revised"
)

SIGNIFICANCE_THRESHOLD = 0.05

X_MIN = 0.003

X_MAX = 0.3


# ============================================================
# SPECIES COLORS
# ============================================================

COLORS = {

    "P. biaurelia": "#E69F00",

    "P. protobursaria": "#009E73",

    "P. caudatum Clade A": "#D62728",

    "P. caudatum Clade B": "#D62728",

    "P. fokini": "#008C95",

    "P. multimicronucleatum": "#8C6D31",

    "P. quindecaurelia": "#00A6D6",

    "P. quadecaurelia": "#999999",

    "P. primaurelia Clade A": "#65A30D",

    "P. primaurelia Clade B": "#65A30D",

    "P. sexaurelia": "#7B3294",

    "P. tetraurelia": "#332288",

    "P. triaurelia": "#0072F0",

    "P. tritobursaria": "#F781BF"

}

SPECIES_ORDER = list(COLORS.keys())


# ============================================================
# SPECIES NAME MAPPING
# ============================================================

NAME_MAP = {

    "biau": "P. biaurelia",
    "biaurelia": "P. biaurelia",

    "burs": "P. protobursaria",
    "bursaria": "P. protobursaria",
    "protobursaria": "P. protobursaria",

    "caud_a": "P. caudatum Clade A",
    "caud_b": "P. caudatum Clade B",
    "caudatum_clade_a": "P. caudatum Clade A",
    "caudatum_clade_b": "P. caudatum Clade B",

    "foki": "P. fokini",
    "pfoki": "P. fokini",
    "fokini": "P. fokini",

    "multi": "P. multimicronucleatum",
    "mult": "P. multimicronucleatum",
    "multimicronucleatum": "P. multimicronucleatum",

    "pquin": "P. quindecaurelia",
    "quin": "P. quindecaurelia",
    "quindecaurelia": "P. quindecaurelia",

    "quad": "P. quadecaurelia",
    "quadecaurelia": "P. quadecaurelia",

    "prim_a": "P. primaurelia Clade A",
    "prim_b": "P. primaurelia Clade B",

    "prima_a": "P. primaurelia Clade A",
    "prima_b": "P. primaurelia Clade B",

    "primaurelia_clade_a": "P. primaurelia Clade A",
    "primaurelia_clade_b": "P. primaurelia Clade B",

    "sexa": "P. sexaurelia",
    "sexaurelia": "P. sexaurelia",

    "tetr": "P. tetraurelia",
    "tetraurelia": "P. tetraurelia",

    "tria": "P. triaurelia",
    "triaurelia": "P. triaurelia",

    "tbur": "P. tritobursaria",
    "tribursaria": "P. tritobursaria",
    "tritobursaria": "P. tritobursaria"

}


# ============================================================
# NORMALIZE SPECIES NAMES
# ============================================================

def normalize_species(name):

    name = str(name).strip()

    if name in COLORS:
        return name

    key = name.lower()

    key = key.replace("paramecium ", "")
    key = key.replace("p. ", "")
    key = key.replace(" ", "_")
    key = key.replace("-", "_")

    return NAME_MAP.get(key, name)


# ============================================================
# SPECIES MARKERS
# ============================================================

def get_marker(species):

    if "Clade A" in species:
        return "^"

    if "Clade B" in species:
        return "s"

    return "o"


# ============================================================
# ITALIC SPECIES NAMES
# ============================================================

def italic_species_label(species):

    if " Clade " in species:

        name, clade = species.split(
            " Clade ", 1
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
# OUTPUT FILE HELPER
# ============================================================

def output_file(suffix):

    return Path(
        str(OUT_PREFIX) + suffix
    )


# ============================================================
# LOAD INPUT DATA
# ============================================================

if not INPUT_FILE.exists():

    raise SystemExit(
        f"Input file not found: {INPUT_FILE}"
    )

df = pd.read_csv(
    INPUT_FILE,
    sep="\t"
)

required_columns = [

    "Iteration",

    "Species",

    "Mean_pS",

    "Mean_pN_pS"

]

for col in required_columns:

    if col not in df.columns:

        raise ValueError(
            f"Missing required column: {col}"
        )

print("\nInput file:")
print(INPUT_FILE.resolve())

print("\nExpected iterations:", N_SPLITS)

print("\nOriginal species names:")

print(
    sorted(
        df["Species"].dropna().unique()
    )
)


# ============================================================
# CLEAN AND NORMALIZE DATA
# ============================================================

df = df.copy()

if df["Species"].isna().any():

    raise ValueError(
        "Missing species names detected."
    )

df["Species"] = (
    df["Species"].apply(normalize_species)
)

for col in [

    "Iteration",

    "Mean_pS",

    "Mean_pN_pS"

]:

    df[col] = pd.to_numeric(
        df[col],
        errors="coerce"
    )

df = df.replace(
    [np.inf, -np.inf],
    np.nan
)

print("\nNormalized species names:")

print(
    sorted(df["Species"].unique())
)


# ============================================================
# CHECK SPECIES NAME MAPPING
# ============================================================

unknown_species = (

    set(df["Species"].unique())

    -

    set(COLORS)

)

if unknown_species:

    print("\nUnrecognized species names:")

    for species in sorted(unknown_species):

        print(species)

    raise ValueError(
        "Update NAME_MAP and COLORS."
    )


# ============================================================
# CHECK ALL 50 ITERATIONS
# ============================================================

if df["Iteration"].isna().any():

    raise ValueError(
        "Invalid or missing iteration numbers."
    )

expected_iterations = set(
    range(1, N_SPLITS + 1)
)

observed_iterations = set(
    df["Iteration"].unique()
)

if observed_iterations != expected_iterations:

    missing_iterations = (

        expected_iterations
        -
        observed_iterations

    )

    extra_iterations = (

        observed_iterations
        -
        expected_iterations

    )

    print("\nMissing iterations:")
    print(sorted(missing_iterations))

    print("\nUnexpected iterations:")
    print(sorted(extra_iterations))

    raise ValueError(
        f"Expected exactly {N_SPLITS} iterations."
    )

df["Iteration"] = (
    df["Iteration"].astype(int)
)

iterations = sorted(
    df["Iteration"].unique()
)


# ============================================================
# CHECK DUPLICATE SPECIES / ITERATION COMBINATIONS
# ============================================================

duplicates = df.duplicated(

    subset=["Iteration", "Species"],

    keep=False

)

if duplicates.any():

    print(
        df.loc[duplicates].to_string(index=False)
    )

    raise ValueError(
        "Duplicate species/iteration combinations."
    )


# ============================================================
# REMOVE INVALID OR NON-POSITIVE VALUES
# ============================================================

# Both variables must be positive because
# regressions use log10-transformed values.

all_input_species = set(
    df["Species"].unique()
)

valid_mask = (

    df["Mean_pS"].notna()

    & df["Mean_pN_pS"].notna()

    & (df["Mean_pS"] > 0)

    & (df["Mean_pN_pS"] > 0)

)

invalid_rows = df.loc[
    ~valid_mask
].copy()

if not invalid_rows.empty:

    invalid_rows.to_csv(

        output_file("_invalid_rows.tsv"),

        sep="\t",

        index=False

    )

    print("\nInvalid rows by species:")

    print(

        invalid_rows.groupby("Species")

        .size()

        .to_string()

    )

df = df.loc[
    valid_mask
].copy()


# ============================================================
# KEEP COMMON SPECIES ACROSS ALL 50 ITERATIONS
# ============================================================

species_counts = (

    df.groupby("Species")["Iteration"]

    .nunique()

)

common_species = set(

    species_counts[

        species_counts == N_SPLITS

    ].index

)

excluded_species = (

    all_input_species

    -

    common_species

)

print(

    f"\nSpecies included in all "
    f"{N_SPLITS} iterations:"

)

for species in SPECIES_ORDER:

    if species in common_species:

        print(species)

print("\nExcluded species:")

if excluded_species:

    for species in sorted(excluded_species):

        print(species)

else:

    print("None")

df = df[

    df["Species"].isin(common_species)

].copy()

if len(common_species) < 3:

    raise ValueError(
        "Fewer than three common species available."
    )

print(

    "\nNumber of common species:",

    len(common_species)

)


# ============================================================
# CALCULATE PEARSON CORRELATION AND REGRESSION
# SEPARATELY FOR EACH ITERATION
# ============================================================

regression_rows = []

print("\n" + "=" * 75)
print("INDIVIDUAL ITERATION RESULTS")
print("=" * 75)

for iteration in iterations:

    part = df[

        df["Iteration"] == iteration

    ].copy()

    part = part.sort_values("Species")


    # --------------------------------------------------------
    # LOG10 TRANSFORMATION
    # --------------------------------------------------------

    x = np.log10(

        part["Mean_pS"].to_numpy(dtype=float)

    )

    y = np.log10(

        part["Mean_pN_pS"].to_numpy(dtype=float)

    )

    if (

        len(np.unique(x)) < 2

        or

        len(np.unique(y)) < 2

    ):

        raise ValueError(

            f"Insufficient variation in "
            f"iteration {iteration}."

        )


    # --------------------------------------------------------
    # PEARSON CORRELATION AND LINEAR REGRESSION
    # --------------------------------------------------------

    fit = linregress(x, y)

    if not np.all(

        np.isfinite([

            fit.rvalue,

            fit.pvalue,

            fit.slope,

            fit.intercept

        ])

    ):

        raise ValueError(

            f"Invalid regression in "
            f"iteration {iteration}."

        )

    regression_rows.append({

        "Iteration": int(iteration),

        "Pearson_r": fit.rvalue,

        "P_value": fit.pvalue,

        "Slope": fit.slope,

        "Intercept": fit.intercept,

        "R_squared": fit.rvalue ** 2,

        "N_species": len(part),

        "Significant": (

            fit.pvalue < SIGNIFICANCE_THRESHOLD

        ),

        "Significant_negative": (

            fit.pvalue < SIGNIFICANCE_THRESHOLD

            and fit.rvalue < 0

        )

    })

    print(

        f"Iteration {iteration:02d}: "

        f"r = {fit.rvalue:.4f}, "

        f"P = {fit.pvalue:.6g}, "

        f"Slope = {fit.slope:.4f}, "

        f"Intercept = {fit.intercept:.4f}, "

        f"N = {len(part)}"

    )

reg_df = pd.DataFrame(
    regression_rows
)

if len(reg_df) != N_SPLITS:

    raise ValueError(

        f"Expected {N_SPLITS} regressions, "

        f"obtained {len(reg_df)}."

    )


# ============================================================
# PEARSON CORRELATION SUMMARY
# ============================================================

# Direct arithmetic mean across all 50 iterations.
# No Fisher Z-transformation.

mean_r = reg_df["Pearson_r"].mean()

median_r = reg_df["Pearson_r"].median()

sd_r = reg_df["Pearson_r"].std(ddof=1)

min_r = reg_df["Pearson_r"].min()

max_r = reg_df["Pearson_r"].max()

n_negative = int(

    (reg_df["Pearson_r"] < 0).sum()

)

n_positive = int(

    (reg_df["Pearson_r"] > 0).sum()

)


# ============================================================
# P-VALUE SUMMARY
# ============================================================

median_p = reg_df["P_value"].median()

mean_p = reg_df["P_value"].mean()

sd_p = reg_df["P_value"].std(ddof=1)

min_p = reg_df["P_value"].min()

max_p = reg_df["P_value"].max()

n_significant = int(

    reg_df["Significant"].sum()

)

n_significant_negative = int(

    reg_df["Significant_negative"].sum()

)

percent_significant = (

    100 * n_significant / N_SPLITS

)

percent_significant_negative = (

    100 * n_significant_negative / N_SPLITS

)


# ============================================================
# MEAN SLOPE AND INTERCEPT
# ============================================================

mean_slope = reg_df["Slope"].mean()

sd_slope = reg_df["Slope"].std(ddof=1)

min_slope = reg_df["Slope"].min()

max_slope = reg_df["Slope"].max()

mean_intercept = reg_df["Intercept"].mean()

sd_intercept = reg_df["Intercept"].std(ddof=1)

min_intercept = reg_df["Intercept"].min()

max_intercept = reg_df["Intercept"].max()


# ============================================================
# IDENTIFY MINIMUM AND MAXIMUM CORRELATION ITERATIONS
# ============================================================

min_r_iteration = int(

    reg_df.loc[

        reg_df["Pearson_r"].idxmin(),

        "Iteration"

    ]

)

max_r_iteration = int(

    reg_df.loc[

        reg_df["Pearson_r"].idxmax(),

        "Iteration"

    ]

)


# ============================================================
# SAVE INDIVIDUAL REGRESSION RESULTS
# ============================================================

reg_df.to_csv(

    output_file(f"_{N_SPLITS}_regressions.tsv"),

    sep="\t",

    index=False

)


# ============================================================
# PRINT CORRELATION SUMMARY
# ============================================================

print("\n" + "=" * 70)

print(
    f"SUMMARY OF {N_SPLITS} ITERATIONS"
)

print("=" * 70)

print(
    f"Number of iterations    : {len(reg_df)}"
)

print(
    f"Number of species       : {len(common_species)}"
)

print("\nPEARSON CORRELATION")

print(
    f"Mean Pearson r          : {mean_r:.6f}"
)

print(
    f"Median Pearson r        : {median_r:.6f}"
)

print(
    f"SD Pearson r            : {sd_r:.6f}"
)

print(
    f"Minimum Pearson r       : {min_r:.6f}"
)

print(
    f"Maximum Pearson r       : {max_r:.6f}"
)

print(
    f"Minimum r iteration     : {min_r_iteration}"
)

print(
    f"Maximum r iteration     : {max_r_iteration}"
)

print("\nP-VALUE SUMMARY")

print(
    f"Median P-value          : {median_p:.6g}"
)

print(
    f"Mean P-value            : {mean_p:.6g}"
)

print(
    f"SD P-value              : {sd_p:.6g}"
)

print(
    f"Minimum P-value         : {min_p:.6g}"
)

print(
    f"Maximum P-value         : {max_p:.6g}"
)

print(
    f"Negative correlations   : "
    f"{n_negative}/{N_SPLITS}"
)

print(
    f"Positive correlations   : "
    f"{n_positive}/{N_SPLITS}"
)

print(
    f"Significant iterations  : "
    f"{n_significant}/{N_SPLITS}"
)

print(
    f"Significant negative    : "
    f"{n_significant_negative}/{N_SPLITS}"
)

print(
    f"Percentage significant  : "
    f"{percent_significant:.2f}%"
)

print("\nREGRESSION")

print(
    f"Mean slope              : {mean_slope:.6f}"
)

print(
    f"SD slope                : {sd_slope:.6f}"
)

print(
    f"Minimum slope           : {min_slope:.6f}"
)

print(
    f"Maximum slope           : {max_slope:.6f}"
)

print(
    f"Mean intercept          : {mean_intercept:.6f}"
)

print(
    f"SD intercept            : {sd_intercept:.6f}"
)

print(
    f"Minimum intercept       : {min_intercept:.6f}"
)

print(
    f"Maximum intercept       : {max_intercept:.6f}"
)

print("=" * 70)


# ============================================================
# CALCULATE SPECIES MEANS ACROSS 50 ITERATIONS
# ============================================================

# Arithmetic means on the original scale.
# Used for colored species points.

species_means = (

    df.groupby(

        "Species",

        as_index=False

    )

    .agg(

        Mean_pS=("Mean_pS", "mean"),

        SD_pS=("Mean_pS", "std"),

        Min_pS=("Mean_pS", "min"),

        Max_pS=("Mean_pS", "max"),

        Mean_pN_pS=("Mean_pN_pS", "mean"),

        SD_pN_pS=("Mean_pN_pS", "std"),

        Min_pN_pS=("Mean_pN_pS", "min"),

        Max_pN_pS=("Mean_pN_pS", "max"),

        N_iterations=("Iteration", "nunique")

    )

)

species_means["Plot_order"] = (

    species_means["Species"].map({

        species: i

        for i, species in enumerate(
            SPECIES_ORDER
        )

    })

)

species_means = (

    species_means

    .sort_values("Plot_order")

    .drop(columns="Plot_order")

    .reset_index(drop=True)

)

species_means.to_csv(

    output_file("_species_means.tsv"),

    sep="\t",

    index=False

)

print("\n" + "=" * 75)

print(
    f"SPECIES MEANS ACROSS {N_SPLITS} ITERATIONS"
)

print("=" * 75)

print(

    species_means.to_string(index=False)

)


# ============================================================
# DEFINE FULL X-AXIS RANGE
# ============================================================

# Ensure that all species means are included.

X_MIN = min(

    X_MIN,

    species_means["Mean_pS"].min() / 1.1

)

X_MAX = max(

    X_MAX,

    species_means["Mean_pS"].max() * 1.1

)


# ============================================================
# GENERATE X-VALUES ACROSS ENTIRE PLOT
# ============================================================

log_x_line = np.linspace(

    np.log10(X_MIN),

    np.log10(X_MAX),

    1000

)

x_line = 10 ** log_x_line


# ============================================================
# PREDICTIONS FOR ALL 50 REGRESSIONS
# ============================================================

# Individual regression:
#
# log10(y) = slope * log10(x) + intercept

slopes = reg_df[

    "Slope"

].to_numpy(dtype=float)

intercepts = reg_df[

    "Intercept"

].to_numpy(dtype=float)

all_log_predictions = (

    slopes[:, None] * log_x_line[None, :]

    +

    intercepts[:, None]

)

# Back-transform predictions to original scale.

all_predictions = (

    10 ** all_log_predictions

)

if (

    not np.all(np.isfinite(all_predictions))

    or

    np.any(all_predictions <= 0)

):

    raise ValueError(
        "Invalid regression predictions."
    )

print(

    "\nPrediction matrix shape:",

    all_predictions.shape

)

# Expected shape: (50, 1000)


# ============================================================
# MINIMUM AND MAXIMUM REGRESSION RIBBON
# ============================================================

# At each x-position:
#
# Lower ribbon = minimum fitted prediction.
# Upper ribbon = maximum fitted prediction.
#
# This is NOT a confidence interval.

ribbon_lower = np.min(

    all_predictions,

    axis=0

)

ribbon_upper = np.max(

    all_predictions,

    axis=0

)


# ============================================================
# MEAN REGRESSION LINE
# ============================================================

# Arithmetic mean slope and intercept.

mean_line = 10 ** (

    mean_slope * log_x_line

    +

    mean_intercept

)


# ============================================================
# SAVE RIBBON DATA
# ============================================================

ribbon_df = pd.DataFrame({

    "pS": x_line,

    "Minimum_prediction": ribbon_lower,

    "Maximum_prediction": ribbon_upper,

    "Mean_regression": mean_line

})

ribbon_df.to_csv(

    output_file("_ribbon_limits.tsv"),

    sep="\t",

    index=False,

    float_format="%.10f"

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

fig, ax = plt.subplots(

    figsize=(8.0, 5.5)

)


# ============================================================
# FULL MINIMUM-MAXIMUM REGRESSION RIBBON
# ============================================================

ax.fill_between(

    x_line,

    ribbon_lower,

    ribbon_upper,

    color="#BDBDBD",

    alpha=0.45,

    linewidth=0,

    label="_nolegend_",

    zorder=1

)


# ============================================================
# MEAN REGRESSION LINE
# ============================================================

ax.plot(

    x_line,

    mean_line,

    linestyle="--",

    color="black",

    linewidth=1.4,

    label="_nolegend_",

    zorder=2

)


# ============================================================
# COLORED SPECIES MEAN POINTS
# ============================================================

# No individual error bars.

for _, row in species_means.iterrows():

    species = row["Species"]

    ax.scatter(

        row["Mean_pS"],

        row["Mean_pN_pS"],

        s=75,

        marker=get_marker(species),

        color=COLORS[species],

        edgecolor="black",

        linewidth=0.7,

        label=italic_species_label(species),

        zorder=3

    )


# ============================================================
# LOG-LOG AXES
# ============================================================

ax.set_xscale(

    "log",

    base=10

)

ax.set_yscale(

    "log",

    base=10

)

ax.set_xlabel(

    r"$\pi_S$",

    fontsize=14

)

ax.set_ylabel(

    r"$\pi_N/\pi_S$",

    fontsize=14

)


# ============================================================
# AXIS LIMITS
# ENSURE FULL RIBBON IS VISIBLE
# ============================================================

ax.set_xlim(

    X_MIN,

    X_MAX

)

Y_MIN = min(

    0.035,

    species_means["Mean_pN_pS"].min() / 1.1,

    ribbon_lower.min() / 1.1

)

Y_MAX = max(

    0.65,

    species_means["Mean_pN_pS"].max() * 1.1,

    ribbon_upper.max() * 1.1

)

ax.set_ylim(

    Y_MIN,

    Y_MAX

)


# ============================================================
# X-AXIS DECIMAL TICK LABELS
# ============================================================

x_ticks = [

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

ax.xaxis.set_major_locator(

    FixedLocator(x_ticks)

)

ax.xaxis.set_major_formatter(

    FuncFormatter(

        lambda value, pos: f"{value:g}"

    )

)

ax.xaxis.set_minor_formatter(

    NullFormatter()

)


# ============================================================
# Y-AXIS DECIMAL TICK LABELS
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

ax.yaxis.set_major_locator(

    FixedLocator(y_ticks)

)

ax.yaxis.set_major_formatter(

    FuncFormatter(

        lambda value, pos: f"{value:g}"

    )

)

ax.yaxis.set_minor_formatter(

    NullFormatter()

)

ax.tick_params(

    axis="both",

    which="both",

    labelsize=11,

    direction="out"

)


# ============================================================
# PEARSON CORRELATION ANNOTATION
# MEAN +/- SD, MINIMUM, MAXIMUM AND MEDIAN P
# ============================================================

stats_text = (

    f"Pearson $r$ = {mean_r:.3f}"
    f" $\\pm$ {sd_r:.3f}\n"


    f"Median $P$ = {median_p:.4f}"

)

ax.text(

    0.03,

    0.04,

    stats_text,

    transform=ax.transAxes,

    ha="left",

    va="bottom",

    fontsize=10,

    bbox=dict(

        boxstyle="square,pad=0.4",

        facecolor="white",

        edgecolor="black",

        linewidth=0.8,

        alpha=0.95

    ),

    zorder=5

)


# ============================================================
# PANEL LABEL
# ============================================================

ax.text(

    -0.13,

    1.03,

    "A",

    transform=ax.transAxes,

    fontsize=16,

    fontweight="bold",

    va="top"

)


# ============================================================
# LEGEND -- SPECIES ONLY
# ============================================================

legend = ax.legend(

    loc="upper right",

    bbox_to_anchor=(1.0, 1.0),

    fontsize=7.5,

    frameon=True,

    fancybox=False,

    framealpha=0.95,

    facecolor="white",

    edgecolor="black",

    markerscale=0.85,

    handletextpad=0.5,

    labelspacing=0.35,

    borderpad=0.7,

    ncol=1

)

legend.get_frame().set_linewidth(0.8)


# ============================================================
# AXIS SPINES
# ============================================================

for spine in ax.spines.values():

    spine.set_linewidth(1.0)


# ============================================================
# SAVE COMPLETE SUMMARY STATISTICS
# ============================================================

summary = pd.DataFrame([{

    "N_iterations": len(reg_df),

    "N_species": len(common_species),


    # --------------------------------------------------------
    # PEARSON CORRELATION
    # --------------------------------------------------------

    "Mean_Pearson_r":
        mean_r,

    "Median_Pearson_r":
        median_r,

    "SD_Pearson_r":
        sd_r,

    "Minimum_Pearson_r":
        min_r,

    "Maximum_Pearson_r":
        max_r,

    "Minimum_r_iteration":
        min_r_iteration,

    "Maximum_r_iteration":
        max_r_iteration,


    # --------------------------------------------------------
    # P-VALUES
    # --------------------------------------------------------

    "Median_P_value":
        median_p,

    "Mean_P_value":
        mean_p,

    "SD_P_value":
        sd_p,

    "Minimum_P_value":
        min_p,

    "Maximum_P_value":
        max_p,


    # --------------------------------------------------------
    # DIRECTION AND SIGNIFICANCE
    # --------------------------------------------------------

    "Negative_correlations":
        n_negative,

    "Positive_correlations":
        n_positive,

    "Significant_iterations":
        n_significant,

    "Significant_negative_iterations":
        n_significant_negative,

    "Percent_significant":
        percent_significant,

    "Percent_significant_negative":
        percent_significant_negative,


    # --------------------------------------------------------
    # REGRESSION SLOPES
    # --------------------------------------------------------

    "Mean_Slope":
        mean_slope,

    "SD_Slope":
        sd_slope,

    "Minimum_Slope":
        min_slope,

    "Maximum_Slope":
        max_slope,


    # --------------------------------------------------------
    # REGRESSION INTERCEPTS
    # --------------------------------------------------------

    "Mean_Intercept":
        mean_intercept,

    "SD_Intercept":
        sd_intercept,

    "Minimum_Intercept":
        min_intercept,

    "Maximum_Intercept":
        max_intercept,


    # --------------------------------------------------------
    # ANALYSIS METHODOLOGY
    # --------------------------------------------------------

    "Correlation_summary_method":
        "Arithmetic mean Pearson r",

    "P_value_summary_method":
        "Median",

    "Ribbon_method":
        "Minimum-Maximum predictions",

    "Regression_scale":
        "log10-log10",

    "X_min":
        X_MIN,

    "X_max":
        X_MAX,

    "Species_used":

        ";".join(sorted(common_species)),

    "Species_excluded":

        ";".join(sorted(excluded_species))

}])

summary.to_csv(

    output_file("_summary.tsv"),

    sep="\t",

    index=False,

    float_format="%.10f"

)


# ============================================================
# SAVE FIGURES
# ============================================================

plt.tight_layout()

fig.savefig(

    output_file(".png"),

    dpi=600,

    bbox_inches="tight"

)

fig.savefig(

    output_file(".pdf"),

    bbox_inches="tight"

)

plt.close(fig)


# ============================================================
# FINAL SUMMARY
# ============================================================

print("\n" + "=" * 75)

print("FINAL VALUES FOR FIGURE 4A")

print("=" * 75)

print(

    f"Iterations              : {N_SPLITS}"

)

print(

    f"Species/clades          : {len(common_species)}"

)

print(

    f"Mean Pearson r          : {mean_r:.6f}"

)

print(

    f"SD Pearson r            : {sd_r:.6f}"

)

print(

    f"Minimum Pearson r       : {min_r:.6f}"

)

print(

    f"Maximum Pearson r       : {max_r:.6f}"

)

print(

    f"Minimum r iteration     : {min_r_iteration}"

)

print(

    f"Maximum r iteration     : {max_r_iteration}"

)

print(

    f"Median P-value          : {median_p:.6g}"

)

print(

    f"Mean slope              : {mean_slope:.6f}"

)

print(

    f"Mean intercept          : {mean_intercept:.6f}"

)

print(

    f"Significant iterations  : "
    f"{n_significant}/{N_SPLITS}"

)

print("=" * 75)


# ============================================================
# OUTPUT FILES
# ============================================================

print("\nOutput directory:")

print(OUT_DIR)

print("\nSaved files:")

for suffix in [

    ".png",

    ".pdf",

    f"_{N_SPLITS}_regressions.tsv",

    "_species_means.tsv",

    "_ribbon_limits.tsv",

    "_summary.tsv"

]:

    print(

        output_file(suffix).name

    )

print("\nAnalysis complete.")
