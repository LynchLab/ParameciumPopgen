
#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Patch

# ============================================================
# INPUT
# ============================================================

MODE_FILE = "M8_gene_S_beta_density_modes.tsv"

OUT_PNG = "FINAL_modal_selection_coefficient.png"
OUT_PDF = "FINAL_modal_selection_coefficient.pdf"
OUT_TSV = "FINAL_modal_selection_coefficient_sorted.tsv"


# ============================================================
# STYLE
# ============================================================

mpl.rcParams["hatch.linewidth"] = 1.5

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 16,
    "axes.linewidth": 1.2,
    "pdf.fonttype": 42,
    "ps.fonttype": 42
})


# ============================================================
# GENE CLASSES
# ============================================================

ETC = {
    "atp9", "cob", "cox1", "cox2",
    "nadh1-a", "nadh1-b", "nadh2", "nadh3",
    "nadh4", "nadh4L", "nadh5", "nadh6",
    "nadh7", "nadh9", "nadh10", "yejR"
}

RP = {
    "rpL2", "rpL6", "rpL14", "rpL16", "rpL32",
    "rpS3", "rpS12", "rpS13", "rpS14", "rpS19"
}


def gene_class(gene):

    if gene in ETC:
        return "ETC"

    if gene in RP:
        return "RP"

    if gene.startswith("ymf"):
        return "YMF"

    return "Other"


# ============================================================
# COLORS AND LABELS
# OTHER REMOVED
# ============================================================

cols = {
    "ETC": "orange",
    "RP": "green",
    "YMF": "steelblue"
}

labels = {
    "ETC": "Electron transport chain",
    "RP": "Ribosomal proteins",
    "YMF": "Ciliate-specific"
}

order = ["ETC", "RP", "YMF"]


# ============================================================
# LOAD M8 MODAL S VALUES
# ============================================================

df = pd.read_csv(
    MODE_FILE,
    sep="\t"
)

required = {"Gene", "S_mode"}

missing = required - set(df.columns)

if missing:
    raise ValueError(
        f"Missing columns in M8 file: {sorted(missing)}"
    )

df["Gene"] = df["Gene"].astype(str).str.strip()

df["S_mode"] = pd.to_numeric(
    df["S_mode"],
    errors="coerce"
)

df = df.dropna(
    subset=["Gene", "S_mode"]
).copy()

if df["Gene"].duplicated().any():
    raise ValueError(
        "Duplicate gene names found."
    )


# ============================================================
# ASSIGN GENE CLASSES
# ============================================================

df["Class"] = df["Gene"].apply(gene_class)


# ============================================================
# REMOVE OTHER GENES
#
# Keep only ETC, RP and YMF.
# Excludes orfL, orfY, orfZ and other unclassified genes.
# ============================================================

df = df[
    df["Class"].isin(["ETC", "RP", "YMF"])
].copy()


# ============================================================
# SET CLASS ORDER
# ============================================================

df["Class"] = pd.Categorical(
    df["Class"],
    categories=order,
    ordered=True
)


# ============================================================
# SORT GENES WITHIN FUNCTIONAL CLASSES
#
# Most negative to least negative:
# -7, -6, -5, -4, -3
#
# Larger absolute magnitude indicates stronger
# inferred purifying selection.
# ============================================================

df = df.sort_values(
    ["Class", "S_mode"],
    ascending=[True, True]
).reset_index(drop=True)


# ============================================================
# SAVE SORTED MODAL S VALUES
# ============================================================

df.to_csv(
    OUT_TSV,
    sep="\t",
    index=False
)


# ============================================================
# PRINT GENE-WISE MODAL S VALUES
# ============================================================

print("\n" + "=" * 70)
print("M8 MODAL SCALED SELECTION COEFFICIENTS")
print("=" * 70)

for cls in order:

    sub = df[
        df["Class"] == cls
    ]

    if sub.empty:
        continue

    print(f"\n{labels[cls]}")
    print("-" * 45)

    print(
        sub[["Gene", "S_mode"]].to_string(
            index=False,
            float_format=lambda value: f"{value:.3f}"
        )
    )

    print(
        f"Median modal S = {sub['S_mode'].median():.3f}"
    )

print("\nTotal genes plotted:", len(df))


# ============================================================
# PANEL A: X POSITIONS AND BAR COLORS
# ============================================================

x_positions = np.arange(
    len(df)
)

bar_colors = [
    cols[str(cls)]
    for cls in df["Class"]
]


# ============================================================
# PANELS B AND C: DATA
# ============================================================

categories = [
    "ETC",
    "LSU",
    "SSU"
]


# ============================================================
# pN/pS MEDIANS
# ============================================================

mito_pnps = [
    0.0605,
    0.0357,
    0.0766
]

nuc_pnps = [
    0.0666,
    0.0709,
    0.0596
]


# ============================================================
# pN/pS ERROR BARS
# ============================================================

mito_pnps_err_low = [
    0.0138,
    0.0131,
    0.0047
]

mito_pnps_err_high = [
    0.0321,
    0.0044,
    0.0209
]

nuc_pnps_err_low = [
    0.0259,
    0.0216,
    0.0143
]

nuc_pnps_err_high = [
    0.0286,
    0.0210,
    0.0263
]


# ============================================================
# dN/dS MEDIANS
# ============================================================

mito_dnds = [
    0.0335,
    0.0294,
    0.0654
]

nuc_dnds = [
    0.0355,
    0.0300,
    0.0339
]


# ============================================================
# dN/dS ERROR BARS
# ============================================================

mito_dnds_err_low = [
    0.0177,
    0.0002,
    0.0330
]

mito_dnds_err_high = [
    0.0113,
    0.0121,
    0.0073
]

nuc_dnds_err_low = [
    0.0155,
    0.0052,
    0.0110
]

nuc_dnds_err_high = [
    0.0106,
    0.0074,
    0.0119
]


# ============================================================
# CATEGORY COLORS FOR PANELS B AND C
# ============================================================

cat_colors = {
    "ETC": "orange",
    "LSU": "#4caf50",
    "SSU": "#8bc34a"
}

x = np.arange(
    len(categories)
)

width = 0.34

error_kw = dict(
    ecolor="black",
    elinewidth=1.5,
    capsize=5,
    capthick=1.5
)


# ============================================================
# FIGURE
# ============================================================

fig, axes = plt.subplots(
    1,
    3,
    figsize=(22, 7.5),
    gridspec_kw={
        "width_ratios": [2.5, 1.2, 1.2]
    }
)


# ============================================================
# PANEL A: MODAL SCALED SELECTION COEFFICIENT
# ============================================================

ax = axes[0]

ax.bar(
    x_positions,
    df["S_mode"],
    color=bar_colors,
    edgecolor="black",
    linewidth=0.8,
    width=0.8
)


# ============================================================
# NEGATIVE SELECTION COEFFICIENTS EXTEND UPWARD
#
# The original negative S values are preserved.
# Only the visual direction of the Y-axis is inverted.
# ============================================================

ymin = min(
    -7.5,
    df["S_mode"].min() - 0.3
)

ax.set_ylim(
    0,
    ymin
)

yticks = np.arange(
    0,
    np.floor(ymin) - 1,
    -1
)

ax.set_yticks(
    yticks
)

ax.axhline(
    0,
    linestyle="--",
    color="black",
    linewidth=1
)


# ============================================================
# PANEL A: AXIS LABELS
# ============================================================

ax.set_ylabel(
    "Modal scaled selection coefficient\n"
    r"of deleterious mutations ($\hat{S}$)",
    fontsize=19,
    color="black",
    multialignment="center",
    labelpad=15
)

ax.set_xlabel(
    "Genes",
    fontsize=21,
    color="black"
)

ax.set_xticks(
    x_positions
)

ax.set_xticklabels(
    df["Gene"],
    rotation=90,
    ha="center",
    fontsize=12
)

ax.tick_params(
    axis="y",
    labelsize=14,
    width=1.2
)


# ============================================================
# PANEL A: AXIS SPINES
# ============================================================

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.spines["left"].set_linewidth(1.2)
ax.spines["bottom"].set_linewidth(1.2)


# ============================================================
# PANEL A: LEGEND
# ONLY ETC, RP, YMF
# ============================================================

legend_patches = [
    Patch(
        facecolor=cols[cls],
        edgecolor="black",
        label=labels[cls]
    )
    for cls in order
    if (df["Class"] == cls).any()
]

ax.legend(
    handles=legend_patches,
    loc="upper right",
    frameon=True,
    fancybox=False,
    edgecolor="black",
    fontsize=15,
    borderpad=0.4,
    labelspacing=0.3,
    handlelength=1.1
)


# ============================================================
# PANEL B: pN/pS WITH ERROR BARS
# ============================================================

ax = axes[1]

for i, cat in enumerate(categories):

    # Nuclear
    ax.bar(
        x[i] - width / 2,
        nuc_pnps[i],
        width,
        yerr=np.array([
            [nuc_pnps_err_low[i]],
            [nuc_pnps_err_high[i]]
        ]),
        error_kw=error_kw,
        color=cat_colors[cat],
        edgecolor="black",
        linewidth=1.8,
        hatch="///"
    )

    # Mitochondrial
    ax.bar(
        x[i] + width / 2,
        mito_pnps[i],
        width,
        yerr=np.array([
            [mito_pnps_err_low[i]],
            [mito_pnps_err_high[i]]
        ]),
        error_kw=error_kw,
        color=cat_colors[cat],
        edgecolor="black",
        linewidth=1.8
    )


# ============================================================
# PANEL B: AXIS LABELS
# ============================================================

ax.set_xticks(
    x
)

ax.set_xticklabels(
    ["ETC", "Ribo-LSU", "Ribo-SSU"],
    fontsize=15
)

ax.set_ylabel(
    r"Median $\pi_N/\pi_S$",
    fontsize=21,
    color="black"
)

ax.set_ylim(
    0,
    0.17
)

ax.tick_params(
    axis="y",
    labelsize=14
)

for spine in ax.spines.values():
    spine.set_linewidth(1.2)


# ============================================================
# PANEL B: LEGEND
# ============================================================

legend_elements = [
    Patch(
        facecolor="white",
        edgecolor="black",
        hatch="///",
        label="Nuclear"
    ),
    Patch(
        facecolor="white",
        edgecolor="black",
        label="Mitochondrial"
    )
]

ax.legend(
    handles=legend_elements,
    loc="upper left",
    frameon=True,
    edgecolor="black",
    fontsize=13
)


# ============================================================
# PANEL C: dN/dS WITH ERROR BARS
# ============================================================

ax = axes[2]

for i, cat in enumerate(categories):

    # Nuclear
    ax.bar(
        x[i] - width / 2,
        nuc_dnds[i],
        width,
        yerr=np.array([
            [nuc_dnds_err_low[i]],
            [nuc_dnds_err_high[i]]
        ]),
        error_kw=error_kw,
        color=cat_colors[cat],
        edgecolor="black",
        linewidth=1.8,
        hatch="///"
    )

    # Mitochondrial
    ax.bar(
        x[i] + width / 2,
        mito_dnds[i],
        width,
        yerr=np.array([
            [mito_dnds_err_low[i]],
            [mito_dnds_err_high[i]]
        ]),
        error_kw=error_kw,
        color=cat_colors[cat],
        edgecolor="black",
        linewidth=1.8
    )


# ============================================================
# PANEL C: AXIS LABELS
# ============================================================

ax.set_xticks(
    x
)

ax.set_xticklabels(
    ["ETC", "Ribo-LSU", "Ribo-SSU"],
    fontsize=15
)

ax.set_ylabel(
    "Median dN/dS",
    fontsize=21,
    color="black"
)

ax.set_ylim(
    0,
    0.11
)

ax.tick_params(
    axis="y",
    labelsize=14
)

for spine in ax.spines.values():
    spine.set_linewidth(1.2)


# ============================================================
# PANEL C: LEGEND
# ============================================================

ax.legend(
    handles=legend_elements,
    loc="upper left",
    frameon=True,
    edgecolor="black",
    fontsize=13
)


# ============================================================
# FINAL
# ============================================================

plt.tight_layout()

plt.savefig(
    OUT_PNG,
    dpi=600,
    bbox_inches="tight"
)

plt.savefig(
    OUT_PDF,
    bbox_inches="tight"
)

plt.show()

print("\nSaved files:")
print(OUT_PNG)
print(OUT_PDF)
print(OUT_TSV)

