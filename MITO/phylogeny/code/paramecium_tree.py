
#!/usr/bin/env python3

import argparse
import csv
import math
from collections import Counter
from io import StringIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from Bio import Phylo

# ============================================================
# INPUT TREE
# ============================================================

TREE_CANDIDATES = [
    "trimal_46gene_raxml(2).support",
    "trimal_46gene_raxml.raxml.support",
    "trimal_46gene_raxml.support",
    "trimal_46gene_raxml(1).support",
]

OUTGROUP = "tetrahymena_mt"

# ============================================================
# SPECIES IDENTIFICATION
# ============================================================

TRITOBURSARIA = {
    "Yad1g1N_bursaria",
    "MW_46_bursaria",
    "RL13-_4a_B_bursaria",
    "WC9-1b_bursaria",
    "RL14-_9b_B_bursaria",
    "RL13-_18a_B_bursaria",
    "RL14-15b-B_bursaria",
    "RL15-14b-B_bursaria",
}

OVERRIDES = {
    "multimicronucleatum_M04": "P. fokini",
    "Brazil_P11_primaurelia": "P. octaurelia",
}

NAME_RULES = [
    ("pquin", "P. quindecaurelia"),
    ("pfoki", "P. fokini"),
    ("pmulti", "P. multimicronucleatum"),
    ("pcalkinski", "P. calkinsi"),
    ("psche", "P. schewiakoffi"),
    ("tetrahymena", "Tetrahymena"),
    ("multimicronucleatum", "P. multimicronucleatum"),
    ("bursaria", "P. protobursaria"),
    ("quadecaurelia", "P. quadecaurelia"),
    ("tredecaurelia", "P. tredecaurelia"),
    ("dodecaurelia", "P. dodecaurelia"),
    ("decaurelia", "P. decaurelia"),
    ("primaurelia", "P. primaurelia"),
    ("biaurelia", "P. biaurelia"),
    ("triaurelia", "P. triaurelia"),
    ("tetraurelia", "P. tetraurelia"),
    ("pentaurelia", "P. pentaurelia"),
    ("sexaurelia", "P. sexaurelia"),
    ("octaurelia", "P. octaurelia"),
    ("novaurelia", "P. novaurelia"),
    ("sonneborni", "P. sonneborni"),
    ("jenningsi", "P. jenningsi"),
    ("caudatum", "P. caudatum"),
]

# ============================================================
# SPECIES ORDER
# ============================================================

ORDER = [
    "Tetrahymena",
    "P. tritobursaria",
    "P. protobursaria",
    "P. calkinsi",
    "P. multimicronucleatum",
    "P. fokini",
    "P. caudatum",
    "P. sonneborni",
    "P. jenningsi",
    "P. sexaurelia",
    "P. tetraurelia",
    "P. octaurelia",
    "P. dodecaurelia",
    "P. decaurelia",
    "P. triaurelia",
    "P. primaurelia",
    "P. pentaurelia",
    "P. schewiakoffi",
    "P. quadecaurelia",
    "P. tredecaurelia",
    "P. novaurelia",
    "P. quindecaurelia",
    "P. biaurelia",
]

# ============================================================
# EXACT COLORS REQUESTED
# ============================================================

COLORS = {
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
    "P. calkinsi": "#0072B2",
    "P. sonneborni": "#A6761D",
    "P. jenningsi": "#C4B000",
    "P. octaurelia": "#E7298A",
    "P. dodecaurelia": "#8C564B",
    "P. decaurelia": "#7F3C8D",
    "P. pentaurelia": "#17BECF",
    "P. schewiakoffi": "#B2182B",
    "P. quadecaurelia": "#006D2C",
    "P. tredecaurelia": "#B5CF35",
    "P. novaurelia": "#1F77B4",

    # Outgroup
    "Tetrahymena": "#9C7A3C",
}

# ============================================================
# BOOTSTRAP SETTINGS
# ============================================================

ALLOW_MRCA_SUPPORT = {
    "P. primaurelia",
    "P. biaurelia",
}

# Retained from the original script.
# Verify this manually specified value against RAxML.
BOOTSTRAP_OVERRIDES = {
    "P. biaurelia": 94.0,
}

# ============================================================
# NEW ADDITION 1: ADDITIONAL GROUP BOOTSTRAP SUPPORT
# ============================================================

GROUPS_TO_LABEL = {
    "Multi-Fokini": {
        "P. multimicronucleatum",
        "P. fokini",
    },
    "Sexa-Jenningsi-Sonneborni": {
        "P. sexaurelia",
        "P. jenningsi",
        "P. sonneborni",
    },
    "Proto-Trito": {
        "P. protobursaria",
        "P. tritobursaria",
    },
}

# ============================================================
# FIGURE APPEARANCE
# ============================================================

FIGURE_WIDTH = 60
FIGURE_HEIGHT = 55

SPECIES_FONT_LARGE = 40
SPECIES_FONT_SMALL = 22

# Larger bootstrap labels
BOOTSTRAP_FONT = 25

# Larger legend
LEGEND_FONT = 45
LEGEND_TITLE_FONT = 50
LEGEND_MARKER_SIZE = 40

BRANCH_WIDTH = 2.60

TIP_EXTENSION_WIDTH = 0.30
TIP_EXTENSION_ALPHA = 0.12

BAND_WIDTH_FRACTION = 0.700
BAND_GAP_FRACTION = -0.030
OUTER_MARGIN_FRACTION = 0.42
BAND_SEPARATOR_WIDTH = 1.25

# Uniform display scaling
BRANCH_DISPLAY_SCALE = 1.35

# Actual scale bar value must remain 1
SCALE_BAR_VALUE = 1.0

# Larger scale bar appearance
SCALE_BAR_LINEWIDTH = 8
SCALE_BAR_CAP_HEIGHT = 0.010
SCALE_LABEL_FONT = 34

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": [
        "Arial",
        "Helvetica",
        "DejaVu Sans",
    ],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})

# ============================================================
# READ NEWICK TREE
# ============================================================

def read_tree(path):

    raw = Path(path).read_text(
        encoding="utf-8"
    ).strip()

    start = raw.find("(")
    end = raw.rfind(";")

    if start < 0 or end <= start:
        raise ValueError("No complete Newick tree found.")

    newick = raw[start:end + 1]

    if newick.count("(") != newick.count(")"):
        raise ValueError("Unbalanced Newick tree.")

    return Phylo.read(
        StringIO(newick),
        "newick"
    )


# ============================================================
# ASSIGN SPECIES
# ============================================================

def species_of(name):

    if name in OVERRIDES:
        return OVERRIDES[name]

    if name in TRITOBURSARIA:
        return "P. tritobursaria"

    lower = (name or "").lower()

    for term, species in NAME_RULES:
        if term in lower:
            return species

    raise ValueError(
        f"Unclassified tip: {name}"
    )


# ============================================================
# ROTATE SIBLING BRANCHES
# Does not change tree topology
# ============================================================

def orient_for_order(tree, assigned):

    rank = {
        species: i
        for i, species in enumerate(ORDER)
    }

    hist = {}

    for node in tree.find_clades(order="postorder"):

        if node.is_terminal():
            hist[node] = Counter([
                rank[assigned[node]]
            ])
            continue

        hist[node] = sum(
            (hist[child] for child in node.clades),
            Counter()
        )

        if len(node.clades) != 2:
            continue

        left, right = node.clades

        cost_lr = sum(
            ca * cb
            for a, ca in hist[left].items()
            for b, cb in hist[right].items()
            if a > b
        )

        cost_rl = sum(
            ca * cb
            for a, ca in hist[left].items()
            for b, cb in hist[right].items()
            if b > a
        )

        if cost_rl < cost_lr:
            node.clades.reverse()


# ============================================================
# PLACE OUTGROUP NEXT TO TRITOBURSARIA
# ============================================================

def place_outgroup_near_tritobursaria(
    tree,
    assigned
):

    if len(tree.root.clades) < 2:
        return

    def contains_species(clade, species):
        return any(
            assigned.get(tip) == species
            for tip in clade.get_terminals()
        )

    children = list(tree.root.clades)

    out = next(
        (
            c for c in children
            if contains_species(c, "Tetrahymena")
        ),
        None
    )

    trito = next(
        (
            c for c in children
            if contains_species(c, "P. tritobursaria")
        ),
        None
    )

    if (
        out is not None
        and trito is not None
        and out is not trito
    ):
        tree.root.clades = [
            out,
            trito,
            *[
                c for c in children
                if c is not out and c is not trito
            ],
        ]


# ============================================================
# CALCULATE CIRCULAR TREE ANGLES
# ============================================================

def calculate_angles(tree, tips):

    step = 2.0 * np.pi / len(tips)

    tip_index = {
        tip: i
        for i, tip in enumerate(tips)
    }

    theta = {
        tip: (tip_index[tip] + 0.5) * step
        for tip in tips
    }

    indices_below = {}

    for node in tree.find_clades(order="postorder"):

        if node.is_terminal():
            indices_below[node] = [
                tip_index[node]
            ]

        else:
            values = []

            for child in node.clades:
                values.extend(
                    indices_below[child]
                )

            indices_below[node] = values

            theta[node] = (
                (min(values) + max(values) + 1)
                * step / 2.0
            )

    return theta, step


# ============================================================
# CONTIGUOUS SPECIES BLOCKS
# ============================================================

def runs_of(tips, assigned):

    runs = []

    for i, tip in enumerate(tips):

        species = assigned[tip]

        if runs and runs[-1][0] == species:
            runs[-1][2] = i
        else:
            runs.append([species, i, i])

    return runs


# ============================================================
# SPECIES LABEL ROTATION
# ============================================================

def band_label_rotation(angle):

    degree = math.degrees(angle) % 360

    rotation = 90 - degree

    if 90 < degree < 270:
        rotation += 180

    return rotation


# ============================================================
# MAIN
# ============================================================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--tree",
        default=None
    )

    parser.add_argument(
        "--out",
        default="Paramecium_46gene_phylogram"
    )

    args = parser.parse_args()

    source = args.tree or next(
        (
            x for x in TREE_CANDIDATES
            if Path(x).exists()
        ),
        None
    )

    if source is None:
        parser.error("Tree file not found.")

    print("Using:", source)

    tree = read_tree(source)

    # ========================================================
    # REMOVE GIGAS
    # ========================================================

    for tip in list(tree.get_terminals()):

        if "gigas" in (tip.name or "").lower():
            tree.prune(tip)

    # ========================================================
    # ROOT ON TETRAHYMENA
    # ========================================================

    if OUTGROUP not in [
        t.name for t in tree.get_terminals()
    ]:
        raise ValueError(
            f"Outgroup {OUTGROUP} missing."
        )

    tree.root_with_outgroup(OUTGROUP)

    # ========================================================
    # CLASSIFY AND ORIENT TREE
    # ========================================================

    assigned = {
        tip: species_of(tip.name)
        for tip in tree.get_terminals()
    }

    orient_for_order(tree, assigned)

    place_outgroup_near_tritobursaria(
        tree,
        assigned
    )

    tips = tree.get_terminals()

    counts = Counter(
        assigned.values()
    )

    theta, step = calculate_angles(
        tree,
        tips
    )

    runs = runs_of(
        tips,
        assigned
    )

    # ========================================================
    # PARENT MAP
    # ========================================================

    parent = {
        tree.root: None
    }

    for node in tree.find_clades(
        order="preorder"
    ):
        for child in node.clades:
            parent[child] = node

    # ========================================================
    # ACTUAL RAXML BRANCH LENGTHS
    # ========================================================

    raw_depth = tree.depths(
        unit_branch_lengths=False
    )

    radius = {
        node: raw_depth[node] * BRANCH_DISPLAY_SCALE
        for node in tree.find_clades()
    }

    max_tree_radius = max(
        radius[tip] for tip in tips
    )

    if max_tree_radius <= 0:
        raise ValueError(
            "Tree has no positive branch lengths."
        )

    # ========================================================
    # SPECIES BAND POSITIONS
    # ========================================================

    band_gap = (
        max_tree_radius * BAND_GAP_FRACTION
    )

    band_width = (
        max_tree_radius * BAND_WIDTH_FRACTION
    )

    band_inner = (
        max_tree_radius + band_gap
    )

    band_outer = (
        band_inner + band_width
    )

    outer_limit = (
        band_outer
        + max_tree_radius * OUTER_MARGIN_FRACTION
    )

    # ========================================================
    # FIGURE
    # ========================================================

    fig = plt.figure(
        figsize=(
            FIGURE_WIDTH,
            FIGURE_HEIGHT
        ),
        facecolor="white"
    )

    ax = fig.add_axes(
        [
            0.008,
            0.020,
            0.850,
            0.935
        ],
        projection="polar"
    )

    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)

    ax.set_ylim(
        0,
        outer_limit
    )

    ax.set_axis_off()

    # ========================================================
    # DRAW PHYLOGRAM BRANCHES
    # ========================================================

    for node in tree.find_clades(
        order="preorder"
    ):

        if node.is_terminal():
            continue

        children = node.clades

        if not children:
            continue

        angles = [
            theta[child]
            for child in children
        ]

        lo = min(angles)
        hi = max(angles)

        arc = np.linspace(
            lo,
            hi,
            max(
                20,
                int((hi - lo) * 350)
            )
        )

        # Circular connectors
        ax.plot(
            arc,
            np.full(
                len(arc),
                radius[node]
            ),
            color="black",
            linewidth=BRANCH_WIDTH,
            solid_capstyle="round",
            zorder=4
        )

        # Radial branches
        for child in children:

            ax.plot(
                [
                    theta[child],
                    theta[child]
                ],
                [
                    radius[node],
                    radius[child]
                ],
                color="black",
                linewidth=BRANCH_WIDTH,
                solid_capstyle="round",
                zorder=4
            )

    # ========================================================
    # COLORED TERMINAL EXTENSIONS
    # ========================================================

    for tip in tips:

        species = assigned[tip]

        if species == "Tetrahymena":
            continue

        if radius[tip] < band_inner:

            ax.plot(
                [
                    theta[tip],
                    theta[tip]
                ],
                [
                    radius[tip],
                    band_inner
                ],
                color=COLORS[species],
                linewidth=TIP_EXTENSION_WIDTH,
                alpha=TIP_EXTENSION_ALPHA,
                zorder=2
            )

    # ========================================================
    # SPECIES BANDS
    # ========================================================

    for species, first, last in runs:

        if species == "Tetrahymena":
            continue

        n_tips = last - first + 1

        middle = (
            (first + last + 1)
            * step / 2.0
        )

        angular_width = (
            n_tips * step
        )

        ax.bar(
            middle,
            band_width,
            bottom=band_inner,
            width=angular_width,
            align="center",
            color=COLORS[species],
            edgecolor="white",
            linewidth=BAND_SEPARATOR_WIDTH,
            zorder=8
        )

        fs = (
            SPECIES_FONT_LARGE
            if counts[species] > 5
            else SPECIES_FONT_SMALL
        )

        ax.text(
            middle,
            band_inner + band_width * 0.50,
            species,
            fontsize=fs,
            fontstyle="italic",
            fontweight="bold",
            color="black",
            rotation=band_label_rotation(middle),
            rotation_mode="anchor",
            ha="center",
            va="center",
            clip_on=False,
            zorder=15
        )

    # ========================================================
    # TETRAHYMENA OUTGROUP
    # ========================================================

    outtip = next(
        t for t in tips
        if t.name == OUTGROUP
    )

    tet_angle = (
        theta[outtip] + step * 0.20
    )

    ax.bar(
        tet_angle,
        band_width,
        bottom=band_inner,
        width=step * 2.40,
        align="center",
        color=COLORS["Tetrahymena"],
        edgecolor="white",
        linewidth=BAND_SEPARATOR_WIDTH,
        zorder=9
    )

    ax.text(
        tet_angle,
        band_inner + band_width * 0.50,
        "Tetrahymena",
        fontsize=SPECIES_FONT_SMALL,
        fontstyle="italic",
        fontweight="bold",
        color="black",
        rotation=band_label_rotation(tet_angle),
        rotation_mode="anchor",
        ha="center",
        va="center",
        clip_on=False,
        zorder=35
    )

    # ========================================================
    # BOOTSTRAP SUPPORT
    # ========================================================

    bootstrap_rows = []
    placed_bootstraps = []

    def angular_distance(a, b):
        diff = abs(a - b)
        return min(
            diff,
            2.0 * np.pi - diff
        )

    species_order = list(
        dict.fromkeys(
            assigned[tip]
            for tip in tips
            if assigned[tip] != "Tetrahymena"
        )
    )

    for species in species_order:

        species_tips = [
            tip for tip in tips
            if assigned[tip] == species
        ]

        if len(species_tips) < 2:
            continue

        crown = tree.common_ancestor(
            species_tips
        )

        foreign = [
            x for x in crown.get_terminals()
            if assigned[x] != species
        ]

        if not foreign:
            status = "monophyletic"

        elif species in ALLOW_MRCA_SUPPORT:
            status = "MRCA_contains_other_species"

        else:
            status = "not_plotted"

        support = BOOTSTRAP_OVERRIDES.get(
            species,
            crown.confidence
        )

        bootstrap_rows.append([
            species,
            support,
            status,
            ";".join(
                x.name for x in foreign
            )
        ])

        if status == "not_plotted":
            continue

        if support is None:
            continue

        p = parent[crown]

        if p is None:
            continue

        angle = theta[crown]

        r = (
            radius[p] + radius[crown]
        ) / 2.0

        for tries in range(10):

            clash = any(
                angular_distance(
                    angle,
                    old_angle
                ) < 0.11

                and abs(
                    r - old_radius
                ) < max_tree_radius * 0.035

                for old_angle, old_radius
                in placed_bootstraps
            )

            if not clash:
                break

            if tries % 2 == 0:
                r += max_tree_radius * 0.04
            else:
                r -= max_tree_radius * 0.03

        placed_bootstraps.append(
            (angle, r)
        )

        ax.text(
            angle,
            r,
            f"{float(support):g}",
            fontsize=BOOTSTRAP_FONT,
            fontweight="bold",
            color="black",
            ha="center",
            va="center",
            bbox={
                "boxstyle": "round,pad=0.15",
                "facecolor": "white",
                "edgecolor": "none",
                "alpha": 0.96
            },
            zorder=30
        )

    # ========================================================
    # NEW ADDITION 2: GROUP BOOTSTRAP SUPPORT
    # ========================================================

    print("\nGROUP BOOTSTRAPS")

    for group_name, species_set in GROUPS_TO_LABEL.items():

        group_tips = [
            tip for tip in tips
            if assigned[tip] in species_set
        ]

        if not group_tips:
            print(f"WARNING: No tips for {group_name}")
            continue

        crown = tree.common_ancestor(group_tips)

        observed_species = {
            assigned[tip]
            for tip in crown.get_terminals()
        }

        # Only label the shared ancestral node if it contains
        # exactly the requested species grouping.
        if observed_species != species_set:
            print(
                f"WARNING: {group_name} is not "
                f"an exclusive clade: {observed_species}"
            )
            continue

        support = crown.confidence

        if support is None:
            print(f"WARNING: No support for {group_name}")
            continue

        p = parent[crown]

        if p is None:
            continue

        print(f"{group_name}: {support:g}%")

        angle = theta[crown]

        r = (
            radius[p] + radius[crown]
        ) / 2.0

        # Avoid collisions with existing bootstrap labels.
        for tries in range(10):

            clash = any(
                angular_distance(
                    angle,
                    old_angle
                ) < 0.11
                and abs(
                    r - old_radius
                ) < max_tree_radius * 0.035
                for old_angle, old_radius
                in placed_bootstraps
            )

            if not clash:
                break

            if tries % 2 == 0:
                r += max_tree_radius * 0.04
            else:
                r -= max_tree_radius * 0.03

        placed_bootstraps.append((angle, r))

        ax.text(
            angle,
            r,
            f"{float(support):g}",
            fontsize=BOOTSTRAP_FONT,
            fontweight="bold",
            color="black",
            ha="center",
            va="center",
            bbox={
                "boxstyle": "round,pad=0.15",
                "facecolor": "white",
                "edgecolor": "none",
                "alpha": 0.96
            },
            zorder=30
        )

    # ========================================================
    # LARGE SHARED SPECIES LEGEND
    # ========================================================

    legend_species = [
        species
        for species in ORDER
        if counts.get(species, 0) > 0
    ]

    handles = [
        Line2D(
            [0], [0],
            marker="s",
            linestyle="",
            markersize=LEGEND_MARKER_SIZE,
            markerfacecolor=COLORS[species],
            markeredgecolor="none",
            label=species
        )
        for species in legend_species
    ]

    legend = fig.legend(
        handles=handles,
        title="Species",
        loc="upper right",
        bbox_to_anchor=(
            0.97,
            0.93
        ),
        frameon=True,
        fontsize=LEGEND_FONT,
        title_fontsize=LEGEND_TITLE_FONT,
        labelspacing=0.85,
        borderpad=1.0,
        handletextpad=0.75,
        handlelength=1.0
    )

    legend.get_frame().set_facecolor(
        "white"
    )

    legend.get_frame().set_edgecolor(
        "#222222"
    )

    legend.get_frame().set_linewidth(
        1.2
    )

    legend.get_title().set_fontweight(
        "bold"
    )

    for txt in legend.get_texts():
        txt.set_fontstyle("italic")

    # ========================================================
    # LARGER SCALE BAR
    # 1 AMINO-ACID SUBSTITUTION/SITE
    # ========================================================

    fig.canvas.draw()

    unit_length = (
        SCALE_BAR_VALUE * BRANCH_DISPLAY_SCALE
    )

    # Convert a radial distance to display coordinates.
    # The horizontal bar is given the same physical length.
    p0 = ax.transData.transform(
        (0.0, 0.0)
    )

    p1 = ax.transData.transform(
        (0.0, unit_length)
    )

    bar_frac_x = (
        abs(p1[1] - p0[1])
        / fig.bbox.width
    )

    bar_start_x = 0.09
    bar_end_x = bar_start_x + bar_frac_x
    bar_y = 0.075

    if bar_end_x > 0.83:
        print(
            "WARNING: Calibrated 1-substitution scale "
            "bar may extend beyond the tree panel."
        )

    # Horizontal bar
    fig.add_artist(
        Line2D(
            [
                bar_start_x,
                bar_end_x
            ],
            [
                bar_y,
                bar_y
            ],
            color="black",
            linewidth=SCALE_BAR_LINEWIDTH,
            transform=fig.transFigure,
            clip_on=False
        )
    )

    # End caps
    for x in (
        bar_start_x,
        bar_end_x
    ):

        fig.add_artist(
            Line2D(
                [
                    x,
                    x
                ],
                [
                    bar_y - SCALE_BAR_CAP_HEIGHT,
                    bar_y + SCALE_BAR_CAP_HEIGHT
                ],
                color="black",
                linewidth=SCALE_BAR_LINEWIDTH,
                transform=fig.transFigure,
                clip_on=False
            )
        )

    fig.text(
        (
            bar_start_x + bar_end_x
        ) / 2.0,
        bar_y - 0.025,
        "1 amino-acid substitution/site",
        ha="center",
        va="top",
        fontsize=SCALE_LABEL_FONT,
        fontweight="bold"
    )

    # ========================================================
    # SAVE TREE
    # ========================================================

    prefix = (
        f"{args.out}_with_branch_lengths"
    )

    # ========================================================
    # SAVE TREE — MEMORY-SAFE OUTPUT
    # ========================================================

    prefix = (
        f"{args.out}_with_branch_lengths"
    )

    for extension in ("pdf", "svg", "png"):

        fig.savefig(
            f"{prefix}.{extension}",
            dpi=75 if extension == "png" else 400,
            bbox_inches="tight",
            pad_inches=0.15
        )

        print(f"Saved: {prefix}.{extension}")
    plt.close(fig)

    # ========================================================
    # BOOTSTRAP SUMMARY CSV
    # ========================================================

    with open(
        f"{args.out}_bootstrap_summary.csv",
        "w",
        newline=""
    ) as fh:

        writer = csv.writer(fh)

        writer.writerow([
            "species",
            "bootstrap",
            "status",
            "foreign_tips_inside_MRCA"
        ])

        writer.writerows(
            bootstrap_rows
        )

    print("Saved:", prefix)
    print("Tree with branch lengths, bootstrap values,")
    print("large italic legend, and calibrated scale bar.")


if __name__ == "__main__":
    main()
