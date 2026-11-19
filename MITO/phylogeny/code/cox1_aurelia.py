# # #!/usr/bin/env python3
# #
# # """Two circular COX1 phylogenies using the same RAxML topology.
# #
# # Figure 1: true branch-length phylogram; dotted guides extend to a separate
# #           decorative species ring and are NOT evolutionary branches.
# # Figure 2: equal-tip cladogram (no branch-length scale).
# #
# # Bootstrap: one crown-node value per monophyletic multi-sample group, no
# # threshold or isolate-level support. The pentaurelia_87 isolate is REMOVED.
# # Bootstrap is shown on the tree only, not in the species legend.
# #
# # Source has 179 tips. Seven tips (six missing from the reference PDF and the
# # pentaurelia_87 isolate) are removed, leaving 172. The expected number of
# # tips is calculated automatically from the exclusion set.
# #
# # Usage:
# #     python plot_cox1_aurelia_clean_legend_fixed.py \
# #         --tree cox1_all_aurelia.raxml.support
# # """
# #
# # import argparse
# # import csv
# # import math
# # from collections import Counter
# # from pathlib import Path
# #
# # import matplotlib
# # matplotlib.use("Agg")
# #
# # import matplotlib.pyplot as plt
# # import numpy as np
# #
# # from Bio import Phylo
# # from matplotlib.lines import Line2D
# #
# #
# # # ============================================================
# # # INPUT AND FILTERING
# # # ============================================================
# #
# # TREE_DEFAULT = "cox1_all_aurelia.raxml.support"
# #
# # # Six tips absent from the reference PDF, plus pentaurelia_87.
# # EXCLUDE_TIPS = {
# #     "Pdeca",
# #     "Pnova",
# #     "Ppent",
# #     "Psept",
# #     "Punde",
# #     "novaurelia_TE",
# #     "pentaurelia_87",
# # }
# #
# # OUTGROUP_TIPS = {
# #     "caudatum_C026",
# #     "caudatum_C083",
# # }
# #
# # OVERRIDES = {
# #     "Brazil_P11__primaurelia": "P. octaurelia",
# # }
# #
# #
# # # ============================================================
# # # SPECIES IDENTIFICATION
# # # ============================================================
# #
# # SHORT_NAMES = {
# #     "Psexa": "P. sexaurelia",
# #     "Pjenn": "P. jenningsi",
# #     "Psonn": "P. sonneborni",
# #     "Pquad": "P. quadecaurelia",
# #     "Ptred": "P. tredecaurelia",
# #     "Pprim": "P. primaurelia",
# #     "Ptria": "P. triaurelia",
# #     "Pdode": "P. dodecaurelia",
# #     "Pocta": "P. octaurelia",
# #     "Ptetr": "P. tetraurelia",
# #     "Pquin": "P. quindecaurelia",
# #     "Pbiau": "P. biaurelia",
# # }
# #
# # NAME_RULES = [
# #     ("caudatum", "P. caudatum"),
# #     ("sexaurelia", "P. sexaurelia"),
# #     ("jenningsi", "P. jenningsi"),
# #     ("sonneborni", "P. sonneborni"),
# #     ("quadecaurelia", "P. quadecaurelia"),
# #     ("tredecaurelia", "P. tredecaurelia"),
# #     ("dodecaurelia", "P. dodecaurelia"),
# #     ("decaurelia", "P. decaurelia"),
# #     ("octaurelia", "P. octaurelia"),
# #     ("tetraurelia", "P. tetraurelia"),
# #     ("triaurelia", "P. triaurelia"),
# #     ("primaurelia", "P. primaurelia"),
# #     ("pquin", "P. quindecaurelia"),
# #     ("biaurelia", "P. biaurelia"),
# # ]
# #
# #
# # # ============================================================
# # # CLOCKWISE ORDER
# # # ============================================================
# #
# # ORDER = [
# #     "P. caudatum",
# #     "P. sexaurelia",
# #     "P. jenningsi",
# #     "P. sonneborni",
# #     "P. quadecaurelia",
# #     "P. tredecaurelia",
# #     "P. primaurelia",
# #     "P. triaurelia",
# #     "P. decaurelia",
# #     "P. dodecaurelia",
# #     "P. octaurelia",
# #     "P. tetraurelia",
# #     "P. quindecaurelia",
# #     "P. biaurelia",
# # ]
# #
# #
# # # ============================================================
# # # SPECIES COLORS
# # # ============================================================
# #
# # COLORS = {
# #     "P. caudatum": "#585A5D",
# #     "P. sexaurelia": "#596A77",
# #     "P. jenningsi": "#9E9F21",
# #     "P. sonneborni": "#AAB3B4",
# #     "P. quadecaurelia": "#62B266",
# #     "P. tredecaurelia": "#2F8A6F",
# #     "P. primaurelia": "#15988F",
# #     "P. triaurelia": "#9279BD",
# #     "P. decaurelia": "#8D4E46",
# #     "P. dodecaurelia": "#BA8476",
# #     "P. octaurelia": "#D95BA7",
# #     "P. tetraurelia": "#62AB4D",
# #     "P. quindecaurelia": "#C74083",
# #     "P. biaurelia": "#316DA6",
# # }
# #
# # plt.rcParams.update({
# #     "font.family": "DejaVu Sans",
# #     "pdf.fonttype": 42,
# #     "ps.fonttype": 42,
# #     "svg.fonttype": "none",
# # })
# #
# #
# # # ============================================================
# # # CLASSIFY SPECIES
# # # ============================================================
# #
# # def species_of(name):
# #
# #     if name in OVERRIDES:
# #         return OVERRIDES[name]
# #
# #     if name in SHORT_NAMES:
# #         return SHORT_NAMES[name]
# #
# #     for token, species in NAME_RULES:
# #         if token in name.lower():
# #             return species
# #
# #     raise ValueError(
# #         f"Unclassified tip: {name}"
# #     )
# #
# #
# # # ============================================================
# # # ROTATE TREE WITHOUT CHANGING TOPOLOGY
# # # ============================================================
# #
# # def rotate_for_order(tree, classification):
# #
# #     rank = {
# #         sp: i
# #         for i, sp in enumerate(ORDER)
# #     }
# #
# #     descendant = {}
# #
# #     for node in tree.find_clades(order="postorder"):
# #
# #         if node.is_terminal():
# #
# #             descendant[node] = Counter({
# #                 rank[classification[node]]: 1
# #             })
# #
# #             continue
# #
# #         descendant[node] = sum(
# #             (descendant[c] for c in node.clades),
# #             Counter()
# #         )
# #
# #         if len(node.clades) != 2:
# #
# #             node.clades.sort(
# #                 key=lambda c: min(descendant[c])
# #             )
# #
# #             continue
# #
# #         left, right = node.clades
# #
# #         cost_lr = sum(
# #             na * nb
# #             for a, na in descendant[left].items()
# #             for b, nb in descendant[right].items()
# #             if a > b
# #         )
# #
# #         cost_rl = sum(
# #             na * nb
# #             for a, na in descendant[left].items()
# #             for b, nb in descendant[right].items()
# #             if b > a
# #         )
# #
# #         if cost_rl < cost_lr:
# #             node.clades.reverse()
# #
# #
# # # ============================================================
# # # IDENTIFY CONTIGUOUS SPECIES RUNS
# # # ============================================================
# #
# # def tip_runs(tips, classification):
# #
# #     runs = []
# #
# #     for i, tip in enumerate(tips):
# #
# #         sp = classification[tip]
# #
# #         if runs and runs[-1][0] == sp:
# #             runs[-1][2] = i
# #
# #         else:
# #             runs.append([sp, i, i])
# #
# #     return runs
# #
# #
# # # ============================================================
# # # TOPOLOGY AND SPECIES SUPPORT
# # # ============================================================
# #
# # def topology_and_support(tree, tips, classification):
# #
# #     parents = {
# #         tree.root: None
# #     }
# #
# #     for node in tree.find_clades(order="preorder"):
# #
# #         for child in node.clades:
# #             parents[child] = node
# #
# #     below = {}
# #     height = {}
# #
# #     for node in tree.find_clades(order="postorder"):
# #
# #         if node.is_terminal():
# #
# #             below[node] = {
# #                 classification[node]
# #             }
# #
# #             height[node] = 0
# #
# #         else:
# #
# #             below[node] = set().union(
# #                 *(below[c] for c in node.clades)
# #             )
# #
# #             height[node] = 1 + max(
# #                 height[c]
# #                 for c in node.clades
# #             )
# #
# #     records = []
# #     crowns = {}
# #
# #     for species in ORDER:
# #
# #         subset = [
# #             tip for tip in tips
# #             if classification[tip] == species
# #         ]
# #
# #         if not subset:
# #             continue
# #
# #         if len(subset) == 1:
# #
# #             records.append([
# #                 species, 1, "singleton", "", ""
# #             ])
# #
# #             continue
# #
# #         crown = tree.common_ancestor(subset)
# #
# #         outsiders = sorted(
# #             {
# #                 classification[x]
# #                 for x in crown.get_terminals()
# #             } - {species}
# #         )
# #
# #         if outsiders:
# #
# #             status = "mixed_species_crown"
# #             value = ""
# #             notes = "; ".join(outsiders)
# #
# #         elif crown.confidence is None:
# #
# #             status = "bootstrap_unavailable"
# #             value = ""
# #             notes = ""
# #
# #         else:
# #
# #             support = float(crown.confidence)
# #
# #             if not math.isfinite(support):
# #
# #                 status = "bootstrap_unavailable"
# #                 value = ""
# #                 notes = ""
# #
# #             else:
# #
# #                 status = "monophyletic"
# #                 value = f"{support:g}"
# #                 notes = ""
# #
# #                 crowns[species] = crown
# #
# #         records.append([
# #             species,
# #             len(subset),
# #             status,
# #             value,
# #             notes
# #         ])
# #
# #     return parents, below, height, records, crowns
# #
# #
# # # ============================================================
# # # DRAW CIRCULAR TREE
# # # ============================================================
# #
# # def draw_tree(
# #     tree,
# #     mode,
# #     args,
# #     tips,
# #     classification,
# #     parents,
# #     below,
# #     height,
# #     records,
# #     crowns,
# #     prefix
# # ):
# #
# #     assert mode in ("phylogram", "cladogram")
# #
# #     n = len(tips)
# #
# #     step = 2 * np.pi / n
# #
# #     theta = {
# #         tip: (i + 0.5) * step
# #         for i, tip in enumerate(tips)
# #     }
# #
# #     for node in tree.find_clades(order="postorder"):
# #
# #         if not node.is_terminal():
# #
# #             angles = [
# #                 theta[c]
# #                 for c in node.clades
# #             ]
# #
# #             theta[node] = (
# #                 min(angles) + max(angles)
# #             ) / 2
# #
# #
# #     # ========================================================
# #     # ORIGINAL BRANCH LENGTHS OR EQUAL-TIP CLADOGRAM
# #     # ========================================================
# #
# #     if mode == "phylogram":
# #
# #         # Original RAxML root-to-node distances.
# #         radii = tree.depths(
# #             unit_branch_lengths=False
# #         )
# #
# #         ring = max(
# #             radii[t] for t in tips
# #         ) + 0.035
# #
# #         ring_width = 0.012
# #
# #         label_r = ring + 0.045
# #
# #         limit = label_r + 0.13
# #
# #     else:
# #
# #         # Equal-tip cladogram.
# #         max_h = max(height.values())
# #
# #         radii = {
# #             node: (
# #                 0.16
# #                 + 0.84 * (1 - height[node] / max_h)
# #             )
# #             for node in tree.find_clades()
# #         }
# #
# #         ring = 1.025
# #         ring_width = 0.048
# #         label_r = 1.112
# #         limit = 1.23
# #
# #
# #     # ========================================================
# #     # FIGURE
# #     # ========================================================
# #
# #     fig = plt.figure(
# #         figsize=(args.size * 1.45, args.size),
# #         facecolor="white"
# #     )
# #
# #     ax = fig.add_axes(
# #         [0.018, 0.045, 0.695, 0.91],
# #         projection="polar"
# #     )
# #
# #     ax.set_theta_zero_location("N")
# #
# #     ax.set_theta_direction(-1)
# #
# #     ax.set_ylim(0, limit)
# #
# #     ax.set_axis_off()
# #
# #
# #     # ========================================================
# #     # BRANCH COLORS
# #     # ========================================================
# #
# #     def node_color(node):
# #
# #         if len(below[node]) == 1:
# #
# #             species = next(iter(below[node]))
# #
# #             return COLORS[species]
# #
# #         return "#3D4246"
# #
# #
# #     # ========================================================
# #     # DRAW PHYLOGENETIC BRANCHES
# #     # ========================================================
# #
# #     for node in tree.find_clades(order="preorder"):
# #
# #         if node.is_terminal():
# #             continue
# #
# #         a = min(
# #             theta[c] for c in node.clades
# #         )
# #
# #         b = max(
# #             theta[c] for c in node.clades
# #         )
# #
# #         ang = np.linspace(
# #             a,
# #             b,
# #             max(20, int((b - a) * 300))
# #         )
# #
# #         ax.plot(
# #             ang,
# #             np.full(len(ang), radii[node]),
# #             color=node_color(node),
# #             lw=0.93,
# #             zorder=2
# #         )
# #
# #         for child in node.clades:
# #
# #             ax.plot(
# #                 [theta[child], theta[child]],
# #                 [radii[node], radii[child]],
# #                 color=node_color(child),
# #                 lw=0.93,
# #                 zorder=2
# #             )
# #
# #
# #     # ========================================================
# #     # OUTER SPECIES RING
# #     # ========================================================
# #
# #     for tip in tips:
# #
# #         if mode == "phylogram" and radii[tip] < ring - 0.002:
# #
# #             ax.plot(
# #                 [theta[tip], theta[tip]],
# #                 [radii[tip], ring],
# #                 color="#C9CDD1",
# #                 lw=0.42,
# #                 ls=(0, (1.5, 2.5)),
# #                 zorder=1
# #             )
# #
# #         ax.bar(
# #             theta[tip],
# #             ring_width,
# #             bottom=ring,
# #             width=step * 0.992,
# #             color=COLORS[classification[tip]],
# #             linewidth=0,
# #             zorder=4
# #         )
# #
# #
# #     # ========================================================
# #     # OUTER SPECIES LABELS
# #     # ========================================================
# #
# #     runs = tip_runs(tips, classification)
# #
# #     for sp, i, j in runs:
# #
# #         if sp == "P. caudatum" or j - i + 1 < 10:
# #             continue
# #
# #         mid = (i + j + 1) * step / 2
# #
# #         rot = -math.degrees(mid)
# #
# #         while rot < -90:
# #             rot += 180
# #
# #         while rot > 90:
# #             rot -= 180
# #
# #         ax.text(
# #             mid,
# #             label_r,
# #             sp,
# #             fontsize=20,
# #             fontstyle="italic",
# #             fontweight="semibold",
# #             color=COLORS[sp],
# #             rotation=rot,
# #             rotation_mode="anchor",
# #             ha="center",
# #             va="center",
# #             zorder=6
# #         )
# #
# #
# #     # ========================================================
# #     # CAUDATUM OUTGROUP LABEL
# #     # ========================================================
# #
# #     caud_tip = next(
# #         t for t in tips
# #         if t.name == "caudatum_C026"
# #     )
# #
# #     ax.text(
# #         theta[caud_tip],
# #         label_r + 0.016
# #         if mode == "phylogram"
# #         else 1.162,
# #         "P. caudatum (outgroup)",
# #         fontsize=20,
# #         fontstyle="italic",
# #         fontweight="semibold",
# #         color=COLORS["P. caudatum"],
# #         ha="center",
# #         va="bottom",
# #         zorder=7
# #     )
# #
# #
# #     # ========================================================
# #     # ONE BOOTSTRAP PER SPECIES CROWN
# #     # ========================================================
# #
# #     for sp, crown in crowns.items():
# #
# #         p = parents[crown]
# #
# #         if p is None:
# #             continue
# #
# #         bs = float(crown.confidence)
# #
# #         r = (
# #             radii[p] + radii[crown]
# #         ) / 2
# #
# #         ax.text(
# #             theta[crown],
# #             r,
# #             f"{bs:g}",
# #             fontsize=15,
# #             fontweight="semibold",
# #             color="#111111",
# #             ha="center",
# #             va="center",
# #             zorder=9,
# #             bbox={
# #                 "boxstyle": "round,pad=0.10",
# #                 "facecolor": "white",
# #                 "edgecolor": "none",
# #                 "alpha": 0.94
# #             }
# #         )
# #
# #
# #     # ========================================================
# #     # TITLE
# #     # ========================================================
# #
# #     fig.text(
# #         0.37,
# #         0.968,
# #         "Paramecium COX1 phylogeny",
# #         fontsize=25,
# #         fontweight="bold",
# #         ha="center"
# #     )
# #
# #
# #     # ========================================================
# #     # LEGEND: SPECIES + SAMPLE COUNT ONLY
# #     #
# #     # No BS column.
# #     # No asterisks.
# #     # No P. pentaurelia.
# #     # ========================================================
# #
# #     fig.text(
# #         0.747,
# #         0.920,
# #         "Species",
# #         fontsize=25,
# #         fontweight="bold"
# #     )
# #
# #     y = 0.876
# #     dy = 0.042
# #
# #     for sp in ORDER:
# #
# #         count = sum(
# #             1
# #             for tip in tips
# #             if classification[tip] == sp
# #         )
# #
# #         if not count:
# #             continue
# #
# #         fig.text(
# #             0.747,
# #             y,
# #             "■",
# #             fontsize=20,
# #             color=COLORS[sp],
# #             va="center"
# #         )
# #
# #         fig.text(
# #             0.769,
# #             y,
# #             f"{sp} (n={count})",
# #             fontsize=20,
# #             fontstyle="italic",
# #             va="center",
# #             color="#222222"
# #         )
# #
# #         y -= dy
# #
# #
# #     # ========================================================
# #     # SCALE BAR: PHYLOGRAM ONLY
# #     # ========================================================
# #
# #     if mode == "phylogram":
# #
# #         fig.canvas.draw()
# #
# #         a = ax.transData.transform(
# #             (0.8, 0.1)
# #         )
# #
# #         b = ax.transData.transform(
# #             (0.8, 0.2)
# #         )
# #
# #         one_unit_fraction = (
# #             np.linalg.norm(b - a)
# #             / 0.1
# #             / fig.bbox.width
# #         )
# #
# #         scale = 0.1
# #
# #         x0 = 0.765
# #         y0 = 0.070
# #
# #         x1 = x0 + scale * one_unit_fraction
# #
# #         for X, Y in (
# #             ([x0, x1], [y0, y0]),
# #             ([x0, x0], [y0 - 0.006, y0 + 0.006]),
# #             ([x1, x1], [y0 - 0.006, y0 + 0.006])
# #         ):
# #
# #             fig.add_artist(
# #                 Line2D(
# #                     X,
# #                     Y,
# #                     transform=fig.transFigure,
# #                     lw=1.5,
# #                     color="#333333"
# #                 )
# #             )
# #
# #         fig.text(
# #             (x0 + x1) / 2,
# #             y0 + 0.012,
# #             f"{scale:g}",
# #             fontsize=20,
# #             ha="center",
# #             va="bottom"
# #         )
# #
# #         fig.text(
# #             (x0 + x1) / 2,
# #             y0 - 0.019,
# #             "Amino-acid subs./site",
# #             fontsize=20,
# #             ha="center",
# #             va="top"
# #         )
# #
# #
# #     # ========================================================
# #     # SAVE FIGURE
# #     # ========================================================
# #
# #     output = f"{prefix}_{mode}"
# #
# #     for ext in ("png", "pdf", "svg"):
# #
# #         fig.savefig(
# #             f"{output}.{ext}",
# #             dpi=300,
# #             bbox_inches="tight"
# #         )
# #
# #     plt.close(fig)
# #
# #     print(
# #         f"SAVED {output}.{{png,pdf,svg}}"
# #     )
# #
# #     return output
# #
# #
# # # ============================================================
# # # MAIN
# # # ============================================================
# #
# # def main():
# #
# #     ap = argparse.ArgumentParser(
# #         description=__doc__
# #     )
# #
# #     ap.add_argument(
# #         "--tree",
# #         default=TREE_DEFAULT
# #     )
# #
# #     ap.add_argument(
# #         "--out",
# #         default="COX1_aurelia_clean_legend"
# #     )
# #
# #     ap.add_argument(
# #         "--size",
# #         type=float,
# #         default=15
# #     )
# #
# #     args = ap.parse_args()
# #
# #     tree = Phylo.read(
# #         args.tree,
# #         "newick"
# #     )
# #
# #     original_tips = {
# #         x.name
# #         for x in tree.get_terminals()
# #     }
# #
# #     if len(original_tips) != len(tree.get_terminals()):
# #
# #         raise ValueError(
# #             "Newick contains duplicate sample names."
# #         )
# #
# #     # ========================================================
# #     # VALIDATE EXCLUSIONS AND OUTGROUP
# #     # ========================================================
# #
# #     if not EXCLUDE_TIPS <= original_tips:
# #
# #         raise ValueError(
# #             "Exclusion tips absent from input: "
# #             f"{sorted(EXCLUDE_TIPS - original_tips)}"
# #         )
# #
# #     if not OUTGROUP_TIPS <= original_tips:
# #
# #         raise ValueError(
# #             "Both caudatum outgroup tips are required."
# #         )
# #
# #
# #     # ========================================================
# #     # RECORD ORIGINAL PAIRWISE DISTANCES
# #     # ========================================================
# #
# #     representative = [
# #         "caudatum_C026",
# #         "caudatum_C083",
# #         "Psexa",
# #         "Pquin",
# #         "Pbiau",
# #         "Ptetr",
# #     ]
# #
# #     original_distances = {
# #         (a, b): tree.distance(a, b)
# #         for i, a in enumerate(representative)
# #         for b in representative[i + 1:]
# #     }
# #
# #
# #     # ========================================================
# #     # REMOVE EXCLUDED TIPS
# #     # ========================================================
# #
# #     for tip in list(tree.get_terminals()):
# #
# #         if tip.name in EXCLUDE_TIPS:
# #
# #             tree.prune(tip)
# #
# #
# #     # ========================================================
# #     # AUTOMATIC TIP-COUNT CHECK
# #     #
# #     # No hard-coded 173.
# #     # ========================================================
# #
# #     expected_tips = (
# #         len(original_tips) - len(EXCLUDE_TIPS)
# #     )
# #
# #     actual_tips = len(
# #         tree.get_terminals()
# #     )
# #
# #     print(
# #         f"Original tips: {len(original_tips)}; "
# #         f"excluded: {len(EXCLUDE_TIPS)}; "
# #         f"remaining: {actual_tips}"
# #     )
# #
# #     if actual_tips != expected_tips:
# #
# #         raise RuntimeError(
# #             f"Expected {expected_tips} tips, "
# #             f"found {actual_tips}."
# #         )
# #
# #
# #     # ========================================================
# #     # ROOT USING P. CAUDATUM
# #     # ========================================================
# #
# #     outtips = [
# #         x
# #         for x in tree.get_terminals()
# #         if x.name in OUTGROUP_TIPS
# #     ]
# #
# #     outclade = tree.common_ancestor(outtips)
# #
# #     if {
# #         x.name
# #         for x in outclade.get_terminals()
# #     } != OUTGROUP_TIPS:
# #
# #         raise ValueError(
# #             "The two P. caudatum tips "
# #             "do not form an exclusive clade."
# #         )
# #
# #     original_stem = float(
# #         outclade.branch_length or 0.0
# #     )
# #
# #     if original_stem <= 0:
# #
# #         raise ValueError(
# #             "Caudatum stem branch has no positive length."
# #         )
# #
# #     tree.root_with_outgroup(
# #         outclade,
# #         outgroup_branch_length=original_stem / 2
# #     )
# #
# #     if not math.isclose(
# #         float(outclade.branch_length),
# #         original_stem / 2
# #     ):
# #
# #         raise RuntimeError(
# #             "Outgroup stem length was not retained correctly."
# #         )
# #
# #
# #     # ========================================================
# #     # CHECK PAIRWISE DISTANCES AFTER ROOTING
# #     # ========================================================
# #
# #     for (a, b), old in original_distances.items():
# #
# #         if not math.isclose(
# #             old,
# #             tree.distance(a, b),
# #             abs_tol=1e-9,
# #             rel_tol=1e-9
# #         ):
# #
# #             raise RuntimeError(
# #                 f"Pairwise distance changed: {a}, {b}"
# #             )
# #
# #
# #     # ========================================================
# #     # CLASSIFY AND ROTATE
# #     # ========================================================
# #
# #     classification = {
# #         tip: species_of(tip.name)
# #         for tip in tree.get_terminals()
# #     }
# #
# #     observed = set(
# #         classification.values()
# #     )
# #
# #     if observed != set(ORDER):
# #
# #         raise ValueError(
# #             "Species mismatch: "
# #             f"{observed.symmetric_difference(ORDER)}"
# #         )
# #
# #     rotate_for_order(
# #         tree,
# #         classification
# #     )
# #
# #
# #     # ========================================================
# #     # PLACE CAUDATUM FIRST
# #     # ========================================================
# #
# #     outclade = tree.common_ancestor(outtips)
# #
# #     tree.root.clades.sort(
# #         key=lambda c: 0 if c is outclade else 1
# #     )
# #
# #     tips = tree.get_terminals()
# #
# #     if {
# #         classification[x]
# #         for x in tips[:2]
# #     } != {"P. caudatum"}:
# #
# #         raise RuntimeError(
# #             "Caudatum was not placed first."
# #         )
# #
# #
# #     # ========================================================
# #     # BOOTSTRAP INFORMATION
# #     # ========================================================
# #
# #     (
# #         parents,
# #         below,
# #         height,
# #         records,
# #         crowns
# #     ) = topology_and_support(
# #         tree,
# #         tips,
# #         classification
# #     )
# #
# #     print(
# #         f"Input tips: {len(original_tips)}; "
# #         f"filtered tips: {len(tips)}"
# #     )
# #
# #     print(
# #         "Excluded:",
# #         ", ".join(sorted(EXCLUDE_TIPS))
# #     )
# #
# #     for sp, num, status, bs, other in records:
# #
# #         print(
# #             f"  {sp:25s} "
# #             f"n={num:3d} "
# #             f"BS={bs or '-':>4s} "
# #             f"{status} {other}"
# #         )
# #
# #
# #     # ========================================================
# #     # PRODUCE BOTH CIRCULAR FIGURES
# #     # ========================================================
# #
# #     for mode in ("phylogram", "cladogram"):
# #
# #         draw_tree(
# #             tree,
# #             mode,
# #             args,
# #             tips,
# #             classification,
# #             parents,
# #             below,
# #             height,
# #             records,
# #             crowns,
# #             args.out
# #         )
# #
# #
# #     # ========================================================
# #     # SAVE ROOTED TREE WITH ORIGINAL BRANCH LENGTHS
# #     # ========================================================
# #
# #     Phylo.write(
# #         tree,
# #         f"{args.out}_rooted_original_lengths.treefile",
# #         "newick"
# #     )
# #
# #
# #     # ========================================================
# #     # SAVE SPECIES BOOTSTRAP TABLE
# #     # ========================================================
# #
# #     with open(
# #         f"{args.out}_species_bootstrap.csv",
# #         "w",
# #         newline=""
# #     ) as f:
# #
# #         writer = csv.writer(f)
# #
# #         writer.writerow([
# #             "species",
# #             "n_samples",
# #             "status",
# #             "bootstrap",
# #             "other_descendant_species"
# #         ])
# #
# #         writer.writerows(records)
# #
# #
# # if __name__ == "__main__":
# #     main()
# #
# # ########################rectangular tree ###########################
# #
#
#
# #!/usr/bin/env python3
#
# """
# Circular Paramecium COX1 aurelia phylogeny.
#
# FEATURES
# --------
# 1. Uses original RAxML topology and branch lengths.
# 2. Removes specified excluded samples.
# 3. Roots using the two P. caudatum outgroup samples.
# 4. Keeps all individual sample names.
# 5. Draws one continuous colored band per species.
# 6. Keeps ALL species colors.
# 7. Keeps ALL species in the legend.
# 8. Only prints band labels for:
#        P. biaurelia
#        P. quindecaurelia
#        P. tetraurelia
#        P. primaurelia
#        P. sexaurelia
# 9. Species names inside selected bands are black and bold.
# 10. Shows one bootstrap per species split where available.
# 11. Bootstrap support is recovered from the ORIGINAL
#     unrooted bipartition before rerooting.
# 12. Produces both phylogram and cladogram.
#
# Outputs
# -------
# *_phylogram.png/pdf/svg
# *_cladogram.png/pdf/svg
# *_species_bootstrap.csv
# *_rooted_original_lengths.treefile
# """
#
#
# # ============================================================
# # IMPORTS
# # ============================================================
#
# import argparse
# import csv
# import math
#
# from collections import Counter
#
# import matplotlib
# matplotlib.use("Agg")
#
# import matplotlib.pyplot as plt
#
# import numpy as np
#
# from Bio import Phylo
#
# from matplotlib.patches import Patch
#
#
# # ============================================================
# # INPUT / OUTPUT
# # ============================================================
#
# TREE_DEFAULT = "cox1_all_aurelia.raxml.support"
#
# OUTPUT_DEFAULT = "COX1_aurelia_species_band"
#
#
# # ============================================================
# # EXCLUDED TIPS
# # ============================================================
#
# EXCLUDE_TIPS = {
#
#     "Pdeca",
#
#     "Pnova",
#
#     "Ppent",
#
#     "Psept",
#
#     "Punde",
#
#     "novaurelia_TE",
#
#     "pentaurelia_87",
# }
#
#
# # ============================================================
# # OUTGROUP
# # ============================================================
#
# OUTGROUP_TIPS = {
#
#     "caudatum_C026",
#
#     "caudatum_C083",
# }
#
#
# # ============================================================
# # OVERRIDES
# # ============================================================
#
# OVERRIDES = {
#
#     "Brazil_P11_octaurelia":
#         "P. octaurelia",
# }
#
#
# # ============================================================
# # SHORT NAMES
# # ============================================================
#
# SHORT_NAMES = {
#
#     "Psexa":
#         "P. sexaurelia",
#
#     "Pjenn":
#         "P. jenningsi",
#
#     "Psonn":
#         "P. sonneborni",
#
#     "Pquad":
#         "P. quadecaurelia",
#
#     "Ptred":
#         "P. tredecaurelia",
#
#     "Pprim":
#         "P. primaurelia",
#
#     "Ptria":
#         "P. triaurelia",
#
#     "Pdode":
#         "P. dodecaurelia",
#
#     "Pocta":
#         "P. octaurelia",
#
#     "Ptetr":
#         "P. tetraurelia",
#
#     "Pquin":
#         "P. quindecaurelia",
#
#     "Pbiau":
#         "P. biaurelia",
# }
#
#
# # ============================================================
# # SPECIES NAME RULES
# # ============================================================
#
# NAME_RULES = [
#
#     (
#         "caudatum",
#         "P. caudatum"
#     ),
#
#     (
#         "sexaurelia",
#         "P. sexaurelia"
#     ),
#
#     (
#         "jenningsi",
#         "P. jenningsi"
#     ),
#
#     (
#         "sonneborni",
#         "P. sonneborni"
#     ),
#
#     (
#         "quadecaurelia",
#         "P. quadecaurelia"
#     ),
#
#     (
#         "tredecaurelia",
#         "P. tredecaurelia"
#     ),
#
#     (
#         "dodecaurelia",
#         "P. dodecaurelia"
#     ),
#
#     (
#         "decaurelia",
#         "P. decaurelia"
#     ),
#
#     (
#         "octaurelia",
#         "P. octaurelia"
#     ),
#
#     (
#         "tetraurelia",
#         "P. tetraurelia"
#     ),
#
#     (
#         "triaurelia",
#         "P. triaurelia"
#     ),
#
#     (
#         "primaurelia",
#         "P. primaurelia"
#     ),
#
#     (
#         "pquin",
#         "P. quindecaurelia"
#     ),
#
#     (
#         "biaurelia",
#         "P. biaurelia"
#     ),
# ]
#
#
# # ============================================================
# # CLOCKWISE SPECIES ORDER
# # ============================================================
#
# ORDER = [
#
#     "P. caudatum",
#
#     "P. sexaurelia",
#
#     "P. jenningsi",
#
#     "P. sonneborni",
#
#     "P. quadecaurelia",
#
#     "P. tredecaurelia",
#
#     "P. primaurelia",
#
#     "P. triaurelia",
#
#     "P. decaurelia",
#
#     "P. dodecaurelia",
#
#     "P. octaurelia",
#
#     "P. tetraurelia",
#
#     "P. quindecaurelia",
#
#     "P. biaurelia",
# ]
#
#
# # ============================================================
# # ONLY THESE SPECIES GET A NAME INSIDE THE COLOR BAND
# # ============================================================
#
# SHOW_BAND_LABEL = {
#
#     "P. biaurelia",
#
#     "P. quindecaurelia",
#
#     "P. tetraurelia",
#
#     "P. primaurelia",
#
#     "P. sexaurelia",
#
#     "P. triaurelia",
# }
#
#
# # ============================================================
# # COLORS
# # ============================================================
#
# COLORS = {
#
#     "P. caudatum":
#         "#585A5D",
#
#     "P. sexaurelia":
#         "#596A77",
#
#     "P. jenningsi":
#         "#9E9F21",
#
#     "P. sonneborni":
#         "#AAB3B4",
#
#     "P. quadecaurelia":
#         "#62B266",
#
#     "P. tredecaurelia":
#         "#2F8A6F",
#
#     "P. primaurelia":
#         "#15988F",
#
#     "P. triaurelia":
#         "#9279BD",
#
#     "P. decaurelia":
#         "#8D4E46",
#
#     "P. dodecaurelia":
#         "#BA8476",
#
#     "P. octaurelia":
#         "#D95BA7",
#
#     "P. tetraurelia":
#         "#62AB4D",
#
#     "P. quindecaurelia":
#         "#C74083",
#
#     "P. biaurelia":
#         "#316DA6",
# }
#
#
# # ============================================================
# # FIGURE SETTINGS
# # ============================================================
#
# FIGSIZE = 28
#
# SAMPLE_FONT = 9
#
# SPECIES_FONT = 16
#
# BOOTSTRAP_FONT = 12
#
# BRANCH_WIDTH = 0.95
#
# GUIDE_COLOR = "#D9DDE1"
#
# GUIDE_WIDTH = 0.35
#
# PHYLOGRAM_RING_WIDTH = 0.060
#
# CLADOGRAM_RING_WIDTH = 0.090
#
# BAND_SEPARATOR_WIDTH = 1.4
#
#
# plt.rcParams.update({
#
#     "font.family":
#         "DejaVu Sans",
#
#     "pdf.fonttype":
#         42,
#
#     "ps.fonttype":
#         42,
#
#     "svg.fonttype":
#         "none",
# })
#
#
# # ============================================================
# # CLASSIFY SPECIES
# # ============================================================
#
# def species_of(name):
#
#     if name in OVERRIDES:
#
#         return OVERRIDES[
#             name
#         ]
#
#
#     if name in SHORT_NAMES:
#
#         return SHORT_NAMES[
#             name
#         ]
#
#
#     low = name.lower()
#
#
#     for token, species in NAME_RULES:
#
#         if token in low:
#
#             return species
#
#
#     raise ValueError(
#         f"Unclassified tip: {name}"
#     )
#
#
# # ============================================================
# # PRETTY SAMPLE NAME
# # ============================================================
#
# def pretty_sample(name):
#
#     return (
#
#         name
#
#         .replace(
#             "__",
#             " "
#         )
#
#         .replace(
#             "_",
#             " "
#         )
#     )
#
#
# # ============================================================
# # SAMPLE LABEL ROTATION
# # ============================================================
#
# def sample_label_rotation(angle):
#
#     degree = (
#         np.degrees(
#             angle
#         )
#         % 360
#     )
#
#
#     rotation = (
#         90
#         - degree
#     )
#
#
#     if (
#         90
#         < degree
#         < 270
#     ):
#
#         rotation += 180
#
#         ha = "right"
#
#     else:
#
#         ha = "left"
#
#
#     return (
#         rotation,
#         ha
#     )
#
#
# # ============================================================
# # BAND TEXT ROTATION
# # ============================================================
#
# def band_text_rotation(angle):
#
#     degree = (
#         np.degrees(
#             angle
#         )
#         % 360
#     )
#
#
#     rotation = (
#         -degree
#     )
#
#
#     if (
#         90
#         < degree
#         < 270
#     ):
#
#         rotation += 180
#
#
#     return rotation
#
#
# # ============================================================
# # CONTIGUOUS SPECIES RUNS
# # ============================================================
#
# def tip_runs(
#     tips,
#     classification
# ):
#
#     runs = []
#
#
#     for i, tip in enumerate(
#         tips
#     ):
#
#         species = classification[
#             tip
#         ]
#
#
#         if (
#             runs
#             and runs[-1][0]
#             == species
#         ):
#
#             runs[-1][2] = i
#
#         else:
#
#             runs.append(
#
#                 [
#                     species,
#                     i,
#                     i
#                 ]
#             )
#
#
#     return runs
#
#
# # ============================================================
# # ROTATE TREE FOR SPECIES ORDER
# #
# # DISPLAY ONLY - TOPOLOGY DOES NOT CHANGE
# # ============================================================
#
# def rotate_for_order(
#     tree,
#     classification
# ):
#
#     rank = {
#
#         species:
#             i
#
#         for i, species
#         in enumerate(
#             ORDER
#         )
#     }
#
#
#     descendant = {}
#
#
#     for node in tree.find_clades(
#         order="postorder"
#     ):
#
#
#         if node.is_terminal():
#
#             descendant[
#                 node
#             ] = Counter({
#
#                 rank[
#                     classification[
#                         node
#                     ]
#                 ]:
#                     1
#             })
#
#             continue
#
#
#         descendant[
#             node
#         ] = sum(
#
#             (
#                 descendant[
#                     child
#                 ]
#
#                 for child
#                 in node.clades
#             ),
#
#             Counter()
#         )
#
#
#         if len(
#             node.clades
#         ) != 2:
#
#             node.clades.sort(
#
#                 key=lambda child:
#
#                     min(
#                         descendant[
#                             child
#                         ]
#                     )
#             )
#
#             continue
#
#
#         left, right = (
#             node.clades
#         )
#
#
#         cost_lr = sum(
#
#             na * nb
#
#             for a, na
#             in descendant[
#                 left
#             ].items()
#
#             for b, nb
#             in descendant[
#                 right
#             ].items()
#
#             if a > b
#         )
#
#
#         cost_rl = sum(
#
#             na * nb
#
#             for a, na
#             in descendant[
#                 left
#             ].items()
#
#             for b, nb
#             in descendant[
#                 right
#             ].items()
#
#             if b > a
#         )
#
#
#         if cost_rl < cost_lr:
#
#             node.clades.reverse()
#
#
# # ============================================================
# # CANONICAL UNROOTED SPLIT
# # ============================================================
#
# def canonical_split(
#     side,
#     all_names
# ):
#
#     side = frozenset(
#         side
#     )
#
#
#     opposite = frozenset(
#
#         set(
#             all_names
#         )
#
#         - set(
#             side
#         )
#     )
#
#
#     if len(
#         side
#     ) < len(
#         opposite
#     ):
#
#         return side
#
#
#     if len(
#         opposite
#     ) < len(
#         side
#     ):
#
#         return opposite
#
#
#     side_sorted = tuple(
#         sorted(
#             side
#         )
#     )
#
#
#     opposite_sorted = tuple(
#         sorted(
#             opposite
#         )
#     )
#
#
#     if side_sorted <= opposite_sorted:
#
#         return side
#
#
#     return opposite
#
#
# # ============================================================
# # ORIGINAL BIPARTITION SUPPORT
# #
# # MUST BE DONE BEFORE REROOTING
# # ============================================================
#
# def get_split_support(tree):
#
#     all_names = {
#
#         tip.name
#
#         for tip
#         in tree.get_terminals()
#     }
#
#
#     split_support = {}
#
#
#     for node in tree.find_clades():
#
#         if node is tree.root:
#
#             continue
#
#
#         if node.is_terminal():
#
#             continue
#
#
#         if node.confidence is None:
#
#             continue
#
#
#         try:
#
#             support = float(
#                 node.confidence
#             )
#
#         except (
#             TypeError,
#             ValueError
#         ):
#
#             continue
#
#
#         if not math.isfinite(
#             support
#         ):
#
#             continue
#
#
#         side = {
#
#             tip.name
#
#             for tip
#             in node.get_terminals()
#         }
#
#
#         key = canonical_split(
#
#             side,
#
#             all_names
#         )
#
#
#         split_support[
#             key
#         ] = support
#
#
#     return (
#         split_support,
#         all_names
#     )
#
#
# # ============================================================
# # TOPOLOGY DATA
# # ============================================================
#
# def topology_data(
#     tree,
#     classification
# ):
#
#     parents = {
#
#         tree.root:
#             None
#     }
#
#
#     for node in tree.find_clades(
#         order="preorder"
#     ):
#
#         for child in node.clades:
#
#             parents[
#                 child
#             ] = node
#
#
#     below = {}
#
#     height = {}
#
#
#     for node in tree.find_clades(
#         order="postorder"
#     ):
#
#
#         if node.is_terminal():
#
#             below[
#                 node
#             ] = {
#
#                 classification[
#                     node
#                 ]
#             }
#
#
#             height[
#                 node
#             ] = 0
#
#
#         else:
#
#             below[
#                 node
#             ] = set().union(
#
#                 *[
#
#                     below[
#                         child
#                     ]
#
#                     for child
#                     in node.clades
#                 ]
#             )
#
#
#             height[
#                 node
#             ] = (
#
#                 1
#
#                 + max(
#
#                     height[
#                         child
#                     ]
#
#                     for child
#                     in node.clades
#                 )
#             )
#
#
#     return (
#         parents,
#         below,
#         height
#     )
#
#
# # ============================================================
# # SPECIES BOOTSTRAPS FROM ORIGINAL UNROOTED SPLITS
# # ============================================================
#
# def species_bootstraps(
#     tips,
#     classification,
#     split_support,
#     all_names
# ):
#
#     results = {}
#
#     rows = []
#
#
#     for species in ORDER:
#
#
#         members = [
#
#             tip
#
#             for tip in tips
#
#             if classification[
#                 tip
#             ] == species
#         ]
#
#
#         if not members:
#
#             continue
#
#
#         if len(
#             members
#         ) == 1:
#
#             rows.append(
#
#                 [
#                     species,
#                     1,
#                     "singleton",
#                     ""
#                 ]
#             )
#
#             continue
#
#
#         member_names = {
#
#             tip.name
#
#             for tip
#             in members
#         }
#
#
#         key = canonical_split(
#
#             member_names,
#
#             all_names
#         )
#
#
#         bootstrap = (
#             split_support.get(
#                 key
#             )
#         )
#
#
#         if bootstrap is None:
#
#             rows.append(
#
#                 [
#                     species,
#                     len(
#                         members
#                     ),
#                     "support unavailable",
#                     ""
#                 ]
#             )
#
#             continue
#
#
#         results[
#             species
#         ] = bootstrap
#
#
#         rows.append(
#
#             [
#                 species,
#                 len(
#                     members
#                 ),
#                 "supported split",
#                 f"{bootstrap:g}"
#             ]
#         )
#
#
#     return (
#         results,
#         rows
#     )
#
#
# # ============================================================
# # TWO IMMEDIATE SUBCLADES WITHIN A SPECIES
# #
# # Used here for P. primaurelia only.
# # This takes the species crown and reports the two branches
# # immediately descending from that crown. Bootstrap support
# # is recovered from the ORIGINAL unrooted RAxML bipartitions.
# # ============================================================
#
# def immediate_species_subclades(
#     tree,
#     tips,
#     classification,
#     split_support,
#     all_names,
#     species
# ):
#
#     members = [
#         tip
#         for tip in tips
#         if classification[tip] == species
#     ]
#
#     if len(members) < 2:
#         return []
#
#     crown = tree.common_ancestor(members)
#
#     crown_species = {
#         classification[tip]
#         for tip in crown.get_terminals()
#     }
#
#     if crown_species != {species}:
#         return []
#
#     results = []
#
#     for child in crown.clades:
#
#         descendants = child.get_terminals()
#
#         if len(descendants) < 2:
#             continue
#
#         child_species = {
#             classification[tip]
#             for tip in descendants
#         }
#
#         if child_species != {species}:
#             continue
#
#         member_names = {
#             tip.name
#             for tip in descendants
#         }
#
#         key = canonical_split(
#             member_names,
#             all_names
#         )
#
#         bootstrap = split_support.get(key)
#
#         results.append(
#             {
#                 "species": species,
#                 "node": child,
#                 "n": len(descendants),
#                 "bootstrap": bootstrap,
#                 "members": sorted(member_names),
#             }
#         )
#
#     # Keep the two immediate daughter clades.
#     results.sort(
#         key=lambda x: (
#             -x["n"],
#             x["members"]
#         )
#     )
#
#     return results[:2]
#
#
# # ============================================================
# # SPECIES CROWN NODES FOR BOOTSTRAP POSITION
# # ============================================================
#
# def species_crown_nodes(
#     tree,
#     tips,
#     classification
# ):
#
#     crowns = {}
#
#
#     for species in ORDER:
#
#
#         members = [
#
#             tip
#
#             for tip in tips
#
#             if classification[
#                 tip
#             ] == species
#         ]
#
#
#         if len(
#             members
#         ) < 2:
#
#             continue
#
#
#         crown = (
#             tree.common_ancestor(
#                 members
#             )
#         )
#
#
#         crown_species = {
#
#             classification[
#                 tip
#             ]
#
#             for tip
#             in crown.get_terminals()
#         }
#
#
#         if crown_species == {
#             species
#         }:
#
#             crowns[
#                 species
#             ] = crown
#
#
#     return crowns
#
#
# # ============================================================
# # DRAW TREE
# # ============================================================
#
# def draw_tree(
#     tree,
#     mode,
#     tips,
#     classification,
#     parents,
#     below,
#     height,
#     bootstrap_values,
#     crowns,
#     primaurelia_subclades,
#     output_prefix
# ):
#
#
#     # ========================================================
#     # ANGLES
#     # ========================================================
#
#     n_tips = len(
#         tips
#     )
#
#
#     step = (
#
#         2.0
#
#         * np.pi
#
#         / n_tips
#     )
#
#
#     theta = {
#
#         tip:
#             (
#                 i
#                 + 0.5
#             )
#             * step
#
#         for i, tip
#         in enumerate(
#             tips
#         )
#     }
#
#
#     tip_index = {
#
#         tip:
#             i
#
#         for i, tip
#         in enumerate(
#             tips
#         )
#     }
#
#
#     indices_below = {}
#
#
#     for node in tree.find_clades(
#         order="postorder"
#     ):
#
#
#         if node.is_terminal():
#
#             indices_below[
#                 node
#             ] = [
#
#                 tip_index[
#                     node
#                 ]
#             ]
#
#
#         else:
#
#             values = []
#
#
#             for child in node.clades:
#
#                 values.extend(
#
#                     indices_below[
#                         child
#                     ]
#                 )
#
#
#             indices_below[
#                 node
#             ] = values
#
#
#             theta[
#                 node
#             ] = (
#
#                 min(
#                     values
#                 )
#
#                 + max(
#                     values
#                 )
#
#                 + 1
#
#             ) * step / 2.0
#
#
#     # ========================================================
#     # RADIAL POSITION
#     # ========================================================
#
#     if mode == "phylogram":
#
#
#         radii = tree.depths(
#             unit_branch_lengths=False
#         )
#
#
#         max_tip_radius = max(
#
#             radii[
#                 tip
#             ]
#
#             for tip
#             in tips
#         )
#
#
#         ring_radius = (
#
#             max_tip_radius
#
#             + max_tip_radius
#             * 0.025
#         )
#
#
#         ring_width = max(
#
#             PHYLOGRAM_RING_WIDTH,
#
#             max_tip_radius
#             * 0.060
#         )
#
#
#         sample_radius = (
#
#             ring_radius
#
#             + ring_width
#
#             + max_tip_radius
#             * 0.025
#         )
#
#
#         outer_limit = (
#
#             sample_radius
#
#             + max_tip_radius
#             * 0.28
#         )
#
#
#     elif mode == "cladogram":
#
#
#         max_height = max(
#             height.values()
#         )
#
#
#         radii = {}
#
#
#         for node in tree.find_clades():
#
#             radii[
#                 node
#             ] = (
#
#                 0.08
#
#                 + 0.92
#
#                 * (
#
#                     1
#
#                     - height[
#                         node
#                     ]
#
#                     / max_height
#                 )
#             )
#
#
#         radii[
#             tree.root
#         ] = 0.0
#
#
#         max_tip_radius = 1.0
#
#
#         ring_radius = 1.025
#
#
#         ring_width = (
#             CLADOGRAM_RING_WIDTH
#         )
#
#
#         sample_radius = (
#
#             ring_radius
#
#             + ring_width
#
#             + 0.025
#         )
#
#
#         outer_limit = 1.42
#
#
#     else:
#
#         raise ValueError(
#             mode
#         )
#
#
#     # ========================================================
#     # FIGURE
#     # ========================================================
#
#     fig = plt.figure(
#
#         figsize=(
#             FIGSIZE,
#             FIGSIZE
#         ),
#
#         facecolor="white"
#     )
#
#
#     ax = fig.add_subplot(
#
#         111,
#
#         projection="polar"
#     )
#
#
#     ax.set_theta_zero_location(
#         "N"
#     )
#
#
#     ax.set_theta_direction(
#         -1
#     )
#
#
#     ax.set_ylim(
#
#         0,
#
#         outer_limit
#     )
#
#
#     ax.set_axis_off()
#
#
#     # ========================================================
#     # BRANCH COLOR
#     # ========================================================
#
#     def branch_color(node):
#
#         groups = below[
#             node
#         ]
#
#
#         if len(
#             groups
#         ) == 1:
#
#             species = next(
#                 iter(
#                     groups
#                 )
#             )
#
#
#             return COLORS[
#                 species
#             ]
#
#
#         return "#40454A"
#
#
#     # ========================================================
#     # TREE BRANCHES
#     # ========================================================
#
#     for node in tree.find_clades(
#         order="preorder"
#     ):
#
#
#         if node.is_terminal():
#
#             continue
#
#
#         children = (
#             node.clades
#         )
#
#
#         if not children:
#
#             continue
#
#
#         child_angles = [
#
#             theta[
#                 child
#             ]
#
#             for child
#             in children
#         ]
#
#
#         start = min(
#             child_angles
#         )
#
#
#         end = max(
#             child_angles
#         )
#
#
#         arc = np.linspace(
#
#             start,
#
#             end,
#
#             max(
#
#                 20,
#
#                 int(
#
#                     abs(
#                         end
#                         - start
#                     )
#
#                     * 300
#                 )
#             )
#         )
#
#
#         ax.plot(
#
#             arc,
#
#             np.full(
#
#                 len(
#                     arc
#                 ),
#
#                 radii[
#                     node
#                 ]
#             ),
#
#             color=branch_color(
#                 node
#             ),
#
#             linewidth=BRANCH_WIDTH,
#
#             zorder=3
#         )
#
#
#         for child in children:
#
#             ax.plot(
#
#                 [
#                     theta[
#                         child
#                     ],
#
#                     theta[
#                         child
#                     ]
#                 ],
#
#                 [
#                     radii[
#                         node
#                     ],
#
#                     radii[
#                         child
#                     ]
#                 ],
#
#                 color=branch_color(
#                     child
#                 ),
#
#                 linewidth=BRANCH_WIDTH,
#
#                 zorder=3
#             )
#
#
#     # ========================================================
#     # GUIDE LINES
#     # ========================================================
#
#     for tip in tips:
#
#
#         if (
#             radii[
#                 tip
#             ]
#             < ring_radius
#         ):
#
#             ax.plot(
#
#                 [
#                     theta[
#                         tip
#                     ],
#
#                     theta[
#                         tip
#                     ]
#                 ],
#
#                 [
#                     radii[
#                         tip
#                     ],
#
#                     ring_radius
#                 ],
#
#                 color=GUIDE_COLOR,
#
#                 linewidth=GUIDE_WIDTH,
#
#                 linestyle=(
#                     0,
#                     (
#                         1.3,
#                         2.5
#                     )
#                 ),
#
#                 zorder=1
#             )
#
#
#     # ========================================================
#     # CONTINUOUS SPECIES COLOR BANDS
#     #
#     # ALL species get a color block.
#     #
#     # ONLY selected species get a printed name.
#     # ========================================================
#
#     runs = tip_runs(
#         tips,
#         classification
#     )
#
#
#     for (
#         species,
#         first,
#         last
#     ) in runs:
#
#
#         number_of_tips = (
#
#             last
#             - first
#             + 1
#         )
#
#
#         middle = (
#
#             (
#                 first
#                 + last
#                 + 1
#             )
#
#             * step
#
#             / 2.0
#         )
#
#
#         band_width = (
#
#             number_of_tips
#
#             * step
#         )
#
#
#         # ----------------------------------------------------
#         # DRAW COLOR BAND FOR EVERY SPECIES
#         # ----------------------------------------------------
#
#         ax.bar(
#
#             middle,
#
#             ring_width,
#
#             bottom=ring_radius,
#
#             width=band_width,
#
#             align="center",
#
#             color=COLORS[
#                 species
#             ],
#
#             edgecolor="white",
#
#             linewidth=BAND_SEPARATOR_WIDTH,
#
#             zorder=5
#         )
#
#
#         # ----------------------------------------------------
#         # ONLY THESE 5 SPECIES GET TEXT
#         # ----------------------------------------------------
#
#         if species not in SHOW_BAND_LABEL:
#
#             continue
#
#
#         text_radius = (
#
#             ring_radius
#
#             + ring_width
#             / 2.0
#         )
#
#
#         text_rotation = (
#
#             band_text_rotation(
#                 middle
#             )
#         )
#
#
#         # ----------------------------------------------------
#         # SELECTED SPECIES LABEL SIZE
#         # ----------------------------------------------------
#
#         this_font = (
#             SPECIES_FONT
#         )
#
#
#         ax.text(
#
#             middle,
#
#             text_radius,
#
#             species,
#
#             fontsize=this_font,
#
#             fontweight="bold",
#
#             fontstyle="normal",
#
#             color="black",
#
#             rotation=text_rotation,
#
#             rotation_mode="anchor",
#
#             ha="center",
#
#             va="center",
#
#             clip_on=False,
#
#             zorder=20
#         )
#
#
#     # ========================================================
#     # SAMPLE NAMES OUTSIDE BAND
#     # ========================================================
#
#     for tip in tips:
#
#
#         angle = theta[
#             tip
#         ]
#
#
#         rotation, ha = (
#
#             sample_label_rotation(
#                 angle
#             )
#         )
#
#
#         species = classification[
#             tip
#         ]
#
#
#         ax.text(
#
#             angle,
#
#             sample_radius,
#
#             pretty_sample(
#                 tip.name
#             ),
#
#             fontsize=SAMPLE_FONT,
#
#             color=COLORS[
#                 species
#             ],
#
#             rotation=rotation,
#
#             rotation_mode="anchor",
#
#             ha=ha,
#
#             va="center",
#
#             clip_on=False,
#
#             zorder=10
#         )
#
#
#     # ========================================================
#     # BOOTSTRAPS
#     # ========================================================
#
#     for species, bootstrap in (
#         bootstrap_values.items()
#     ):
#
#
#         if species not in crowns:
#
#             continue
#
#
#         crown = crowns[
#             species
#         ]
#
#
#         parent = parents[
#             crown
#         ]
#
#
#         if parent is None:
#
#             continue
#
#
#         position = (
#
#             radii[
#                 parent
#             ]
#
#             + radii[
#                 crown
#             ]
#
#         ) / 2.0
#
#
#         ax.text(
#
#             theta[
#                 crown
#             ],
#
#             position,
#
#             f"{bootstrap:g}",
#
#             fontsize=BOOTSTRAP_FONT,
#
#             fontweight="bold",
#
#             color="#111111",
#
#             ha="center",
#
#             va="center",
#
#             zorder=30,
#
#             bbox={
#
#                 "boxstyle":
#                     "round,pad=0.10",
#
#                 "facecolor":
#                     "white",
#
#                 "edgecolor":
#                     "none",
#
#                 "alpha":
#                     0.94
#             }
#         )
#
#
#     # ========================================================
#     # EXTRA BOOTSTRAPS FOR THE TWO PRIMAURELIA SUBCLADES
#     #
#     # P. triaurelia is handled by the normal species bootstrap
#     # above, so its bootstrap is placed where the species starts.
#     # ========================================================
#
#     for item in primaurelia_subclades:
#
#         crown = item["node"]
#
#         bootstrap = item["bootstrap"]
#
#
#         if bootstrap is None:
#
#             continue
#
#
#         parent = parents.get(crown)
#
#
#         if parent is None:
#
#             continue
#
#
#         position = (
#
#             radii[parent]
#
#             + radii[crown]
#
#         ) / 2.0
#
#
#         ax.text(
#
#             theta[crown],
#
#             position,
#
#             f"{bootstrap:g}",
#
#             fontsize=BOOTSTRAP_FONT,
#
#             fontweight="bold",
#
#             color="#111111",
#
#             ha="center",
#
#             va="center",
#
#             zorder=31,
#
#             bbox={
#
#                 "boxstyle":
#                     "round,pad=0.10",
#
#                 "facecolor":
#                     "white",
#
#                 "edgecolor":
#                     "none",
#
#                 "alpha":
#                     0.94
#             }
#         )
#
#
#     # ========================================================
#     # TITLE
#     # ========================================================
#
#     fig.text(
#
#         0.50,
#
#         0.975,
#
#         "Paramecium COX1 phylogeny",
#
#         fontsize=23,
#
#         fontweight="bold",
#
#         ha="center"
#     )
#
#
#     if mode == "phylogram":
#
#         subtitle = (
#             "Original RAxML branch lengths"
#         )
#
#     else:
#
#         subtitle = (
#             "Circular cladogram"
#         )
#
#
#     fig.text(
#
#         0.50,
#
#         0.952,
#
#         subtitle,
#
#         fontsize=14,
#
#         ha="center"
#     )
#
#
#     # ========================================================
#     # LEGEND
#     #
#     # ALL SPECIES REMAIN IN LEGEND
#     # ========================================================
#
#     counts = Counter(
#
#         classification.values()
#     )
#
#
#     handles = []
#
#
#     for species in ORDER:
#
#
#         if counts[
#             species
#         ] == 0:
#
#             continue
#
#
#         handles.append(
#
#             Patch(
#
#                 facecolor=COLORS[
#                     species
#                 ],
#
#                 edgecolor="none",
#
#                 label=(
#                     f"{species} "
#                     f"(n={counts[species]})"
#                 )
#             )
#         )
#
#
#     legend = fig.legend(
#
#         handles=handles,
#
#         title="Species",
#
#         loc="upper right",
#
#         bbox_to_anchor=(
#             0.99,
#             0.92
#         ),
#
#         frameon=False,
#
#         fontsize=13,
#
#         title_fontsize=16
#     )
#
#
#     for text in legend.get_texts():
#
#         text.set_fontstyle(
#             "italic"
#         )
#
#
#     # ========================================================
#     # SAVE
#     # ========================================================
#
#     output = (
#
#         f"{output_prefix}_{mode}"
#     )
#
#
#     for extension in (
#
#         "png",
#
#         "pdf",
#
#         "svg"
#     ):
#
#         fig.savefig(
#
#             f"{output}.{extension}",
#
#             dpi=300,
#
#             bbox_inches="tight",
#
#             pad_inches=0.20
#         )
#
#
#     plt.close(
#         fig
#     )
#
#
#     print(
#         "Saved:",
#         output
#     )
#
#
# # ============================================================
# # MAIN
# # ============================================================
#
# def main():
#
#
#     parser = argparse.ArgumentParser(
#         description=__doc__
#     )
#
#
#     parser.add_argument(
#
#         "--tree",
#
#         default=TREE_DEFAULT
#     )
#
#
#     parser.add_argument(
#
#         "--out",
#
#         default=OUTPUT_DEFAULT
#     )
#
#
#     args = parser.parse_args()
#
#
#     # ========================================================
#     # LOAD TREE
#     # ========================================================
#
#     tree = Phylo.read(
#
#         args.tree,
#
#         "newick"
#     )
#
#
#     # ========================================================
#     # RENAME BRAZIL P11
#     # ========================================================
#
#     for tip in tree.get_terminals():
#
#         if tip.name == "Brazil_P11__primaurelia":
#
#             tip.name = "Brazil_P11_octaurelia"
#
#
#     original_names = {
#
#         tip.name
#
#         for tip
#         in tree.get_terminals()
#     }
#
#
#     if len(
#         original_names
#     ) != len(
#         tree.get_terminals()
#     ):
#
#         raise ValueError(
#             "Duplicate tip names found."
#         )
#
#
#     # ========================================================
#     # CHECK EXCLUDED TIPS
#     # ========================================================
#
#     missing_exclusions = (
#
#         EXCLUDE_TIPS
#
#         - original_names
#     )
#
#
#     if missing_exclusions:
#
#         raise ValueError(
#
#             "Excluded tips missing: "
#
#             f"{sorted(missing_exclusions)}"
#         )
#
#
#     # ========================================================
#     # REMOVE EXCLUDED TIPS
#     # ========================================================
#
#     for tip in list(
#         tree.get_terminals()
#     ):
#
#         if tip.name in EXCLUDE_TIPS:
#
#             tree.prune(
#                 tip
#             )
#
#
#     # ========================================================
#     # STORE ORIGINAL UNROOTED BOOTSTRAP SPLITS
#     #
#     # MUST HAPPEN BEFORE REROOTING
#     # ========================================================
#
#     (
#         split_support,
#         all_names
#     ) = get_split_support(
#         tree
#     )
#
#
#     # ========================================================
#     # CHECK OUTGROUP
#     # ========================================================
#
#     current_names = {
#
#         tip.name
#
#         for tip
#         in tree.get_terminals()
#     }
#
#
#     if not OUTGROUP_TIPS <= current_names:
#
#         raise ValueError(
#
#             "Missing outgroup tips: "
#
#             f"{sorted(OUTGROUP_TIPS - current_names)}"
#         )
#
#
#     outtips = [
#
#         tip
#
#         for tip
#         in tree.get_terminals()
#
#         if tip.name in OUTGROUP_TIPS
#     ]
#
#
#     outclade = (
#         tree.common_ancestor(
#             outtips
#         )
#     )
#
#
#     if {
#
#         tip.name
#
#         for tip
#         in outclade.get_terminals()
#
#     } != OUTGROUP_TIPS:
#
#         raise ValueError(
#
#             "P. caudatum tips are not "
#             "an exclusive outgroup clade."
#         )
#
#
#     # ========================================================
#     # ROOT USING P. CAUDATUM
#     # ========================================================
#
#     original_stem = float(
#
#         outclade.branch_length
#
#         or 0.0
#     )
#
#
#     if original_stem <= 0:
#
#         raise ValueError(
#
#             "Caudatum stem branch "
#             "has no positive length."
#         )
#
#
#     tree.root_with_outgroup(
#
#         outclade,
#
#         outgroup_branch_length=(
#
#             original_stem
#
#             / 2.0
#         )
#     )
#
#
#     # ========================================================
#     # CLASSIFY TIPS
#     # ========================================================
#
#     classification = {
#
#         tip:
#             species_of(
#                 tip.name
#             )
#
#         for tip
#         in tree.get_terminals()
#     }
#
#
#     observed = set(
#
#         classification.values()
#     )
#
#
#     if observed != set(
#         ORDER
#     ):
#
#         raise ValueError(
#
#             "Species mismatch: "
#
#             f"{observed.symmetric_difference(set(ORDER))}"
#         )
#
#
#     # ========================================================
#     # ROTATE FOR DISPLAY ORDER
#     # ========================================================
#
#     rotate_for_order(
#
#         tree,
#
#         classification
#     )
#
#
#     # ========================================================
#     # PLACE CAUDATUM FIRST
#     # ========================================================
#
#     outclade = (
#         tree.common_ancestor(
#             outtips
#         )
#     )
#
#
#     tree.root.clades.sort(
#
#         key=lambda child:
#
#             0
#             if child is outclade
#             else 1
#     )
#
#
#     tips = tree.get_terminals()
#
#
#     # ========================================================
#     # TREE INFORMATION
#     # ========================================================
#
#     (
#         parents,
#         below,
#         height
#     ) = topology_data(
#
#         tree,
#
#         classification
#     )
#
#
#     # ========================================================
#     # BOOTSTRAPS
#     # ========================================================
#
#     (
#         bootstrap_values,
#         bootstrap_rows
#     ) = species_bootstraps(
#
#         tips,
#
#         classification,
#
#         split_support,
#
#         all_names
#     )
#
#
#     crowns = species_crown_nodes(
#
#         tree,
#
#         tips,
#
#         classification
#     )
#
#
#     # ========================================================
#     # TWO MAIN PRIMAURELIA SUBCLADES
#     #
#     # Triaurelia is NOT split into two labels here.
#     # Its normal species bootstrap is shown at the crown where
#     # P. triaurelia starts.
#     # ========================================================
#
#     primaurelia_subclades = immediate_species_subclades(
#
#         tree,
#
#         tips,
#
#         classification,
#
#         split_support,
#
#         all_names,
#
#         "P. primaurelia"
#     )
#
#
#     # ========================================================
#     # PRINT BOOTSTRAPS
#     # ========================================================
#
#     print(
#         "\n========================================"
#     )
#
#     print(
#         "SPECIES BOOTSTRAPS"
#     )
#
#     print(
#         "========================================"
#     )
#
#
#     for (
#         species,
#         number,
#         status,
#         bootstrap
#     ) in bootstrap_rows:
#
#         print(
#
#             f"{species:25s} "
#
#             f"n={number:3d} "
#
#             f"BS={bootstrap or '-':>4s} "
#
#             f"{status}"
#         )
#
#
#     print(
#         "\n========================================"
#     )
#
#     print(
#         "PRIMAURELIA SUBCLADES"
#     )
#
#     print(
#         "========================================"
#     )
#
#
#     for i, item in enumerate(
#         primaurelia_subclades,
#         start=1
#     ):
#
#         bootstrap = item["bootstrap"]
#
#         bs_text = (
#             f"{bootstrap:g}"
#             if bootstrap is not None
#             else "-"
#         )
#
#         print(
#             f"P. primaurelia clade {i}: "
#             f"n={item['n']} "
#             f"BS={bs_text}"
#         )
#
#
#     # ========================================================
#     # WRITE ROOTED TREE
#     # ========================================================
#
#     Phylo.write(
#
#         tree,
#
#         f"{args.out}_rooted_original_lengths.treefile",
#
#         "newick"
#     )
#
#
#     # ========================================================
#     # WRITE BOOTSTRAP TABLE
#     # ========================================================
#
#     with open(
#
#         f"{args.out}_species_bootstrap.csv",
#
#         "w",
#
#         newline=""
#
#     ) as handle:
#
#
#         writer = csv.writer(
#             handle
#         )
#
#
#         writer.writerow([
#
#             "species",
#
#             "n_samples",
#
#             "status",
#
#             "bootstrap"
#         ])
#
#
#         writer.writerows(
#             bootstrap_rows
#         )
#
#
#     # ========================================================
#     # DRAW BOTH TREE TYPES
#     # ========================================================
#
#     for mode in (
#
#         "phylogram",
#
#         "cladogram"
#     ):
#
#
#         draw_tree(
#
#             tree,
#
#             mode,
#
#             tips,
#
#             classification,
#
#             parents,
#
#             below,
#
#             height,
#
#             bootstrap_values,
#
#             crowns,
#
#             primaurelia_subclades,
#
#             args.out
#         )
#
#
# # ============================================================
# # RUN
# # ============================================================
#
# if __name__ == "__main__":
#
#     main()



#!/usr/bin/env python3

"""
Circular Paramecium COX1 aurelia phylogeny.

Features:
1. Original RAxML topology and branch lengths.
2. Original excluded samples removed.
3. Rooted using two P. caudatum outgroup samples.
4. All individual sample names retained.
5. Continuous species-specific colored bands.
6. Primaurelia divided into two clades:
      Clade A = 24 isolates (smaller clade)
      Clade B = 28 isolates (larger clade)
7. Two shades of original primaurelia teal.
8. Original colors for other species retained.
9. Species names rotated inside colored bands.
10. Bootstrap support from original unrooted splits.
11. Large italic legend positioned to the right.
12. Both phylogram and cladogram generated.
"""

# ============================================================
# IMPORTS
# ============================================================

import argparse
import csv
import math

from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from Bio import Phylo
from matplotlib.patches import Patch


# ============================================================
# INPUT / OUTPUT
# ============================================================

TREE_DEFAULT = (
    "cox1_all_aurelia.raxml(5).support"
    if Path("cox1_all_aurelia.raxml(5).support").exists()
    else "cox1_all_aurelia.raxml.support"
)

OUTPUT_DEFAULT = "COX1_aurelia_species_band"


# ============================================================
# EXCLUDED TIPS
# ============================================================

EXCLUDE_TIPS = {
    "Pdeca",
    "Pnova",
    "Ppent",
    "Psept",
    "Punde",
    "novaurelia_TE",
    "pentaurelia_87",
}


# ============================================================
# OUTGROUP
# ============================================================

OUTGROUP_TIPS = {
    "caudatum_C026",
    "caudatum_C083",
}


# ============================================================
# OVERRIDES
# ============================================================

OVERRIDES = {
    "Brazil_P11__primaurelia": "P. octaurelia",
    "Brazil_P11_octaurelia": "P. octaurelia",
}


# ============================================================
# SHORT NAMES
# ============================================================

SHORT_NAMES = {
    "Psexa": "P. sexaurelia",
    "Pjenn": "P. jenningsi",
    "Psonn": "P. sonneborni",
    "Pquad": "P. quadecaurelia",
    "Ptred": "P. tredecaurelia",
    "Pprim": "P. primaurelia",
    "Ptria": "P. triaurelia",
    "Pdode": "P. dodecaurelia",
    "Pocta": "P. octaurelia",
    "Ptetr": "P. tetraurelia",
    "Pquin": "P. quindecaurelia",
    "Pbiau": "P. biaurelia",
}


# ============================================================
# SPECIES NAME RULES
# ============================================================

NAME_RULES = [
    ("caudatum", "P. caudatum"),
    ("sexaurelia", "P. sexaurelia"),
    ("jenningsi", "P. jenningsi"),
    ("sonneborni", "P. sonneborni"),
    ("quadecaurelia", "P. quadecaurelia"),
    ("tredecaurelia", "P. tredecaurelia"),
    ("dodecaurelia", "P. dodecaurelia"),
    ("decaurelia", "P. decaurelia"),
    ("octaurelia", "P. octaurelia"),
    ("tetraurelia", "P. tetraurelia"),
    ("triaurelia", "P. triaurelia"),
    ("primaurelia", "P. primaurelia"),
    ("pquin", "P. quindecaurelia"),
    ("biaurelia", "P. biaurelia"),
]


# ============================================================
# CLOCKWISE SPECIES ORDER
# ============================================================

ORDER = [
    "P. caudatum",
    "P. sexaurelia",
    "P. jenningsi",
    "P. sonneborni",
    "P. quadecaurelia",
    "P. tredecaurelia",

    "P. primaurelia - Clade B",
    "P. primaurelia - Clade A",

    "P. triaurelia",
    "P. decaurelia",
    "P. dodecaurelia",
    "P. octaurelia",
    "P. tetraurelia",
    "P. quindecaurelia",
    "P. biaurelia",
]


# ============================================================
# SPECIES NAMES DISPLAYED INSIDE BANDS
# ============================================================

SHOW_BAND_LABEL = {
    "P. biaurelia",
    "P. quindecaurelia",
    "P. tetraurelia",
    "P. sexaurelia",
    "P. triaurelia",

    "P. primaurelia - Clade A",
    "P. primaurelia - Clade B",
}


# ============================================================
# SPECIES COLORS
# ============================================================

COLORS = {
    "P. caudatum": "#585A5D",
    "P. sexaurelia": "#596A77",
    "P. jenningsi": "#9E9F21",
    "P. sonneborni": "#AAB3B4",
    "P. quadecaurelia": "#62B266",
    "P. tredecaurelia": "#2F8A6F",

    # Reversed clade assignments
    "P. primaurelia - Clade A": "#15988F",
    "P. primaurelia - Clade B": "#65C9C0",

    "P. triaurelia": "#9279BD",
    "P. decaurelia": "#8D4E46",
    "P. dodecaurelia": "#BA8476",
    "P. octaurelia": "#D95BA7",
    "P. tetraurelia": "#62AB4D",
    "P. quindecaurelia": "#C74083",
    "P. biaurelia": "#316DA6",
}


# ============================================================
# FIGURE SETTINGS
# ============================================================

FIGSIZE = 28

SAMPLE_FONT = 9
SPECIES_FONT = 16
PRIMAURELIA_FONT = 13

BOOTSTRAP_FONT = 12

BRANCH_WIDTH = 0.95

GUIDE_COLOR = "#D9DDE1"
GUIDE_WIDTH = 0.35

PHYLOGRAM_RING_WIDTH = 0.060
CLADOGRAM_RING_WIDTH = 0.090

BAND_SEPARATOR_WIDTH = 1.4


# ============================================================
# LEGEND SETTINGS — LARGE, ITALIC, ON RIGHT
# ============================================================

LEGEND_FONT = 25
LEGEND_TITLE_FONT = 31

LEGEND_HANDLE_LENGTH = 2.0
LEGEND_HANDLE_HEIGHT = 1.5
LEGEND_LABEL_SPACING = 0.7

LEGEND_X = 1.25
LEGEND_Y = 0.92


# ============================================================
# FONT SETTINGS
# ============================================================

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})


# ============================================================
# CLASSIFY ORIGINAL SPECIES
# ============================================================

def species_of(name):

    if name in OVERRIDES:
        return OVERRIDES[name]

    if name in SHORT_NAMES:
        return SHORT_NAMES[name]

    low = name.lower()

    for token, species in NAME_RULES:

        if token in low:
            return species

    raise ValueError(
        f"Unclassified tip: {name}"
    )


# ============================================================
# PRETTY SAMPLE NAME
# ============================================================

def pretty_sample(name):

    return (
        name.replace("__", " ")
            .replace("_", " ")
    )


# ============================================================
# SAMPLE LABEL ROTATION
# ============================================================

def sample_label_rotation(angle):

    degree = np.degrees(angle) % 360

    rotation = 90 - degree

    if 90 < degree < 270:

        rotation += 180
        ha = "right"

    else:

        ha = "left"

    return rotation, ha


# ============================================================
# SPECIES BAND TEXT ROTATION
#
# Rotated along the circular band
# Upright rather than upside down
# NOT rotation=0
# ============================================================

def band_text_rotation(angle):

    degree = np.degrees(angle) % 360

    rotation = -degree

    # Keep the text within an upright angular range
    while rotation < -90:
        rotation += 180

    while rotation > 90:
        rotation -= 180

    return rotation


# ============================================================
# CONTIGUOUS SPECIES RUNS
# ============================================================

def tip_runs(tips, classification):

    runs = []

    for i, tip in enumerate(tips):

        species = classification[tip]

        if runs and runs[-1][0] == species:

            runs[-1][2] = i

        else:

            runs.append([
                species,
                i,
                i
            ])

    return runs


# ============================================================
# ROTATE TREE FOR SPECIES ORDER
# DISPLAY ONLY — TOPOLOGY UNCHANGED
# ============================================================

def rotate_for_order(tree, classification):

    rank = {
        species: i
        for i, species in enumerate(ORDER)
    }

    descendant = {}

    for node in tree.find_clades(order="postorder"):

        if node.is_terminal():

            descendant[node] = Counter({
                rank[classification[node]]: 1
            })

            continue

        descendant[node] = sum(
            (descendant[c] for c in node.clades),
            Counter()
        )

        if len(node.clades) != 2:

            node.clades.sort(
                key=lambda c: min(descendant[c])
            )

            continue

        left, right = node.clades

        cost_lr = sum(
            na * nb
            for a, na in descendant[left].items()
            for b, nb in descendant[right].items()
            if a > b
        )

        cost_rl = sum(
            na * nb
            for a, na in descendant[left].items()
            for b, nb in descendant[right].items()
            if b > a
        )

        if cost_rl < cost_lr:
            node.clades.reverse()


# ============================================================
# CANONICAL UNROOTED SPLIT
# ============================================================

def canonical_split(side, all_names):

    side = frozenset(side)

    opposite = frozenset(
        set(all_names) - set(side)
    )

    if len(side) < len(opposite):
        return side

    if len(opposite) < len(side):
        return opposite

    if tuple(sorted(side)) <= tuple(sorted(opposite)):
        return side

    return opposite


# ============================================================
# RECOVER ORIGINAL UNROOTED BOOTSTRAPS
# ============================================================

def get_split_support(tree):

    all_names = {
        tip.name
        for tip in tree.get_terminals()
    }

    split_support = {}

    for node in tree.find_clades():

        if node is tree.root or node.is_terminal():
            continue

        if node.confidence is None:
            continue

        try:
            support = float(node.confidence)

        except (TypeError, ValueError):
            continue

        if not math.isfinite(support):
            continue

        member_names = {
            tip.name
            for tip in node.get_terminals()
        }

        key = canonical_split(
            member_names,
            all_names
        )

        split_support[key] = support

    return split_support, all_names


# ============================================================
# IDENTIFY TWO PRIMAURELIA CLADES
#
# REVERSED:
#
# Clade A = smaller daughter clade (24)
# Clade B = larger daughter clade (28)
# ============================================================

def identify_primaurelia_clades(tree):

    members = [
        tip
        for tip in tree.get_terminals()
        if species_of(tip.name) == "P. primaurelia"
    ]

    if len(members) < 2:

        raise ValueError(
            "Insufficient P. primaurelia samples"
        )

    crown = tree.common_ancestor(members)

    if len(crown.clades) != 2:

        raise ValueError(
            "Primaurelia crown is not bifurcating."
        )

    children = crown.clades

    for child in children:

        descendants = child.get_terminals()

        if not all(
            species_of(t.name) == "P. primaurelia"
            for t in descendants
        ):

            raise ValueError(
                "Primaurelia crown includes another species."
            )

    # IMPORTANT: Larger clade is now B.
    clade_B, clade_A = sorted(
        children,
        key=lambda x: len(x.get_terminals()),
        reverse=True
    )

    assignments = {}

    for tip in clade_A.get_terminals():

        assignments[tip] = (
            "P. primaurelia - Clade A"
        )

    for tip in clade_B.get_terminals():

        assignments[tip] = (
            "P. primaurelia - Clade B"
        )

    if len(assignments) != len(members):

        raise ValueError(
            "Some primaurelia samples were not assigned."
        )

    print("\n========================================")
    print("PRIMAURELIA SUBCLADES — REVERSED")
    print("========================================")

    print(
        "Clade A:",
        len(clade_A.get_terminals()),
        "samples"
    )

    print(
        "Clade B:",
        len(clade_B.get_terminals()),
        "samples"
    )

    return assignments


# ============================================================
# TOPOLOGY DATA
# ============================================================

def topology_data(tree, classification):

    parents = {
        tree.root: None
    }

    for node in tree.find_clades(order="preorder"):

        for child in node.clades:
            parents[child] = node

    below = {}
    height = {}

    for node in tree.find_clades(order="postorder"):

        if node.is_terminal():

            below[node] = {
                classification[node]
            }

            height[node] = 0

        else:

            below[node] = set().union(
                *(below[c] for c in node.clades)
            )

            height[node] = 1 + max(
                height[c]
                for c in node.clades
            )

    return parents, below, height


# ============================================================
# BOOTSTRAPS FROM ORIGINAL UNROOTED SPLITS
# ============================================================

def species_bootstraps(
    tips,
    classification,
    split_support,
    all_names
):

    results = {}
    rows = []

    for species in ORDER:

        members = [
            tip
            for tip in tips
            if classification[tip] == species
        ]

        if not members:
            continue

        if len(members) == 1:

            rows.append([
                species,
                1,
                "singleton",
                ""
            ])

            continue

        names = {
            tip.name
            for tip in members
        }

        key = canonical_split(
            names,
            all_names
        )

        bootstrap = split_support.get(key)

        if bootstrap is None:

            rows.append([
                species,
                len(members),
                "support unavailable",
                ""
            ])

        else:

            results[species] = bootstrap

            rows.append([
                species,
                len(members),
                "supported split",
                f"{bootstrap:g}"
            ])

    return results, rows


# ============================================================
# SPECIES CROWN NODES
# ============================================================

def species_crown_nodes(
    tree,
    tips,
    classification
):

    crowns = {}

    for species in ORDER:

        members = [
            tip
            for tip in tips
            if classification[tip] == species
        ]

        if len(members) < 2:
            continue

        crown = tree.common_ancestor(members)

        crown_species = {
            classification[tip]
            for tip in crown.get_terminals()
        }

        if crown_species == {species}:

            crowns[species] = crown

    return crowns


# ============================================================
# DRAW TREE
# ============================================================

def draw_tree(
    tree,
    mode,
    tips,
    classification,
    parents,
    below,
    height,
    bootstrap_values,
    crowns,
    output_prefix
):

    # ========================================================
    # ANGLES
    # ========================================================

    n_tips = len(tips)

    step = 2.0 * np.pi / n_tips

    theta = {
        tip: (i + 0.5) * step
        for i, tip in enumerate(tips)
    }

    tip_index = {
        tip: i
        for i, tip in enumerate(tips)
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
                min(values)
                + max(values)
                + 1
            ) * step / 2.0

    # ========================================================
    # RADIAL POSITION
    # ========================================================

    if mode == "phylogram":

        radii = tree.depths(
            unit_branch_lengths=False
        )

        max_tip_radius = max(
            radii[tip]
            for tip in tips
        )

        ring_radius = (
            max_tip_radius
            + max_tip_radius * 0.025
        )

        ring_width = max(
            PHYLOGRAM_RING_WIDTH,
            max_tip_radius * 0.060
        )

        sample_radius = (
            ring_radius
            + ring_width
            + max_tip_radius * 0.025
        )

        outer_limit = (
            sample_radius
            + max_tip_radius * 0.28
        )

    elif mode == "cladogram":

        max_height = max(
            height.values()
        )

        radii = {}

        for node in tree.find_clades():

            radii[node] = (
                0.08
                + 0.92
                * (
                    1
                    - height[node] / max_height
                )
            )

        radii[tree.root] = 0.0

        ring_radius = 1.025

        ring_width = (
            CLADOGRAM_RING_WIDTH
        )

        sample_radius = (
            ring_radius
            + ring_width
            + 0.025
        )

        outer_limit = 1.42

    else:

        raise ValueError(mode)

    # ========================================================
    # FIGURE
    # ========================================================

    fig = plt.figure(
        figsize=(FIGSIZE, FIGSIZE),
        facecolor="white"
    )

    ax = fig.add_subplot(
        111,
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
    # BRANCH COLOR
    # ========================================================

    def branch_color(node):

        groups = below[node]

        if len(groups) == 1:

            species = next(
                iter(groups)
            )

            return COLORS[species]

        return "#40454A"

    # ========================================================
    # DRAW TREE BRANCHES
    # ========================================================

    for node in tree.find_clades(order="preorder"):

        if node.is_terminal():
            continue

        children = node.clades

        if not children:
            continue

        child_angles = [
            theta[child]
            for child in children
        ]

        start = min(child_angles)
        end = max(child_angles)

        arc = np.linspace(
            start,
            end,
            max(
                20,
                int(abs(end - start) * 300)
            )
        )

        ax.plot(
            arc,
            np.full(
                len(arc),
                radii[node]
            ),
            color=branch_color(node),
            linewidth=BRANCH_WIDTH,
            zorder=3
        )

        for child in children:

            ax.plot(
                [
                    theta[child],
                    theta[child]
                ],
                [
                    radii[node],
                    radii[child]
                ],
                color=branch_color(child),
                linewidth=BRANCH_WIDTH,
                zorder=3
            )

    # ========================================================
    # GUIDE LINES
    # ========================================================

    for tip in tips:

        if radii[tip] < ring_radius:

            ax.plot(
                [
                    theta[tip],
                    theta[tip]
                ],
                [
                    radii[tip],
                    ring_radius
                ],
                color=GUIDE_COLOR,
                linewidth=GUIDE_WIDTH,
                linestyle=(0, (1.3, 2.5)),
                zorder=1
            )

    # ========================================================
    # CONTINUOUS SPECIES COLOR BANDS
    # ========================================================

    runs = tip_runs(
        tips,
        classification
    )

    for species, first, last in runs:

        number_of_tips = last - first + 1

        middle = (
            first + last + 1
        ) * step / 2.0

        band_width = (
            number_of_tips * step
        )

        # Draw colored band
        ax.bar(
            middle,
            ring_width,
            bottom=ring_radius,
            width=band_width,
            align="center",
            color=COLORS[species],
            edgecolor="white",
            linewidth=BAND_SEPARATOR_WIDTH,
            zorder=5
        )

        if species not in SHOW_BAND_LABEL:
            continue

        text_radius = (
            ring_radius
            + ring_width / 2.0
        )

        # ====================================================
        # SPECIES NAME INSIDE BAND — ROTATED
        # ====================================================

        if "P. primaurelia - Clade" in species:

            this_font = PRIMAURELIA_FONT

        else:

            this_font = SPECIES_FONT

        # Calculate tangential text rotation
        text_rotation = band_text_rotation(
            middle
        )

        ax.text(
            middle,
            text_radius,
            species,

            fontsize=this_font,
            fontweight="bold",
            fontstyle="normal",
            fontfamily="DejaVu Sans",
            color="black",

            # Rotated according to circle position
            rotation=text_rotation,
            rotation_mode="anchor",

            ha="center",
            va="center",

            clip_on=False,
            zorder=20
        )

    # ========================================================
    # INDIVIDUAL SAMPLE NAMES OUTSIDE BAND
    # ========================================================

    for tip in tips:

        angle = theta[tip]

        rotation, ha = sample_label_rotation(
            angle
        )

        species = classification[tip]

        ax.text(
            angle,
            sample_radius,
            pretty_sample(tip.name),

            fontsize=SAMPLE_FONT,
            color=COLORS[species],

            rotation=rotation,
            rotation_mode="anchor",

            ha=ha,
            va="center",

            clip_on=False,
            zorder=10
        )

    # ========================================================
    # BOOTSTRAP LABELS
    # ========================================================

    for species, bootstrap in bootstrap_values.items():

        if species not in crowns:
            continue

        crown = crowns[species]

        parent = parents[crown]

        if parent is None:
            continue

        position = (
            radii[parent]
            + radii[crown]
        ) / 2.0

        ax.text(
            theta[crown],
            position,
            f"{bootstrap:g}",

            fontsize=BOOTSTRAP_FONT,
            fontweight="bold",
            color="#111111",

            ha="center",
            va="center",

            zorder=30,

            bbox={
                "boxstyle": "round,pad=0.10",
                "facecolor": "white",
                "edgecolor": "none",
                "alpha": 0.94
            }
        )

    # ========================================================
    # TITLE
    # ========================================================

    fig.text(
        0.50,
        0.975,
        "Paramecium COX1 phylogeny",
        fontsize=23,
        fontweight="bold",
        ha="center"
    )

    subtitle = (
        "Original RAxML branch lengths"
        if mode == "phylogram"
        else "Circular cladogram"
    )

    fig.text(
        0.50,
        0.952,
        subtitle,
        fontsize=14,
        ha="center"
    )

    # ========================================================
    # LEGEND — LARGE, ITALIC, MOVED RIGHT
    # ========================================================

    counts = Counter(
        classification.values()
    )

    handles = []

    for species in ORDER:

        if counts[species] == 0:
            continue

        handles.append(
            Patch(
                facecolor=COLORS[species],
                edgecolor="none",
                label=(
                    f"{species} "
                    f"(n={counts[species]})"
                )
            )
        )

    legend = fig.legend(
        handles=handles,
        title="Species",

        loc="upper right",

        bbox_to_anchor=(
            LEGEND_X,
            LEGEND_Y
        ),

        frameon=False,

        fontsize=LEGEND_FONT,
        title_fontsize=LEGEND_TITLE_FONT,

        handlelength=LEGEND_HANDLE_LENGTH,
        handleheight=LEGEND_HANDLE_HEIGHT,

        labelspacing=LEGEND_LABEL_SPACING,
        handletextpad=0.8
    )

    # Make legend species names italic
    for text in legend.get_texts():

        text.set_fontstyle("italic")

    # ========================================================
    # SAVE FIGURES
    # ========================================================

    output = (
        f"{output_prefix}_{mode}"
    )

    for extension in (
        "png",
        "pdf",
        "svg"
    ):

        fig.savefig(
            f"{output}.{extension}",
            dpi=300,
            bbox_inches="tight",
            pad_inches=0.20
        )

    plt.close(fig)

    print(
        "Saved:",
        output
    )


# ============================================================
# MAIN
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--tree",
        default=TREE_DEFAULT
    )

    parser.add_argument(
        "--out",
        default=OUTPUT_DEFAULT
    )

    args = parser.parse_args()

    # ========================================================
    # LOAD TREE
    # ========================================================

    tree = Phylo.read(
        args.tree,
        "newick"
    )

    # ========================================================
    # RENAME BRAZIL P11
    # ========================================================

    for tip in tree.get_terminals():

        if tip.name == "Brazil_P11__primaurelia":

            tip.name = (
                "Brazil_P11_octaurelia"
            )

    original_names = {
        tip.name
        for tip in tree.get_terminals()
    }

    if len(original_names) != len(
        tree.get_terminals()
    ):

        raise ValueError(
            "Duplicate tip names found."
        )

    # ========================================================
    # REMOVE EXCLUDED TIPS
    # ========================================================

    missing_exclusions = (
        EXCLUDE_TIPS - original_names
    )

    if missing_exclusions:

        raise ValueError(
            "Excluded tips missing: "
            f"{sorted(missing_exclusions)}"
        )

    for tip in list(
        tree.get_terminals()
    ):

        if tip.name in EXCLUDE_TIPS:

            tree.prune(tip)

    # ========================================================
    # STORE ORIGINAL UNROOTED SUPPORT
    # ========================================================

    split_support, all_names = get_split_support(
        tree
    )

    # ========================================================
    # CHECK OUTGROUP
    # ========================================================

    current_names = {
        tip.name
        for tip in tree.get_terminals()
    }

    if not OUTGROUP_TIPS <= current_names:

        raise ValueError(
            "Missing outgroup tips."
        )

    outtips = [
        tip
        for tip in tree.get_terminals()
        if tip.name in OUTGROUP_TIPS
    ]

    outclade = tree.common_ancestor(
        outtips
    )

    if {
        tip.name
        for tip in outclade.get_terminals()
    } != OUTGROUP_TIPS:

        raise ValueError(
            "The P. caudatum outgroup "
            "is not exclusive."
        )

    # ========================================================
    # ROOT USING P. CAUDATUM
    # ========================================================

    original_stem = float(
        outclade.branch_length or 0.0
    )

    if original_stem <= 0:

        raise ValueError(
            "Outgroup stem has no positive branch length."
        )

    tree.root_with_outgroup(
        outclade,
        outgroup_branch_length=original_stem / 2.0
    )

    # ========================================================
    # IDENTIFY REVERSED PRIMAURELIA CLADES
    # ========================================================

    primaurelia_assignments = (
        identify_primaurelia_clades(tree)
    )

    # ========================================================
    # CLASSIFY TIPS
    # ========================================================

    classification = {

        tip: primaurelia_assignments.get(
            tip,
            species_of(tip.name)
        )

        for tip in tree.get_terminals()
    }

    observed = set(
        classification.values()
    )

    if observed != set(ORDER):

        raise ValueError(
            "Species mismatch: "
            f"{observed.symmetric_difference(set(ORDER))}"
        )

    # ========================================================
    # ROTATE FOR DISPLAY ORDER
    # ========================================================

    rotate_for_order(
        tree,
        classification
    )

    # ========================================================
    # PLACE CAUDATUM FIRST
    # ========================================================

    outclade = tree.common_ancestor(
        outtips
    )

    tree.root.clades.sort(
        key=lambda child:
            0 if child is outclade else 1
    )

    tips = tree.get_terminals()

    # ========================================================
    # TOPOLOGY DATA
    # ========================================================

    parents, below, height = topology_data(
        tree,
        classification
    )

    # ========================================================
    # BOOTSTRAPS
    # ========================================================

    bootstrap_values, bootstrap_rows = (
        species_bootstraps(
            tips,
            classification,
            split_support,
            all_names
        )
    )

    crowns = species_crown_nodes(
        tree,
        tips,
        classification
    )

    # ========================================================
    # PRINT RESULTS
    # ========================================================

    print("\n========================================")
    print("SPECIES / CLADE BOOTSTRAPS")
    print("========================================")

    for species, number, status, bootstrap in bootstrap_rows:

        print(
            f"{species:32s} "
            f"n={number:3d} "
            f"BS={bootstrap or '-':>4s} "
            f"{status}"
        )

    # ========================================================
    # SAVE BOOTSTRAP TABLE
    # ========================================================

    with open(
        f"{args.out}_species_bootstrap.csv",
        "w",
        newline=""
    ) as f:

        writer = csv.writer(f)

        writer.writerow([
            "species",
            "n_samples",
            "status",
            "bootstrap"
        ])

        writer.writerows(
            bootstrap_rows
        )

    # ========================================================
    # SAVE ROOTED TREE
    # ========================================================

    Phylo.write(
        tree,
        f"{args.out}_rooted_original_lengths.treefile",
        "newick"
    )

    # ========================================================
    # GENERATE PHYLOGRAM AND CLADOGRAM
    # ========================================================

    for mode in (
        "phylogram",
        "cladogram"
    ):

        draw_tree(
            tree,
            mode,
            tips,
            classification,
            parents,
            below,
            height,
            bootstrap_values,
            crowns,
            args.out
        )

    print("\n========================================")
    print("COMPLETE")
    print("========================================")


if __name__ == "__main__":
    main()
