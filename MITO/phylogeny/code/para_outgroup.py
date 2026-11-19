# #!/usr/bin/env python3
#
# """
# Circular COX1 phylogeny with continuous species color bands.
#
# INPUT
# -----
# cox1_outgroup.raxml.support
#
# FEATURES
# --------
# 1. Remove all P. sexaurelia.
# 2. Root with Tetrahymena.
# 3. Bursaria samples divided into:
#        P. tritobursaria
#        P. protobursaria
# 4. BB1 = P. protobursaria.
# 5. Rename Multimicronucleatum_M04 to Multimicronucleatum_M04_fokini and treat it as P. fokini.
# 6. Rotate branches ONLY for display.
# 7. Keep individual sample names.
# 8. Draw ONE continuous colored band per species.
# 9. Put species names INSIDE colored bands.
# 10. Species names are black and bold.
# 11. Tetrahymena retains a gray band but its species name
#     is NOT printed inside the band.
# 12. Show one bootstrap for the largest pure clade of each species.
# 13. Produce:
#        phylogram = original RAxML branch lengths
#        cladogram = topology only / equal terminal radius
#
# Topology is NOT changed by branch rotations.
# """
#
#
# # ============================================================
# # IMPORTS
# # ============================================================
#
# from Bio import Phylo
#
# import matplotlib
# matplotlib.use("Agg")
#
# import matplotlib.pyplot as plt
# from matplotlib.patches import Patch
#
# import numpy as np
#
# from collections import Counter
#
#
# # ============================================================
# # INPUT / OUTPUT
# # ============================================================
#
# INPUT_TREE = "cox1_outgroup.raxml.support"
#
# OUTPUT_TREE = (
#     "cox1_outgroup_no_sexaurelia_rooted.raxml.support"
# )
#
# OUTPUT_PREFIX = (
#     "cox1_outgroup_species_band"
# )
#
#
# # ============================================================
# # FIGURE SETTINGS
# # ============================================================
#
# SPECIES_FONT = 18
#
# FIGSIZE = 27
#
# SAMPLE_FONT = 12
#
# BOOTSTRAP_FONT = 12
#
# BRANCH_WIDTH = 0.95
#
# GUIDE_COLOR = "#E2E5E8"
#
# GUIDE_WIDTH = 0.30
#
#
# # ============================================================
# # SPECIES BAND SETTINGS
# # ============================================================
#
# PHYLOGRAM_RING_WIDTH = 0.060
#
# CLADOGRAM_RING_WIDTH = 0.080
#
# BAND_SEPARATOR_WIDTH = 1.6
#
#
# # ============================================================
# # TRITOBURSARIA
# # ============================================================
#
# TRITOBURSARIA = {
#
#     "Yad1g1N__bursaria",
#
#     "Pburs",
#
#     "MW_46__bursaria",
#
#     "RL13-_4a_B__bursaria",
#
#     "WC9-1b__bursaria",
#
#     "RL14-_9b_B__bursaria",
#
#     "RL13-_18a_B__bursaria",
#
#     "RL14-15b-B__bursaria",
#
#     "RL15-14b-B__bursaria",
# }
#
#
# # ============================================================
# # COLORS
# # ============================================================
#
# COLORS = {
#
#     "Tetrahymena":
#         "#555555",
#
#     "P. tritobursaria":
#         "#8E44AD",
#
#     "P. protobursaria":
#         "#D58A3A",
#
#     "P. multimicronucleatum":
#         "#5579B8",
#
#     "P. fokini":
#         "#B54A9C",
#
#     "P. caudatum":
#         "#E85B4A",
#
#     "Unknown":
#         "#888888",
# }
#
#
# # ============================================================
# # DISPLAY ORDER
# # ============================================================
#
# GROUP_ORDER = [
#
#     "Tetrahymena",
#
#     "P. tritobursaria",
#
#     "P. protobursaria",
#
#     "P. multimicronucleatum",
#
#     "P. fokini",
#
#     "P. caudatum",
# ]
#
#
# # ============================================================
# # CLASSIFY EACH TIP
# # ============================================================
#
# def species_of(name):
#
#     if not name:
#         return "Unknown"
#
#     low = name.lower()
#
#
#     # --------------------------------------------------------
#     # SPECIAL CASE: M04 IS P. FOKINI
#     # --------------------------------------------------------
#
#     if low in {
#         "multimicronucleatum_m04",
#         "multimicronucleatum_m04_fokini",
#     }:
#
#         return "P. fokini"
#
#
#     # --------------------------------------------------------
#     # TRITOBURSARIA
#     # --------------------------------------------------------
#
#     if name in TRITOBURSARIA:
#
#         return "P. tritobursaria"
#
#
#     # --------------------------------------------------------
#     # ALL OTHER BURSARIA = PROTOBURSARIA
#     # --------------------------------------------------------
#
#     if (
#         "bursaria" in low
#         or low == "pburs"
#     ):
#
#         return "P. protobursaria"
#
#
#     # --------------------------------------------------------
#     # TETRAHYMENA
#     # --------------------------------------------------------
#
#     if "tetrahymena" in low:
#
#         return "Tetrahymena"
#
#
#     # --------------------------------------------------------
#     # FOKINI
#     # --------------------------------------------------------
#
#     if (
#         "pfoki" in low
#         or "fokini" in low
#     ):
#
#         return "P. fokini"
#
#
#     # --------------------------------------------------------
#     # MULTIMICRONUCLEATUM
#     # --------------------------------------------------------
#
#     if (
#         "multimicronucleatum" in low
#         or "pmulti" in low
#         or low == "pmult"
#     ):
#
#         return "P. multimicronucleatum"
#
#
#     # --------------------------------------------------------
#     # CAUDATUM
#     # --------------------------------------------------------
#
#     if (
#         "caudatum" in low
#         or low == "pcaud"
#     ):
#
#         return "P. caudatum"
#
#
#     return "Unknown"
#
#
# # ============================================================
# # LOAD TREE
# # ============================================================
#
# tree = Phylo.read(
#     INPUT_TREE,
#     "newick"
# )
#
#
# # ============================================================
# # RENAME SPECIAL SAMPLE
# # Multimicronucleatum_M04 is treated as P. fokini
# # ============================================================
#
# for tip in tree.get_terminals():
#
#     original_name = tip.name or ""
#
#     if original_name.lower() == "multimicronucleatum_m04":
#
#         tip.name = "multimicronucleatum_M04_fokini"
#
#         print(
#             "Renamed special sample:",
#             original_name,
#             "->",
#             tip.name
#         )
#
#
# print(
#     "Original tips:",
#     len(
#         tree.get_terminals()
#     )
# )
#
#
# # ============================================================
# # REMOVE SEXAURELIA
# # ============================================================
#
# remove = []
#
#
# for tip in tree.get_terminals():
#
#     name = tip.name or ""
#
#     if (
#         name == "Psexa"
#         or "sexaurelia" in name.lower()
#     ):
#
#         remove.append(
#             tip
#         )
#
#
# print(
#     "\nRemoving sexaurelia:"
# )
#
#
# for tip in remove:
#
#     print(
#         " ",
#         tip.name
#     )
#
#
# for tip in remove:
#
#     tree.prune(
#         tip
#     )
#
#
# print(
#     "\nRemaining:",
#     len(
#         tree.get_terminals()
#     )
# )
#
#
# # ============================================================
# # ROOT USING TETRAHYMENA
# # ============================================================
#
# tetrahymena = [
#
#     tip
#
#     for tip in tree.get_terminals()
#
#     if species_of(
#         tip.name
#     ) == "Tetrahymena"
# ]
#
#
# if len(
#     tetrahymena
# ) != 1:
#
#     raise ValueError(
#
#         f"Expected one Tetrahymena; "
#         f"found {len(tetrahymena)}"
#     )
#
#
# tree.root_with_outgroup(
#     tetrahymena[0]
# )
#
#
# # ============================================================
# # CLASSIFY TIPS
# # ============================================================
#
# tips = tree.get_terminals()
#
#
# classification = {
#
#     tip:
#         species_of(
#             tip.name
#         )
#
#     for tip in tips
# }
#
#
# # ============================================================
# # CHECK BB1
# # ============================================================
#
# bb1 = [
#
#     tip
#
#     for tip in tips
#
#     if tip.name == "BB1__bursaria"
# ]
#
#
# if bb1:
#
#     print(
#
#         "\nBB1 assignment:",
#
#         bb1[0].name,
#
#         "->",
#
#         classification[
#             bb1[0]
#         ]
#     )
#
#
# # ============================================================
# # UNKNOWN CHECK
# # ============================================================
#
# unknown = [
#
#     tip.name
#
#     for tip in tips
#
#     if classification[
#         tip
#     ] == "Unknown"
# ]
#
#
# if unknown:
#
#     print(
#         "\nWARNING: Unknown classifications:"
#     )
#
#     for x in unknown:
#
#         print(
#             " ",
#             x
#         )
#
#
# # ============================================================
# # ROTATE TREE FOR DISPLAY ORDER
# #
# # DOES NOT CHANGE TOPOLOGY
# # ============================================================
#
# rank = {
#
#     species:
#         i
#
#     for i, species
#     in enumerate(
#         GROUP_ORDER
#     )
# }
#
#
# def descendant_ranks(node):
#
#     return [
#
#         rank.get(
#
#             classification[
#                 tip
#             ],
#
#             999
#         )
#
#         for tip
#         in node.get_terminals()
#     ]
#
#
# def orient_tree(node):
#
#     for child in node.clades:
#
#         orient_tree(
#             child
#         )
#
#
#     node.clades.sort(
#
#         key=lambda child: (
#
#             min(
#                 descendant_ranks(
#                     child
#                 )
#             ),
#
#             max(
#                 descendant_ranks(
#                     child
#                 )
#             )
#         )
#     )
#
#
# orient_tree(
#     tree.root
# )
#
#
# # ============================================================
# # REBUILD TIPS AFTER ROTATION
# # ============================================================
#
# tips = tree.get_terminals()
#
#
# classification = {
#
#     tip:
#         species_of(
#             tip.name
#         )
#
#     for tip in tips
# }
#
#
# # ============================================================
# # COUNTS
# # ============================================================
#
# counts = Counter(
#     classification.values()
# )
#
#
# print(
#     "\n========================================"
# )
#
# print(
#     "SPECIES COUNTS"
# )
#
# print(
#     "========================================"
# )
#
#
# for species in GROUP_ORDER:
#
#     print(
#
#         f"{species:28s}"
#
#         f"{counts[species]:4d}"
#     )
#
#
# # ============================================================
# # WRITE ROOTED / ROTATED TREE
# # ============================================================
#
# Phylo.write(
#
#     tree,
#
#     OUTPUT_TREE,
#
#     "newick"
# )
#
#
# # ============================================================
# # PARENT LOOKUP
# # ============================================================
#
# parents = {
#
#     tree.root:
#         None
# }
#
#
# for node in tree.find_clades(
#     order="preorder"
# ):
#
#     for child in node.clades:
#
#         parents[
#             child
#         ] = node
#
#
# # ============================================================
# # DESCENDANT SPECIES SET
# # ============================================================
#
# below = {}
#
#
# for node in tree.find_clades(
#     order="postorder"
# ):
#
#     if node.is_terminal():
#
#         below[
#             node
#         ] = {
#
#             classification[
#                 node
#             ]
#         }
#
#     else:
#
#         below[
#             node
#         ] = set().union(
#
#             *[
#
#                 below[
#                     child
#                 ]
#
#                 for child
#                 in node.clades
#             ]
#         )
#
#
# # ============================================================
# # NODE HEIGHT
# # ============================================================
#
# height = {}
#
#
# for node in tree.find_clades(
#     order="postorder"
# ):
#
#     if node.is_terminal():
#
#         height[
#             node
#         ] = 0
#
#     else:
#
#         height[
#             node
#         ] = (
#
#             1
#
#             + max(
#
#                 height[
#                     child
#                 ]
#
#                 for child
#                 in node.clades
#             )
#         )
#
#
# # ============================================================
# # FIND LARGEST PURE CLADE FOR EACH SPECIES
# # ============================================================
#
# def largest_pure_species_clade(
#     species
# ):
#
#     candidates = []
#
#
#     for node in tree.find_clades():
#
#         if node.is_terminal():
#
#             continue
#
#
#         descendants = (
#             node.get_terminals()
#         )
#
#
#         if not descendants:
#
#             continue
#
#
#         groups = {
#
#             classification[
#                 x
#             ]
#
#             for x
#             in descendants
#         }
#
#
#         if groups == {
#             species
#         }:
#
#             candidates.append(
#
#                 (
#                     len(
#                         descendants
#                     ),
#
#                     node
#                 )
#             )
#
#
#     if not candidates:
#
#         return None
#
#
#     candidates.sort(
#
#         key=lambda x:
#             x[0],
#
#         reverse=True
#     )
#
#
#     return candidates[0]
#
#
# # ============================================================
# # MAIN SPECIES BOOTSTRAPS
# # ============================================================
#
# species_crowns = {}
#
#
# print(
#     "\n========================================"
# )
#
# print(
#     "MAIN PURE SPECIES-CLADE BOOTSTRAPS"
# )
#
# print(
#     "========================================"
# )
#
#
# for species in GROUP_ORDER:
#
#     result = (
#         largest_pure_species_clade(
#             species
#         )
#     )
#
#
#     if result is None:
#
#         print(
#
#             f"{species:28s}"
#             " no multi-tip pure clade"
#         )
#
#         continue
#
#
#     n_members, crown = result
#
#
#     species_crowns[
#         species
#     ] = crown
#
#
#     if crown.confidence is None:
#
#         bs = "NA"
#
#     else:
#
#         bs = (
#             f"{float(crown.confidence):g}"
#         )
#
#
#     print(
#
#         f"{species:28s}"
#
#         f" n={n_members:3d}"
#
#         f" bootstrap={bs}"
#     )
#
#
# # ============================================================
# # TIP ORDER
# # ============================================================
#
# tips = tree.get_terminals()
#
#
# n_tips = len(
#     tips
# )
#
#
# tip_index = {
#
#     tip:
#         i
#
#     for i, tip
#     in enumerate(
#         tips
#     )
# }
#
#
# # ============================================================
# # CIRCULAR ANGLES
# # ============================================================
#
# step = (
#
#     2.0
#
#     * np.pi
#
#     / n_tips
# )
#
#
# theta = {}
#
#
# for tip in tips:
#
#     theta[
#         tip
#     ] = (
#
#         tip_index[
#             tip
#         ]
#
#         + 0.5
#
#     ) * step
#
#
# # ============================================================
# # INTERNAL NODE ANGLES
# # ============================================================
#
# indices_below = {}
#
#
# for node in tree.find_clades(
#     order="postorder"
# ):
#
#     if node.is_terminal():
#
#         indices_below[
#             node
#         ] = [
#
#             tip_index[
#                 node
#             ]
#         ]
#
#     else:
#
#         values = []
#
#
#         for child in node.clades:
#
#             values.extend(
#
#                 indices_below[
#                     child
#                 ]
#             )
#
#
#         indices_below[
#             node
#         ] = values
#
#
#         theta[
#             node
#         ] = (
#
#             min(
#                 values
#             )
#
#             + max(
#                 values
#             )
#
#             + 1
#
#         ) * step / 2.0
#
#
# # ============================================================
# # BRANCH COLOR
# # ============================================================
#
# def branch_color(
#     node
# ):
#
#     groups = below[
#         node
#     ]
#
#
#     if len(
#         groups
#     ) == 1:
#
#         group = next(
#             iter(
#                 groups
#             )
#         )
#
#
#         return COLORS.get(
#
#             group,
#
#             "#555555"
#         )
#
#
#     return "#40454A"
#
#
# # ============================================================
# # SAMPLE LABEL ROTATION
# # ============================================================
#
# def label_rotation(
#     angle
# ):
#
#     degree = np.degrees(
#         angle
#     )
#
#
#     rotation = (
#
#         90
#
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
#         horizontal = (
#             "right"
#         )
#
#     else:
#
#         horizontal = (
#             "left"
#         )
#
#
#     return (
#
#         rotation,
#
#         horizontal
#     )
#
#
# # ============================================================
# # SPECIES BAND TEXT ROTATION
# # ============================================================
#
# def band_text_rotation(
#     angle
# ):
#
#     degree = (
#
#         np.degrees(
#             angle
#         )
#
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
# # IDENTIFY CONTIGUOUS SPECIES RUNS
# # ============================================================
#
# def species_runs():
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
# # PRETTY SAMPLE NAME
# # ============================================================
#
# def pretty_sample(
#     name
# ):
#
#     # Keep the requested renamed sample exactly visible in the figure.
#     if name == "multimicronucleatum_M04_fokini":
#         return name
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
# # ADDITIONAL BOOTSTRAP NODES
# # ============================================================
#
# def pure_clades_for_species(species):
#     """Return maximal pure clades for a species (including singleton tips)."""
#     candidates = []
#     for node in tree.find_clades(order="preorder"):
#         desc = node.get_terminals()
#         if not desc:
#             continue
#         groups = {classification[x] for x in desc}
#         if groups != {species}:
#             continue
#
#         parent = parents.get(node)
#         # Keep only maximal pure clades: parent is not pure for same species.
#         if parent is not None:
#             pdesc = parent.get_terminals()
#             pgroups = {classification[x] for x in pdesc}
#             if pgroups == {species}:
#                 continue
#         candidates.append(node)
#     return candidates
#
#
# def mrca_of_species_pair(species_a, species_b):
#     """MRCA of all tips belonging to the two named species."""
#     members = [
#         tip for tip in tips
#         if classification[tip] in {species_a, species_b}
#     ]
#     if len(members) < 2:
#         return None
#     return tree.common_ancestor(members)
#
#
# def node_bootstrap(node):
#     if node is None or node.confidence is None:
#         return None
#     return float(node.confidence)
#
#
# # Split nodes requested by user.
# additional_bootstrap_nodes = []
#
# # 1) Tritobursaria / protobursaria split
# node = mrca_of_species_pair("P. tritobursaria", "P. protobursaria")
# if node is not None:
#     additional_bootstrap_nodes.append((
#         "tritobursaria-protobursaria split",
#         node,
#     ))
#
# # 2) Multimicronucleatum / fokini split
# node = mrca_of_species_pair("P. multimicronucleatum", "P. fokini")
# if node is not None:
#     additional_bootstrap_nodes.append((
#         "multimicronucleatum-fokini split",
#         node,
#     ))
#
# # 3) TWO MAJOR CAUDATUM CLADES
# #
# # The uploaded tree contains one overall P. caudatum crown. Inside it, the
# # major split is a node whose two daughter clades contain 37 and 28 caudatum
# # samples. We identify that split generically instead of hard-coding names.
# # The bootstrap printed for each caudatum clade is the confidence on the
# # daughter node defining that clade.
#
# def two_major_subclades(species):
#     """Find the largest internal bifurcation into two sizeable pure clades."""
#
#     candidates = []
#
#     for node in tree.find_clades(order="preorder"):
#
#         if node.is_terminal() or len(node.clades) != 2:
#             continue
#
#         child1, child2 = node.clades
#         d1 = child1.get_terminals()
#         d2 = child2.get_terminals()
#
#         if len(d1) < 2 or len(d2) < 2:
#             continue
#
#         g1 = {classification[x] for x in d1}
#         g2 = {classification[x] for x in d2}
#
#         if g1 != {species} or g2 != {species}:
#             continue
#
#         total = len(d1) + len(d2)
#         balance = min(len(d1), len(d2))
#
#         candidates.append((total, balance, child1, child2))
#
#     if not candidates:
#         return []
#
#     candidates.sort(
#         key=lambda x: (x[0], x[1]),
#         reverse=True,
#     )
#
#     _, _, child1, child2 = candidates[0]
#
#     # Larger clade first only for reproducible naming.
#     result = sorted(
#         [child1, child2],
#         key=lambda n: len(n.get_terminals()),
#         reverse=True,
#     )
#
#     return result
#
#
# caudatum_major_clades = two_major_subclades("P. caudatum")
#
# for idx, node in enumerate(caudatum_major_clades, start=1):
#
#     additional_bootstrap_nodes.append((
#         f"caudatum clade {idx}",
#         node,
#     ))
#
# print("\n========================================")
# print("ADDITIONAL REQUESTED BOOTSTRAPS")
# print("========================================")
# for label, node in additional_bootstrap_nodes:
#     bs = node_bootstrap(node)
#     n = len(node.get_terminals()) if node is not None else 0
#     print(f"{label:38s} n={n:3d} bootstrap={'NA' if bs is None else f'{bs:g}'}")
#
#
# # ============================================================
# # DRAW TREE
# # ============================================================
#
# def draw_tree(
#     mode
# ):
#
#
#     # ========================================================
#     # RADIAL POSITION
#     # ========================================================
#
#     if mode == "phylogram":
#
#
#         # ----------------------------------------------------
#         # ORIGINAL RAxML BRANCH LENGTHS
#         # ----------------------------------------------------
#
#         radius = tree.depths(
#             unit_branch_lengths=False
#         )
#
#
#         if max(
#             radius.values()
#         ) == 0:
#
#             raise ValueError(
#                 "No branch lengths found."
#             )
#
#
#         max_tip_radius = max(
#
#             radius[
#                 tip
#             ]
#
#             for tip
#             in tips
#         )
#
#
#         # ----------------------------------------------------
#         # SPECIES BAND
#         # ----------------------------------------------------
#
#         ring_radius = (
#
#             max_tip_radius
#
#             + max_tip_radius * 0.025
#         )
#
#
#         ring_width = max(
#
#             PHYLOGRAM_RING_WIDTH,
#
#             max_tip_radius * 0.055
#         )
#
#
#         # ----------------------------------------------------
#         # SAMPLE NAMES OUTSIDE BAND
#         # ----------------------------------------------------
#
#         sample_radius = (
#
#             ring_radius
#
#             + ring_width
#
#             + max_tip_radius * 0.025
#         )
#
#
#         # ----------------------------------------------------
#         # OUTER LIMIT
#         # ----------------------------------------------------
#
#         outer_limit = (
#
#             sample_radius
#
#             + max_tip_radius * 0.22
#         )
#
#
#     elif mode == "cladogram":
#
#
#         # ----------------------------------------------------
#         # TOPOLOGY-ONLY RADIAL DEPTH
#         # ----------------------------------------------------
#
#         max_height = max(
#             height.values()
#         )
#
#
#         radius = {}
#
#
#         for node in tree.find_clades():
#
#             radius[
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
#         radius[
#             tree.root
#         ] = 0.0
#
#
#         max_tip_radius = 1.0
#
#
#         # ----------------------------------------------------
#         # SPECIES BAND
#         # ----------------------------------------------------
#
#         ring_radius = 1.025
#
#
#         ring_width = (
#             CLADOGRAM_RING_WIDTH
#         )
#
#
#         # ----------------------------------------------------
#         # SAMPLE NAMES OUTSIDE BAND
#         # ----------------------------------------------------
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
#         # ----------------------------------------------------
#         # OUTER LIMIT
#         # ----------------------------------------------------
#
#         outer_limit = 1.35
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
#     # DRAW TREE BRANCHES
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
#                     * 250
#                 )
#             )
#         )
#
#
#         # ----------------------------------------------------
#         # CIRCULAR CONNECTOR
#         # ----------------------------------------------------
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
#                 radius[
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
#         # ----------------------------------------------------
#         # RADIAL BRANCHES
#         # ----------------------------------------------------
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
#                     radius[
#                         node
#                     ],
#
#                     radius[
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
#     # LIGHT GUIDE LINES
#     # ========================================================
#
#     for tip in tips:
#
#         if (
#             radius[
#                 tip
#             ]
#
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
#                     radius[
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
#     # ========================================================
#
#     runs = (
#         species_runs()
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
#         # ----------------------------------------------------
#         # NUMBER OF TIPS
#         # ----------------------------------------------------
#
#         number_of_tips = (
#
#             last
#             - first
#             + 1
#         )
#
#
#         # ----------------------------------------------------
#         # MIDPOINT
#         # ----------------------------------------------------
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
#         # ----------------------------------------------------
#         # BAND WIDTH
#         # ----------------------------------------------------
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
#         # DRAW BAND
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
#             color=COLORS.get(
#                 species,
#                 "#999999"
#             ),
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
#         # DO NOT PRINT TETRAHYMENA SPECIES NAME
#         # ----------------------------------------------------
#
#         if species == "Tetrahymena":
#
#             continue
#
#
#         # ----------------------------------------------------
#         # TEXT POSITION
#         # ----------------------------------------------------
#
#         text_radius = (
#
#             ring_radius
#
#             + ring_width / 2.0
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
#         # SPECIES NAME
#         # ----------------------------------------------------
#
#         ax.text(
#
#             middle,
#
#             text_radius,
#
#             species,
#
#             fontsize=SPECIES_FONT,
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
#     # INDIVIDUAL SAMPLE NAMES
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
#             label_rotation(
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
#             color=COLORS.get(
#                 species,
#                 "#222222"
#             ),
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
#             zorder=8
#         )
#
#
#     # ========================================================
#     # MAIN SPECIES BOOTSTRAPS
#     # ========================================================
#
#     for (
#         species,
#         crown
#     ) in species_crowns.items():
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
#         if crown.confidence is None:
#
#             continue
#
#
#         bootstrap = float(
#             crown.confidence
#         )
#
#
#         position = (
#
#             radius[
#                 parent
#             ]
#
#             + radius[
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
#     # ADDITIONAL REQUESTED BOOTSTRAPS
#     # ========================================================
#
#     # Avoid drawing the same node twice if it already has a species-crown label.
#     already_labeled = set(species_crowns.values())
#
#     for label, node in additional_bootstrap_nodes:
#
#         if node is None:
#             continue
#
#         if node in already_labeled:
#             continue
#
#         if node.confidence is None:
#             continue
#
#         parent = parents.get(node)
#
#         # For an internal node, place the bootstrap along the incoming branch.
#         if parent is not None:
#             position = (
#                 radius[parent]
#                 + radius[node]
#             ) / 2.0
#         else:
#             position = radius[node]
#
#         bootstrap = float(node.confidence)
#
#         ax.text(
#             theta[node],
#             position,
#             f"{bootstrap:g}",
#             fontsize=BOOTSTRAP_FONT,
#             fontweight="bold",
#             color="#111111",
#             ha="center",
#             va="center",
#             zorder=31,
#             bbox={
#                 "boxstyle": "round,pad=0.10",
#                 "facecolor": "white",
#                 "edgecolor": "none",
#                 "alpha": 0.94,
#             },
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
#     # ========================================================
#
#     legend_handles = []
#
#
#     for species in GROUP_ORDER:
#
#
#         if counts[
#             species
#         ] == 0:
#
#             continue
#
#
#         legend_handles.append(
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
#         handles=legend_handles,
#
#         title="Species",
#
#         loc="upper right",
#
#         bbox_to_anchor=(
#             0.98,
#             0.91
#         ),
#
#         frameon=False,
#
#         fontsize=11.5,
#
#         title_fontsize=14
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
#         f"{OUTPUT_PREFIX}_{mode}"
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
# # GENERATE BOTH
# # ============================================================
#
# draw_tree(
#     "phylogram"
# )
#
#
# draw_tree(
#     "cladogram"
# )
#
#
# # ============================================================
# # FINAL OUTPUT
# # ============================================================
#
# print(
#     "\n========================================"
# )
#
# print(
#     "COMPLETE"
# )
#
# print(
#     "========================================"
# )
#
#
# print(
#     "\nWITH original RAxML branch lengths:"
# )
#
# print(
#     f"{OUTPUT_PREFIX}_phylogram.png"
# )
#
# print(
#     f"{OUTPUT_PREFIX}_phylogram.pdf"
# )
#
# print(
#     f"{OUTPUT_PREFIX}_phylogram.svg"
# )
#
#
# print(
#     "\nWITHOUT original branch lengths:"
# )
#
# print(
#     f"{OUTPUT_PREFIX}_cladogram.png"
# )
#
# print(
#     f"{OUTPUT_PREFIX}_cladogram.pdf"
# )
#
# print(
#     f"{OUTPUT_PREFIX}_cladogram.svg"
# )


#!/usr/bin/env python3

# ============================================================
# CIRCULAR COX1 PHYLOGENY
#
# - Original RAxML branch lengths retained
# - Circular phylogram and cladogram
# - Individual sample names retained
# - Species names inside colored bands
# - Corrected upright label rotations
# - Caudatum Clade A and Clade B
# - Two shades of red
# - Smaller multimicronucleatum font
# - Larger legend
# ============================================================

from Bio import Phylo

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Patch

import numpy as np
from collections import Counter
from pathlib import Path


# ============================================================
# INPUT / OUTPUT
# ============================================================

INPUT_TREE = (
    "cox1_outgroup.raxml(4).support"
    if Path("cox1_outgroup.raxml(4).support").exists()
    else "cox1_outgroup.raxml.support"
)

OUTPUT_TREE = (
    "cox1_outgroup_no_sexaurelia_rooted.raxml.support"
)

OUTPUT_PREFIX = "cox1_outgroup_species_band"


# ============================================================
# FIGURE SETTINGS
# ============================================================

SPECIES_FONT = 18

# Smaller font for the long species name
MULTIMICRONUCLEATUM_FONT = 14

# Slightly smaller font for caudatum clade names
CAUDATUM_CLADE_FONT = 18

FIGSIZE = 27

SAMPLE_FONT = 12

BOOTSTRAP_FONT = 12

BRANCH_WIDTH = 0.95

GUIDE_COLOR = "#E2E5E8"

GUIDE_WIDTH = 0.30


# ============================================================
# LEGEND SETTINGS — INCREASED
# ============================================================

LEGEND_FONT = 28
LEGEND_TITLE_FONT = 34

LEGEND_HANDLE_LENGTH = 2.5
LEGEND_HANDLE_HEIGHT = 2.0
LEGEND_LABEL_SPACING = 1.0


# ============================================================
# SPECIES BAND SETTINGS
# ============================================================

PHYLOGRAM_RING_WIDTH = 0.060

CLADOGRAM_RING_WIDTH = 0.080

BAND_SEPARATOR_WIDTH = 1.6


# ============================================================
# TRITOBURSARIA
# ============================================================

TRITOBURSARIA = {

    "Yad1g1N__bursaria",
    "Pburs",
    "MW_46__bursaria",
    "RL13-_4a_B__bursaria",
    "WC9-1b__bursaria",
    "RL14-_9b_B__bursaria",
    "RL13-_18a_B__bursaria",
    "RL14-15b-B__bursaria",
    "RL15-14b-B__bursaria",

}


# ============================================================
# COLORS
# ============================================================

COLORS = {

    "Tetrahymena": "#555555",

    "P. tritobursaria": "#8E44AD",

    "P. protobursaria": "#D58A3A",

    "P. multimicronucleatum": "#5579B8",

    "P. fokini": "#B54A9C",

    # Two shades of red
    "P. caudatum - Clade B": "#EF5350",

    "P. caudatum - Clade A": "#D62728",

    # Singleton retained, but not labeled separately
    "P. caudatum": "#E85B4A",

    "Unknown": "#888888",

}


# ============================================================
# DISPLAY ORDER
# ============================================================

GROUP_ORDER = [

    "Tetrahymena",

    "P. tritobursaria",

    "P. protobursaria",

    "P. multimicronucleatum",

    "P. fokini",

    "P. caudatum - Clade B",

    "P. caudatum - Clade A",

    "P. caudatum",

]


# ============================================================
# CLASSIFY SPECIES
# ============================================================

def species_of(name):

    if not name:
        return "Unknown"

    low = name.lower()

    # Special sample
    if low in {
        "multimicronucleatum_m04",
        "multimicronucleatum_m04_fokini",
    }:

        return "P. fokini"

    # Tritobursaria
    if name in TRITOBURSARIA:

        return "P. tritobursaria"

    # Protobursaria
    if "bursaria" in low or low == "pburs":

        return "P. protobursaria"

    # Tetrahymena
    if "tetrahymena" in low:

        return "Tetrahymena"

    # Fokini
    if "pfoki" in low or "fokini" in low:

        return "P. fokini"

    # Multimicronucleatum
    if (
        "multimicronucleatum" in low
        or "pmulti" in low
        or low == "pmult"
    ):

        return "P. multimicronucleatum"

    # Caudatum
    if "caudatum" in low or low == "pcaud":

        return "P. caudatum"

    return "Unknown"


# ============================================================
# LOAD TREE
# ============================================================

tree = Phylo.read(
    INPUT_TREE,
    "newick"
)


# ============================================================
# RENAME SPECIAL SAMPLE
# ============================================================

for tip in tree.get_terminals():

    original_name = tip.name or ""

    if original_name.lower() == "multimicronucleatum_m04":

        tip.name = "multimicronucleatum_M04_fokini"

        print(
            "Renamed:",
            original_name,
            "->",
            tip.name
        )


print(
    "Original tips:",
    len(tree.get_terminals())
)


# ============================================================
# REMOVE SEXAURELIA
# ============================================================

remove = []

for tip in tree.get_terminals():

    name = tip.name or ""

    if (
        name == "Psexa"
        or "sexaurelia" in name.lower()
    ):

        remove.append(tip)

for tip in remove:

    tree.prune(tip)


print(
    "Remaining tips:",
    len(tree.get_terminals())
)


# ============================================================
# ROOT USING TETRAHYMENA
# ============================================================

tetrahymena = [

    tip

    for tip in tree.get_terminals()

    if species_of(tip.name) == "Tetrahymena"

]

if len(tetrahymena) != 1:

    raise ValueError(
        f"Expected one Tetrahymena; "
        f"found {len(tetrahymena)}"
    )

tree.root_with_outgroup(
    tetrahymena[0]
)


# ============================================================
# IDENTIFY CAUDATUM CLADES A AND B
# ============================================================

def identify_caudatum_clades(tree):

    candidates = []

    for node in tree.find_clades(order="preorder"):

        if node.is_terminal():

            continue

        if len(node.clades) != 2:

            continue

        child1, child2 = node.clades

        d1 = child1.get_terminals()
        d2 = child2.get_terminals()

        if min(len(d1), len(d2)) < 2:

            continue

        if all(
            species_of(t.name) == "P. caudatum"
            for t in d1 + d2
        ):

            candidates.append(
                (
                    len(d1) + len(d2),
                    min(len(d1), len(d2)),
                    child1,
                    child2
                )
            )

    if not candidates:

        raise ValueError(
            "Could not identify caudatum clades"
        )

    _, _, child1, child2 = max(
        candidates,
        key=lambda x: (x[0], x[1])
    )

    # Larger original clade = Clade B
    # Smaller original clade = Clade A

    clade_B, clade_A = sorted(
        [child1, child2],
        key=lambda x: len(x.get_terminals()),
        reverse=True
    )

    assignments = {}

    for tip in clade_B.get_terminals():

        assignments[tip] = "P. caudatum - Clade B"

    for tip in clade_A.get_terminals():

        assignments[tip] = "P. caudatum - Clade A"

    print(
        "Clade B:",
        len(clade_B.get_terminals()),
        "bootstrap:",
        clade_B.confidence
    )

    print(
        "Clade A:",
        len(clade_A.get_terminals()),
        "bootstrap:",
        clade_A.confidence
    )

    return assignments


caudatum_assignments = identify_caudatum_clades(tree)


# ============================================================
# CLASSIFY ALL TIPS
# ============================================================

tips = tree.get_terminals()

classification = {

    tip: caudatum_assignments.get(
        tip,
        species_of(tip.name)
    )

    for tip in tips

}


# ============================================================
# ROTATE TREE FOR DISPLAY
# ============================================================

rank = {

    species: i

    for i, species in enumerate(GROUP_ORDER)

}


def descendant_ranks(node):

    return [

        rank.get(
            classification[tip],
            999
        )

        for tip in node.get_terminals()

    ]


def orient_tree(node):

    for child in node.clades:

        orient_tree(child)

    node.clades.sort(

        key=lambda child: (

            min(descendant_ranks(child)),

            max(descendant_ranks(child))

        )

    )


orient_tree(tree.root)


# ============================================================
# REBUILD TIP ORDER
# ============================================================

tips = tree.get_terminals()

classification = {

    tip: caudatum_assignments.get(
        tip,
        species_of(tip.name)
    )

    for tip in tips

}

counts = Counter(
    classification.values()
)

print("\nSPECIES COUNTS")

for species in GROUP_ORDER:

    print(
        f"{species:30s}",
        counts[species]
    )


# ============================================================
# SAVE ROOTED TREE
# ============================================================

Phylo.write(
    tree,
    OUTPUT_TREE,
    "newick"
)


# ============================================================
# PARENT LOOKUP
# ============================================================

parents = {
    tree.root: None
}

for node in tree.find_clades(order="preorder"):

    for child in node.clades:

        parents[child] = node


# ============================================================
# DESCENDANT GROUPS
# ============================================================

below = {}

for node in tree.find_clades(order="postorder"):

    if node.is_terminal():

        below[node] = {
            classification[node]
        }

    else:

        below[node] = set().union(

            *[
                below[child]
                for child in node.clades
            ]

        )


# ============================================================
# NODE HEIGHT
# ============================================================

height = {}

for node in tree.find_clades(order="postorder"):

    if node.is_terminal():

        height[node] = 0

    else:

        height[node] = 1 + max(

            height[child]
            for child in node.clades

        )


# ============================================================
# LARGEST PURE CLADE
# ============================================================

def largest_pure_species_clade(species):

    candidates = []

    for node in tree.find_clades():

        if node.is_terminal():

            continue

        descendants = node.get_terminals()

        groups = {

            classification[x]

            for x in descendants

        }

        if groups == {species}:

            candidates.append(
                (
                    len(descendants),
                    node
                )
            )

    if not candidates:

        return None

    candidates.sort(

        key=lambda x: x[0],

        reverse=True

    )

    return candidates[0]


# ============================================================
# MAIN BOOTSTRAPS
# ============================================================

species_crowns = {}

for species in GROUP_ORDER:

    result = largest_pure_species_clade(species)

    if result is None:

        continue

    n_members, crown = result

    species_crowns[species] = crown


# ============================================================
# CIRCULAR ANGLES
# ============================================================

tips = tree.get_terminals()

n_tips = len(tips)

tip_index = {

    tip: i

    for i, tip in enumerate(tips)

}

step = 2.0 * np.pi / n_tips

theta = {}

for tip in tips:

    theta[tip] = (
        tip_index[tip] + 0.5
    ) * step


# ============================================================
# INTERNAL NODE ANGLES
# ============================================================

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


# ============================================================
# BRANCH COLORS
# ============================================================

def branch_color(node):

    groups = below[node]

    if len(groups) == 1:

        group = next(
            iter(groups)
        )

        return COLORS.get(
            group,
            "#555555"
        )

    return "#40454A"


# ============================================================
# SAMPLE LABEL ROTATION
# ============================================================

def label_rotation(angle):

    degree = np.degrees(angle) % 360

    rotation = 90 - degree

    if 90 < degree < 270:

        rotation += 180

        horizontal = "right"

    else:

        horizontal = "left"

    return rotation, horizontal


# ============================================================
# SPECIES BAND TEXT ROTATION
#
# Corrected:
# - normal, non-italic font
# - readable orientation
# - no upside-down text
# ============================================================

def band_text_rotation(angle):

    degree = np.degrees(angle) % 360

    # Tangential rotation, wrapped into an upright range
    rotation = ((-degree + 90) % 180) - 90

    return rotation


# ============================================================
# SPECIES RUNS
# ============================================================

def species_runs():

    runs = []

    for i, tip in enumerate(tips):

        species = classification[tip]

        if (
            runs
            and runs[-1][0] == species
        ):

            runs[-1][2] = i

        else:

            runs.append(
                [
                    species,
                    i,
                    i
                ]
            )

    return runs


# ============================================================
# PRETTY SAMPLE NAME
# ============================================================

def pretty_sample(name):

    if name == "multimicronucleatum_M04_fokini":

        return name

    return (
        name
        .replace("__", " ")
        .replace("_", " ")
    )


# ============================================================
# ADDITIONAL BOOTSTRAP NODES
# ============================================================

def mrca_of_species_pair(species_a, species_b):

    members = [

        tip for tip in tips

        if classification[tip] in {
            species_a,
            species_b
        }

    ]

    if len(members) < 2:

        return None

    return tree.common_ancestor(members)


additional_bootstrap_nodes = []

node = mrca_of_species_pair(
    "P. tritobursaria",
    "P. protobursaria"
)

if node is not None:

    additional_bootstrap_nodes.append(
        (
            "bursaria split",
            node
        )
    )

node = mrca_of_species_pair(
    "P. multimicronucleatum",
    "P. fokini"
)

if node is not None:

    additional_bootstrap_nodes.append(
        (
            "multimicronucleatum-fokini split",
            node
        )
    )


# ============================================================
# DRAW TREE
# ============================================================

def draw_tree(mode):

    # ========================================================
    # RADIAL POSITIONS
    # ========================================================

    if mode == "phylogram":

        radius = tree.depths(
            unit_branch_lengths=False
        )

        if max(radius.values()) == 0:

            raise ValueError(
                "No branch lengths found"
            )

        max_tip_radius = max(

            radius[tip]

            for tip in tips

        )

        ring_radius = (
            max_tip_radius * 1.025
        )

        ring_width = max(
            PHYLOGRAM_RING_WIDTH,
            max_tip_radius * 0.055
        )

        sample_radius = (

            ring_radius
            + ring_width
            + max_tip_radius * 0.025

        )

        outer_limit = (

            sample_radius
            + max_tip_radius * 0.22

        )

    elif mode == "cladogram":

        max_height = max(
            height.values()
        )

        radius = {}

        for node in tree.find_clades():

            radius[node] = (

                0.08
                + 0.92
                * (
                    1
                    - height[node] / max_height
                )

            )

        radius[tree.root] = 0.0

        ring_radius = 1.025

        ring_width = (
            CLADOGRAM_RING_WIDTH
        )

        sample_radius = (
            ring_radius
            + ring_width
            + 0.025
        )

        outer_limit = 1.35

    else:

        raise ValueError(mode)


    # ========================================================
    # FIGURE
    # ========================================================

    fig = plt.figure(

        figsize=(
            FIGSIZE,
            FIGSIZE
        ),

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
    # TREE BRANCHES
    # ========================================================

    for node in tree.find_clades(order="preorder"):

        if node.is_terminal():

            continue

        if not node.clades:

            continue

        child_angles = [

            theta[child]

            for child in node.clades

        ]

        start = min(child_angles)

        end = max(child_angles)

        arc = np.linspace(

            start,
            end,

            max(
                20,
                int(abs(end - start) * 250)
            )

        )

        ax.plot(

            arc,

            np.full(
                len(arc),
                radius[node]
            ),

            color=branch_color(node),

            linewidth=BRANCH_WIDTH,

            zorder=3

        )

        for child in node.clades:

            ax.plot(

                [
                    theta[child],
                    theta[child]
                ],

                [
                    radius[node],
                    radius[child]
                ],

                color=branch_color(child),

                linewidth=BRANCH_WIDTH,

                zorder=3

            )


    # ========================================================
    # GUIDE LINES
    # ========================================================

    for tip in tips:

        if radius[tip] < ring_radius:

            ax.plot(

                [
                    theta[tip],
                    theta[tip]
                ],

                [
                    radius[tip],
                    ring_radius
                ],

                color=GUIDE_COLOR,

                linewidth=GUIDE_WIDTH,

                linestyle=(
                    0,
                    (1.3, 2.5)
                ),

                zorder=1

            )


    # ========================================================
    # CONTINUOUS SPECIES BANDS
    # ========================================================

    runs = species_runs()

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

            color=COLORS.get(
                species,
                "#999999"
            ),

            edgecolor="white",

            linewidth=BAND_SEPARATOR_WIDTH,

            zorder=5

        )

        # Do not print Tetrahymena name
        if species == "Tetrahymena":

            continue

        # Do not print the extra plain P. caudatum
        # The singleton remains in the phylogeny.
        if species == "P. caudatum":

            continue

        # ================================================
        # FONT SIZE FOR EACH SPECIES
        # ================================================

        if species == "P. multimicronucleatum":

            label_font = MULTIMICRONUCLEATUM_FONT

        elif "Clade" in species:

            label_font = CAUDATUM_CLADE_FONT

        else:

            label_font = SPECIES_FONT

        # ================================================
        # CORRECTED UPRIGHT LABEL
        # ================================================

        text_radius = (
            ring_radius
            + ring_width / 2.0
        )

        text_rotation = band_text_rotation(middle)

        ax.text(

            middle,

            text_radius,

            species,

            fontsize=label_font,

            fontweight="bold",

            fontstyle="normal",

            fontfamily="DejaVu Sans",

            color="black",

            rotation=text_rotation,

            rotation_mode="anchor",

            ha="center",

            va="center",

            clip_on=False,

            zorder=20

        )


    # ========================================================
    # INDIVIDUAL SAMPLE NAMES
    # ========================================================

    for tip in tips:

        angle = theta[tip]

        rotation, ha = label_rotation(angle)

        species = classification[tip]

        ax.text(

            angle,

            sample_radius,

            pretty_sample(tip.name),

            fontsize=SAMPLE_FONT,

            color=COLORS.get(
                species,
                "#222222"
            ),

            rotation=rotation,

            rotation_mode="anchor",

            ha=ha,

            va="center",

            clip_on=False,

            zorder=8

        )


    # ========================================================
    # MAIN SPECIES BOOTSTRAPS
    # ========================================================

    for species, crown in species_crowns.items():

        parent = parents[crown]

        if parent is None:

            continue

        if crown.confidence is None:

            continue

        position = (

            radius[parent]
            + radius[crown]

        ) / 2.0

        ax.text(

            theta[crown],

            position,

            f"{float(crown.confidence):g}",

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
    # ADDITIONAL BOOTSTRAPS
    # ========================================================

    already_labeled = set(
        species_crowns.values()
    )

    for label, node in additional_bootstrap_nodes:

        if node is None:

            continue

        if node in already_labeled:

            continue

        if node.confidence is None:

            continue

        parent = parents.get(node)

        if parent is not None:

            position = (

                radius[parent]
                + radius[node]

            ) / 2.0

        else:

            position = radius[node]

        ax.text(

            theta[node],

            position,

            f"{float(node.confidence):g}",

            fontsize=BOOTSTRAP_FONT,

            fontweight="bold",

            color="#111111",

            ha="center",

            va="center",

            zorder=31,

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
    # LEGEND — LARGER FONT AND COLOR BOXES
    # ========================================================

    legend_handles = []

    for species in GROUP_ORDER:

        if counts[species] == 0:

            continue

        # No separate plain caudatum legend entry
        if species == "P. caudatum":

            continue

        legend_handles.append(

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

        handles=legend_handles,

        title="Species",

        loc="upper right",

        bbox_to_anchor=(
            1.18,
            0.91
        ),

        frameon=False,

        fontsize=LEGEND_FONT,

        title_fontsize=LEGEND_TITLE_FONT,

        handlelength=LEGEND_HANDLE_LENGTH,

        handleheight=LEGEND_HANDLE_HEIGHT,

        labelspacing=LEGEND_LABEL_SPACING,

        handletextpad=0.8

    )

    # Keep legend names non-italic
    for text in legend.get_texts():

        text.set_fontstyle("italic")


    # ========================================================
    # SAVE FIGURES
    # ========================================================

    output = (
        f"{OUTPUT_PREFIX}_{mode}"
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
# GENERATE BOTH
# ============================================================

draw_tree("phylogram")

draw_tree("cladogram")


# ============================================================
# FINAL OUTPUT
# ============================================================

print("\n========================================")
print("COMPLETE")
print("========================================")

print(
    f"{OUTPUT_PREFIX}_phylogram.png"
)

print(
    f"{OUTPUT_PREFIX}_phylogram.pdf"
)

print(
    f"{OUTPUT_PREFIX}_phylogram.svg"
)

print(
    f"{OUTPUT_PREFIX}_cladogram.png"
)

print(
    f"{OUTPUT_PREFIX}_cladogram.pdf"
)

print(
    f"{OUTPUT_PREFIX}_cladogram.svg"
)
