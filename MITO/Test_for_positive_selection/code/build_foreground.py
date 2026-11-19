
#!/usr/bin/env python3

"""
Prepare codeml branch-site foreground inputs.

Does NOT submit jobs.

INPUTS:
    ancestral/<gene>/<gene>.phy
    ancestral/all_ancestral_named_trees_rerooted.txt

OUTPUT:
    select_foreground/<gene>/<comparison>/
        <gene>.phy
        foreground.tree
        selection.tsv

Requires Python standard library only.
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil

from pathlib import Path


# ============================================================
# 1. CONFIGURATION
# ============================================================

DEFAULT_BASE = Path(
    "/data/LynchLabCME/Paramecium/"
    "popGenomics_Farhan_Ravina/Ravina/"
    "additonal_species_identification/dn_ds/"
    "revision/dnds_results_rev"
)

COMPARISONS = [
    (
        "mult_foki_vs_aurelia",
        ("mult", "foki")
    ),
    (
        "caud_vs_aurelia",
        ("caud_A", "caud_B")
    ),
    (
        "sexa_vs_aurelia",
        ("sexa",)
    ),
    (
        "jennsonn_vs_aurelia",
        ("jenn", "sonn")
    ),
]

CORE = {
    "biau",
    "tetr",
    "prim_A",
    "prim_B",
    "tria",
    "pent",
    "deca",
    "dode",
    "octa",
    "quad",
    "psch",
    "nova",
    "quin",
    "tred"
}


# ============================================================
# 2. TREE NODE CLASS
# ============================================================

class N:

    def __init__(self, name="", children=None):

        self.name = name

        self.children = children or []

        self.parent = None

        for child in self.children:
            child.parent = self


# ============================================================
# 3. PARSE NEWICK TREE
# ============================================================

def parse_newick(text):

    pos = 0

    def skip():

        nonlocal pos

        while (
            pos < len(text)
            and text[pos].isspace()
        ):
            pos += 1

    def label():

        nonlocal pos

        skip()

        st = pos

        while (
            pos < len(text)
            and text[pos] not in ":,();"
            and not text[pos].isspace()
        ):
            pos += 1

        name = text[st:pos]

        skip()

        # Skip branch length if present
        if pos < len(text) and text[pos] == ":":

            pos += 1

            while (
                pos < len(text)
                and text[pos] not in ",();"
            ):
                pos += 1

        return name

    def sub():

        nonlocal pos

        skip()

        if (
            pos < len(text)
            and text[pos] == "("
        ):

            pos += 1

            children = [sub()]

            while True:

                skip()

                if (
                    pos < len(text)
                    and text[pos] == ","
                ):

                    pos += 1
                    children.append(sub())

                else:
                    break

            skip()

            if (
                pos >= len(text)
                or text[pos] != ")"
            ):
                raise ValueError(
                    "Unbalanced Newick tree"
                )

            pos += 1

            return N(
                label(),
                children
            )

        name = label()

        if not name:
            raise ValueError(
                "Empty terminal species label"
            )

        return N(name)

    root = sub()

    skip()

    if (
        pos >= len(text)
        or text[pos] != ";"
        or text[pos + 1:].strip()
    ):
        raise ValueError(
            "Invalid Newick terminator"
        )

    return root


# ============================================================
# 4. TREE UTILITIES
# ============================================================

def walk(node):

    yield node

    for child in node.children:
        yield from walk(child)


def taxa(node):

    return {
        x.name
        for x in walk(node)
        if not x.children
    }


def newick(node, foreground=None):

    if node.children:

        text = "(" + ",".join(
            newick(child, foreground)
            for child in node.children
        ) + ")"

    else:

        text = node.name

    # Label only selected foreground branch
    if node is foreground:
        text += "#1"

    return text


# ============================================================
# 5. READ CONSOLIDATED ANCESTRAL TREES
# ============================================================

def load_trees(path):

    if not path.is_file():
        raise FileNotFoundError(
            f"Missing tree file: {path}"
        )

    trees = {}

    name = None
    buffer = []

    for raw in path.read_text(
        errors="replace"
    ).splitlines():

        line = raw.strip()

        if line.startswith(">"):

            if name and buffer:

                tree = "".join(buffer)

                if ";" in tree:
                    trees[name] = (
                        tree[:tree.index(";") + 1]
                    )

            name = line[1:].strip().split()[0]

            buffer = []

        elif (
            name
            and line
            and not line.startswith("(")
            and not buffer
        ):

            continue

        elif name and line:

            buffer.append(line)

    if name and buffer:

        tree = "".join(buffer)

        if ";" in tree:
            trees[name] = (
                tree[:tree.index(";") + 1]
            )

    return trees


# ============================================================
# 6. READ AND VALIDATE CODON ALIGNMENT
# ============================================================

def alignment(path):

    if not path.is_file():
        raise FileNotFoundError(str(path))

    lines = [
        line.strip()
        for line in path.read_text().splitlines()
        if line.strip()
    ]

    head = lines[0].split()

    if len(head) < 2:
        raise ValueError(
            "Invalid PHYLIP header"
        )

    nseq, width = map(int, head[:2])

    if (
        len(lines) - 1 != nseq
        or nseq < 3
        or width % 3
    ):

        raise ValueError(
            "PHYLIP count mismatch "
            "or non-codon alignment"
        )

    names = []

    for line in lines[1:]:

        fields = line.split()

        if (
            len(fields) < 2
            or len("".join(fields[1:])) != width
        ):

            raise ValueError(
                f"Invalid PHYLIP row: {line[:50]}"
            )

        names.append(fields[0])

    if len(names) != len(set(names)):
        raise ValueError(
            "Duplicate PHYLIP species names"
        )

    return set(names), nseq, width


# ============================================================
# 7. SELECT REFERENCE CLADE
# ============================================================

def choose(root, comparison, members):

    nodes = list(walk(root))

    tip_map = {
        node.name: node
        for node in nodes
        if not node.children
    }

    present = [
        species
        for species in members
        if species in tip_map
    ]

    # Neither reference species is present
    if not present:

        return (
            None,
            "",
            "",
            "reference_species_absent"
        )

    # ----------------------------------------
    # Both reference species present:
    # use exact monophyletic clade
    # ----------------------------------------

    if (
        len(present) == len(members)
        and len(members) > 1
    ):

        clades = [
            node
            for node in nodes
            if (
                node.children
                and taxa(node) == set(members)
            )
        ]

        if len(clades) == 1:

            reference = clades[0]

            used = "+".join(members)

            selection = "paired_clade"

        else:

            return (
                None,
                "+".join(present),
                "",
                "both_present_but_not_monophyletic"
            )

    # ----------------------------------------
    # Only one available, or sexa
    # ----------------------------------------

    elif len(present) == 1:

        reference = tip_map[present[0]]

        used = present[0]

        selection = "single_species"

    else:

        reference = tip_map[members[0]]

        used = members[0]

        selection = "single_species"

    # ----------------------------------------
    # Identify the sister lineage
    # ----------------------------------------

    if reference.parent is None:

        return (
            None,
            used,
            selection,
            "reference_at_root"
        )

    sisters = [
        child
        for child in reference.parent.children
        if child is not reference
    ]

    if len(sisters) != 1:

        return (
            None,
            used,
            selection,
            "nonbinary_split"
        )

    foreground = sisters[0]

    foreground_taxa = taxa(foreground)

    # The foreground must be internal
    if not foreground.children:

        return (
            None,
            used,
            selection,
            "foreground_is_terminal"
        )

    # Require at least two aurelia species
    if len(foreground_taxa & CORE) < 2:

        return (
            None,
            used,
            selection,
            "fewer_than_two_core_aurelia_species"
        )

    # mult/foki comparison must retain caudatum
    # on the aurelia-facing lineage, when present
    if (
        comparison == "mult_foki_vs_aurelia"
        and (
            taxa(root)
            & {"caud_A", "caud_B", "caud"}
        )
        and not (
            foreground_taxa
            & {"caud_A", "caud_B", "caud"}
        )
    ):

        return (
            None,
            used,
            selection,
            "caud_missing_from_aurelia_side"
        )

    return (
        foreground,
        used,
        selection,
        "READY"
    )


# ============================================================
# 8. MAIN
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--base",
        type=Path,
        default=DEFAULT_BASE
    )

    args = parser.parse_args()

    base = args.base

    ancestral = base / "ancestral"

    output_root = base / "select_foreground"

    output_root.mkdir(
        parents=True,
        exist_ok=True
    )

    consolidated = (
        ancestral
        / "all_ancestral_named_trees_rerooted.txt"
    )

    trees = load_trees(consolidated)

    if not trees:

        raise SystemExit(
            "ERROR: No named trees found in "
            + str(consolidated)
        )

    results = []

    for gene, raw in sorted(trees.items()):

        source_phy = (
            ancestral / gene / f"{gene}.phy"
        )

        print(f"\nGENE: {gene}")

        try:

            phy_names, nseq, width = alignment(
                source_phy
            )

            root = parse_newick(raw)

            # Tree tips are e.g. 15_mult.
            # Alignment IDs are e.g. mult.
            for node in walk(root):

                if not node.children:

                    node.name = re.sub(
                        r"^\d+_",
                        "",
                        node.name
                    )

            tree_tips = taxa(root)

            total_tips = len([
                node
                for node in walk(root)
                if not node.children
            ])

            if len(tree_tips) != total_tips:

                raise ValueError(
                    "Duplicate species after "
                    "removing numeric prefixes"
                )

            if tree_tips != phy_names:

                raise ValueError(
                    "Tree/alignment mismatch: "
                    f"tree_only={sorted(tree_tips - phy_names)}; "
                    f"phy_only={sorted(phy_names - tree_tips)}"
                )

            # ----------------------------------------
            # Create gene directory
            # ----------------------------------------

            gene_dir = output_root / gene

            gene_dir.mkdir(
                parents=True,
                exist_ok=True
            )

            shutil.copy2(
                source_phy,
                gene_dir / f"{gene}.phy"
            )

            # Preserve the original named tree
            (
                gene_dir / "original_named_tree.nwk"
            ).write_text(raw + "\n")

            # Tree with no internal labels and no #1
            (
                gene_dir / "unlabelled_tree.nwk"
            ).write_text(
                newick(root) + ";\n"
            )

            # ----------------------------------------
            # Prepare individual comparisons
            # ----------------------------------------

            for comparison, members in COMPARISONS:

                (
                    foreground,
                    used,
                    selection,
                    status
                ) = choose(
                    root,
                    comparison,
                    members
                )

                row = {
                    "gene": gene,
                    "comparison": comparison,
                    "status": status,
                    "reference_used": used,
                    "reference_type": selection,
                    "foreground_descendants": "",
                    "alignment": str(
                        gene_dir / f"{gene}.phy"
                    ),
                    "labelled_tree": "",
                    "nseq": nseq,
                    "length": width
                }

                if foreground is not None:

                    comparison_dir = (
                        gene_dir / comparison
                    )

                    comparison_dir.mkdir(
                        parents=True,
                        exist_ok=True
                    )

                    tree_out = (
                        comparison_dir / "foreground.tree"
                    )

                    # Write tree with exactly one #1
                    tree_out.write_text(
                        newick(
                            root,
                            foreground
                        ) + ";\n"
                    )

                    # Copy alignment into comparison folder
                    shutil.copy2(
                        source_phy,
                        comparison_dir / f"{gene}.phy"
                    )

                    row["foreground_descendants"] = (
                        ",".join(
                            sorted(taxa(foreground))
                        )
                    )

                    row["alignment"] = str(
                        comparison_dir / f"{gene}.phy"
                    )

                    row["labelled_tree"] = str(
                        tree_out
                    )

                    # Save selection metadata
                    with (
                        comparison_dir / "selection.tsv"
                    ).open(
                        "w",
                        newline=""
                    ) as handle:

                        writer = csv.DictWriter(
                            handle,
                            fieldnames=row.keys(),
                            delimiter="\t"
                        )

                        writer.writeheader()

                        writer.writerow(row)

                results.append(row)

                if foreground is not None:

                    print(
                        f"  {comparison}: "
                        f"{status} "
                        f"[{used}] -> "
                        f"{len(taxa(foreground))} "
                        "foreground descendant taxa"
                    )

                else:

                    print(
                        f"  {comparison}: {status}"
                    )

        except Exception as error:

            print(
                f"  ERROR: {error}"
            )

            for comparison, _ in COMPARISONS:

                results.append({
                    "gene": gene,
                    "comparison": comparison,
                    "status": "INPUT_ERROR: " + str(error),
                    "reference_used": "",
                    "reference_type": "",
                    "foreground_descendants": "",
                    "alignment": str(source_phy),
                    "labelled_tree": "",
                    "nseq": "",
                    "length": ""
                })

    # ========================================================
    # 9. WRITE MASTER SUMMARY
    # ========================================================

    summary_file = (
        output_root / "input_summary.tsv"
    )

    columns = [
        "gene",
        "comparison",
        "status",
        "reference_used",
        "reference_type",
        "foreground_descendants",
        "alignment",
        "labelled_tree",
        "nseq",
        "length"
    ]

    with summary_file.open(
        "w",
        newline=""
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t"
        )

        writer.writeheader()

        writer.writerows(results)

    ready = sum(
        row["status"] == "READY"
        for row in results
    )

    print("\n========================================")
    print("INPUT PREPARATION COMPLETE")
    print("========================================")

    print(
        f"Named gene trees: {len(trees)}"
    )

    print(
        f"Prepared comparisons: {ready}"
    )

    print(
        f"Summary: {summary_file}"
    )

    print(
        "No codeml or SLURM jobs were run."
    )


if __name__ == "__main__":
    main()

