#!/usr/bin/env python3

from pathlib import Path

import re



base = Path.cwd()  # run here (contains atp9/, cob/, cox1/, ...)

out  = base / "all_ancestral_named_trees.txt"

rows = []



def grab_treeview(p: Path):

    txt = p.read_text(encoding="utf-8", errors="ignore").splitlines()

    i = 0

    while i < len(txt):

        if "tree with node labels for Rod Page's TreeView" in txt[i]:

            i += 1

            buf = []

            while i < len(txt):

                line = txt[i].strip()

                if line:

                    buf.append(line)

                    if ";" in line:

                        break

                i += 1

            tree = re.sub(r"\s+", " ", " ".join(buf)).strip()

            return tree

        i += 1

    return None



for d in sorted(p for p in base.iterdir() if p.is_dir()):

    rst = d / "rst"

    if not rst.exists():

        rst = d / "rst1"

    if not rst.exists():

        continue

    tree = grab_treeview(rst)

    if tree:

        rows.append((d.name, tree))

    else:

        print(f"[WARN] no TreeView tree in {rst}")



with out.open("w", encoding="utf-8") as fh:

    for gene, tree in rows:

        fh.write(f">{gene}\n{tree}\n")



print(f"wrote {out} with {len(rows)} genes")


